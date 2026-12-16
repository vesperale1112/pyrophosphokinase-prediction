#!/usr/bin/env python3
"""Stage 3 Step 5: Cross-sample-size fair statistics, efficiency summary & Top 10 docking export.

Merges all Stage 3 tables + per-model run_metadata.json logs and computes:
  1. Unified per-frame metrics table (`results/tables/per_frame_metrics.csv`)
  2. Cross-model benchmark summary (`results/tables/model_summary.csv`, supports Report Table 1):
     - Full-ensemble Best / Median Pocket RMSD to 3IP0 & 1HKA
     - Open-pocket Hit Rate (%) under strict (<=2.0 A) and relaxed (<=2.5 A) criteria
     - Equal-sample-size Bootstrap subsampling (N=100, repeated 100 times) for fair comparison
     - Computational efficiency (frames/min, open hits/min, sec/frame) from run_metadata.json
  3. Curated Top 10 representative conformations per model (3 cluster medoids + 4 lowest
     Pocket RMSD to 3IP0 + 3 largest fpocket volume / buried HHS cavity volume), aligned to
     3IP0 rigid core and exported to `data/selected_for_docking/<model>/` with `manifest.csv`.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from utils.utils_structure import (
    align_by_residues,
    filter_protein_heavy,
    get_rigid_core_residues,
    load_config,
    load_json,
    load_structure_pdb,
    resolve_path,
    write_clean_pdb,
)


def bootstrap_subsampling(
    model_df: pd.DataFrame,
    sample_size: int,
    n_repeats: int,
    seed: int,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Subsample N=sample_size without replacement n_repeats times for fair cross-model comparison."""
    n_valid = len(model_df)
    if n_valid < sample_size:
        return (
            {
                "bootstrap_applicable": False,
                "boot_n100_best_pocket_rmsd_mean": float("nan"),
                "boot_n100_best_pocket_rmsd_std": float("nan"),
                "boot_n100_hit_rate_strict_mean": float("nan"),
                "boot_n100_hit_rate_strict_std": float("nan"),
            },
            [],
        )

    rng = np.random.default_rng(seed)
    rmsd_vals = model_df["pocket_heavy_rmsd_3ip0"].to_numpy(dtype=np.float64)
    hit_vals = model_df["is_open_strict"].to_numpy(dtype=np.float64)
    model_id = str(model_df["model_id"].iloc[0])

    best_rmsds: list[float] = []
    hit_rates: list[float] = []
    detail_rows: list[dict[str, Any]] = []

    for rep in range(1, n_repeats + 1):
        idx = rng.choice(n_valid, size=sample_size, replace=False)
        b_rmsd = float(np.min(rmsd_vals[idx]))
        h_rate = float(np.mean(hit_vals[idx]) * 100.0)
        best_rmsds.append(b_rmsd)
        hit_rates.append(h_rate)
        detail_rows.append(
            {
                "model_id": model_id,
                "repeat": rep,
                "sample_size": sample_size,
                "best_pocket_heavy_rmsd_3ip0": round(b_rmsd, 4),
                "hit_rate_strict_pct": round(h_rate, 3),
            }
        )

    summary = {
        "bootstrap_applicable": True,
        "boot_n100_best_pocket_rmsd_mean": round(float(np.mean(best_rmsds)), 4),
        "boot_n100_best_pocket_rmsd_std": round(float(np.std(best_rmsds, ddof=1)), 4),
        "boot_n100_hit_rate_strict_mean": round(float(np.mean(hit_rates)), 3),
        "boot_n100_hit_rate_strict_std": round(float(np.std(hit_rates, ddof=1)), 3),
    }
    return summary, detail_rows


def select_top_conformations(
    model_df: pd.DataFrame,
    n_total: int = 10,
    n_medoids: int = 3,
    n_best_rmsd: int = 4,
    n_best_pocket: int = 3,
    max_global_ca: float = 5.0,
    max_clashes: int = 2,
) -> list[tuple[pd.Series, str]]:
    """Select up to n_total unique representative conformations per model.

    Priority buckets:
      1. Top `n_medoids` largest-cluster medoids (from folded frames when available)
      2. Top `n_best_rmsd` lowest core-aligned `pocket_heavy_rmsd_3ip0`
      3. Top `n_best_pocket` largest `fpocket_volume` (if available) else largest
         `hhs_cavity_grid_vol` among non-clashing folded frames (tie-break by enclosure)
      4. Backfill only from folded frames, ordered by Pocket RMSD
    """
    pool_df = model_df[model_df["global_ca_rmsd_3ip0"] <= max_global_ca]
    if pool_df.empty:
        return []

    target_k = min(n_total, len(pool_df))
    picked_ids: set[str] = set()
    selected: list[tuple[pd.Series, str]] = []

    # 1. Major cluster medoids (ranked by cluster_rank ascending)
    if n_medoids and "is_medoid" in pool_df.columns:
        medoids_df = pool_df[pool_df["is_medoid"] == True].sort_values(  # noqa: E712
            by=["cluster_rank", "pocket_heavy_rmsd_3ip0"], ascending=[True, True]
        )
        added = 0
        for _, row in medoids_df.iterrows():
            fid = str(row["frame_id"])
            if fid in picked_ids:
                continue
            picked_ids.add(fid)
            selected.append((row, f"cluster_medoid_c{int(row['cluster_rank'])}"))
            added += 1
            if added >= n_medoids or len(selected) >= target_k:
                break

    # 2. Best Pocket RMSD to 3IP0
    rmsd_sorted = pool_df.sort_values(
        by=["pocket_heavy_rmsd_3ip0", "hhs_clash_count", "loop3_heavy_rmsd_3ip0"],
        ascending=[True, True, True],
    )
    added = 0
    for _, row in rmsd_sorted.iterrows():
        if len(selected) >= target_k or added >= n_best_rmsd:
            break
        fid = str(row["frame_id"])
        if fid in picked_ids:
            continue
        picked_ids.add(fid)
        selected.append((row, "best_pocket_rmsd"))
        added += 1

    # 3. Best pocket geometry (fpocket_volume if present & > 0, else hhs_cavity_grid_vol)
    if "fpocket_volume" in pool_df and (pool_df["fpocket_volume"] > 0).any():
        matched = pool_df[pool_df["fpocket_volume"] > 0]
        pkt_sorted = matched.sort_values(
            by=["fpocket_volume", "fpocket_druggability", "pocket_heavy_rmsd_3ip0"],
            ascending=[False, False, True],
        )
        reason_tag = "max_fpocket_vol"
    else:
        # Prefer low-clash conformations with high buried cavity volume & strong HHS enclosure
        low_clash = pool_df[pool_df["hhs_clash_count"] <= max_clashes]
        pkt_sorted = low_clash.sort_values(
            by=["hhs_cavity_grid_vol", "hhs_enclosure_contacts", "pocket_heavy_rmsd_3ip0"],
            ascending=[False, False, True],
        )
        reason_tag = "max_cavity_vol"

    added = 0
    for _, row in pkt_sorted.iterrows():
        if len(selected) >= target_k or added >= n_best_pocket:
            break
        fid = str(row["frame_id"])
        if fid in picked_ids:
            continue
        picked_ids.add(fid)
        selected.append((row, reason_tag))
        added += 1

    # 4. Backfill to target_k if overlap left unfilled slots
    if len(selected) < target_k:
        for _, row in rmsd_sorted.iterrows():
            if len(selected) >= target_k:
                break
            fid = str(row["frame_id"])
            if fid in picked_ids:
                continue
            picked_ids.add(fid)
            selected.append((row, "backfill_pocket_rmsd"))

    return selected


def run_summary_and_selection(
    cfg: dict[str, Any],
    ensembles_dir: Path | None = None,
    tables_dir: Path | None = None,
    clustering_dir: Path | None = None,
    fpocket_dir: Path | None = None,
    selected_dir: Path | None = None,
    export_selected: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    paths = cfg["paths"]
    an_cfg = cfg["analysis"]
    sel_cfg = an_cfg["selection"]
    boot_cfg = an_cfg["bootstrap"]
    chain_id = cfg["project"]["chain_id"]

    ens_root = ensembles_dir if ensembles_dir else resolve_path(cfg, paths["ensembles_dir"])
    tbl_dir = tables_dir if tables_dir else resolve_path(cfg, paths["tables_dir"])
    clu_dir = clustering_dir if clustering_dir else resolve_path(cfg, paths["clustering_dir"])
    fp_dir = fpocket_dir if fpocket_dir else resolve_path(cfg, paths["fpocket_dir"])
    sel_root = selected_dir if selected_dir else resolve_path(cfg, paths["selected_dir"])

    val_df = pd.read_csv(tbl_dir / "validation_report.csv")
    rmsd_df = pd.read_csv(tbl_dir / "rmsd_metrics.csv")
    assign_df = pd.read_csv(clu_dir / "cluster_assignments.csv")
    pca_df = pd.read_csv(clu_dir / "pca_projection.csv")
    pkt_df = pd.read_csv(fp_dir / "pocket_metrics.csv")

    # Merge master per-frame table (controls + all valid frames)
    merged = rmsd_df.merge(pkt_df, on=["model_id", "frame_id"], how="left")
    merged = merged.merge(assign_df, on=["model_id", "frame_id"], how="left")
    merged = merged.merge(pca_df, on=["model_id", "frame_id"], how="left")
    val_keep = [
        "model_id",
        "frame_id",
        "is_valid",
        "n_residues",
        "n_heavy_atoms",
        "mean_bfactor",
        "mean_plddt",
    ]
    merged = merged.merge(val_df[val_keep], on=["model_id", "frame_id"], how="left")

    strict_cut = float(an_cfg["open_pocket_rmsd_strict_cutoff"])
    relaxed_cut = float(an_cfg["open_pocket_rmsd_relaxed_cutoff"])
    max_global = float(an_cfg["max_global_ca_rmsd_valid"])
    max_clashes = int(an_cfg["max_hhs_clashes"])

    merged["is_folded"] = merged["global_ca_rmsd_3ip0"] <= max_global
    eligible = merged["is_folded"] & (merged["hhs_clash_count"] <= max_clashes)
    merged["is_open_strict"] = eligible & (merged["pocket_heavy_rmsd_3ip0"] <= strict_cut)
    merged["is_open_relaxed"] = eligible & (merged["pocket_heavy_rmsd_3ip0"] <= relaxed_cut)
    merged["closer_to_holo"] = merged["delta_pocket_rmsd"] > 0.0

    # A partial rerun must not erase another model's handoff, even when step 5 runs alone.
    manifest_path = sel_root / "manifest.csv"
    if export_selected and manifest_path.exists():
        previous = pd.read_csv(manifest_path)["model_id"].value_counts()
        available = merged.loc[merged["is_folded"], "model_id"].value_counts()
        if any(available.get(mid, 0) < count for mid, count in previous.items() if mid != "control"):
            raise ValueError("Fewer eligible frames than in the existing manifest. Use --no-export or a new --selected-dir.")

    merged.to_csv(tbl_dir / "per_frame_metrics.csv", index=False)

    # Model-level summary & bootstrap
    summary_rows: list[dict[str, Any]] = []
    boot_details: list[dict[str, Any]] = []
    manifest_rows: list[dict[str, Any]] = []

    holo_ref = filter_protein_heavy(
        load_structure_pdb(resolve_path(cfg, paths["holo_clean_pdb"]), altloc="occupancy"),
        chain_id=chain_id,
        canonical_sort=True,
    )
    core_res = get_rigid_core_residues(cfg)

    # Add the 2 experimental controls first to manifest
    ctrl_df = merged[merged["model_id"] == "control"]
    for ctrl_fid, role in [("1HKA_apo_control", "negative_control_apo"), ("3IP0_holo_control", "positive_control_holo")]:
        c_row = ctrl_df[ctrl_df["frame_id"] == ctrl_fid]
        c_dict = c_row.iloc[0].to_dict() if not c_row.empty else {}
        ctrl_rel = f"controls/{ctrl_fid}.pdb"
        if export_selected:
            ctrl_dst = sel_root / ctrl_rel
            if not ctrl_dst.exists():
                src = resolve_path(cfg, paths["apo_clean_pdb"] if "1HKA" in ctrl_fid else paths["holo_clean_pdb"])
                write_clean_pdb(
                    filter_protein_heavy(load_structure_pdb(src, altloc="occupancy"), chain_id=chain_id),
                    ctrl_dst,
                )
        manifest_rows.append(
            {
                "docking_id": ctrl_fid,
                "model_id": "control",
                "source_frame_id": ctrl_fid,
                "selection_reason": role,
                "relative_pdb_path": ctrl_rel,
                "pocket_heavy_rmsd_1hka": c_dict.get("pocket_heavy_rmsd_1hka", float("nan")),
                "pocket_heavy_rmsd_3ip0": c_dict.get("pocket_heavy_rmsd_3ip0", float("nan")),
                "loop3_heavy_rmsd_3ip0": c_dict.get("loop3_heavy_rmsd_3ip0", float("nan")),
                "global_ca_rmsd_3ip0": c_dict.get("global_ca_rmsd_3ip0", float("nan")),
                "hhs_clash_count": c_dict.get("hhs_clash_count", float("nan")),
                "hhs_enclosure_contacts": c_dict.get("hhs_enclosure_contacts", float("nan")),
                "hhs_burial_fraction": c_dict.get("hhs_burial_fraction", float("nan")),
                "hhs_cavity_grid_vol": c_dict.get("hhs_cavity_grid_vol", float("nan")),
                "fpocket_volume": c_dict.get("fpocket_volume", float("nan")),
                "fpocket_druggability": c_dict.get("fpocket_druggability", float("nan")),
            }
        )

    boot_n = int(boot_cfg["sample_size"])
    boot_reps = int(boot_cfg["n_repeats"])
    seed = int(an_cfg["random_seed"])

    for m_idx, m_cfg in enumerate(cfg["models"]):
        mid = m_cfg["id"]
        v_sub = val_df[val_df["model_id"] == mid]
        m_df = merged[merged["model_id"] == mid].copy()

        meta_path = ens_root / mid / "run_metadata.json"
        meta = load_json(meta_path) if meta_path.exists() else {}

        n_found = int(len(v_sub))
        n_valid = int(len(m_df))
        status = meta.get("status", "pending")
        timing_matches = status == "completed" and meta.get("valid_frames") == n_valid
        runtime_s = meta.get("total_runtime_seconds") if timing_matches else None
        runtime_s_val = float(runtime_s) if runtime_s is not None else float("nan")
        avg_s = meta.get("avg_seconds_per_frame") if timing_matches else None
        if avg_s is None and np.isfinite(runtime_s_val) and n_valid > 0:
            avg_s_val = runtime_s_val / n_valid
        else:
            avg_s_val = float(avg_s) if avg_s is not None else float("nan")

        if n_valid > 0:
            best_pkt_3ip0 = round(float(m_df["pocket_heavy_rmsd_3ip0"].min()), 4)
            med_pkt_3ip0 = round(float(m_df["pocket_heavy_rmsd_3ip0"].median()), 4)
            best_pkt_1hka = round(float(m_df["pocket_heavy_rmsd_1hka"].min()), 4)
            best_loop3_3ip0 = round(float(m_df["loop3_heavy_rmsd_3ip0"].min()), 4)
            best_global_3ip0 = round(float(m_df["global_ca_rmsd_3ip0"].min()), 4)
            n_hits_strict = int(m_df["is_open_strict"].sum())
            n_hits_relaxed = int(m_df["is_open_relaxed"].sum())
            hit_rate_strict = round(n_hits_strict / n_valid * 100.0, 2)
            hit_rate_relaxed = round(n_hits_relaxed / n_valid * 100.0, 2)
            holo_bias_pct = round(float(m_df["closer_to_holo"].mean() * 100.0), 2)
            max_fp_vol = (
                round(float(m_df["fpocket_volume"].max()), 2)
                if m_df["fpocket_volume"].notna().any()
                else float("nan")
            )
            max_fp_drug = (
                round(float(m_df["fpocket_druggability"].max()), 4)
                if m_df["fpocket_druggability"].notna().any()
                else float("nan")
            )
            max_cav_vol = round(float(m_df["hhs_cavity_grid_vol"].max()), 2)
            boot_sum, b_rows = bootstrap_subsampling(m_df, boot_n, boot_reps, seed + m_idx)
            boot_details.extend(b_rows)
        else:
            best_pkt_3ip0 = med_pkt_3ip0 = best_pkt_1hka = best_loop3_3ip0 = best_global_3ip0 = float("nan")
            n_hits_strict = n_hits_relaxed = 0
            hit_rate_strict = hit_rate_relaxed = holo_bias_pct = float("nan")
            max_fp_vol = max_fp_drug = max_cav_vol = float("nan")
            boot_sum = {
                "bootstrap_applicable": False,
                "boot_n100_best_pocket_rmsd_mean": float("nan"),
                "boot_n100_best_pocket_rmsd_std": float("nan"),
                "boot_n100_hit_rate_strict_mean": float("nan"),
                "boot_n100_hit_rate_strict_std": float("nan"),
            }

        frames_per_min = (
            round(n_valid / (runtime_s_val / 60.0), 3)
            if np.isfinite(runtime_s_val) and runtime_s_val > 0 and n_valid > 0
            else float("nan")
        )
        hits_per_min = (
            round(n_hits_strict / (runtime_s_val / 60.0), 3)
            if np.isfinite(runtime_s_val) and runtime_s_val > 0 and n_valid > 0
            else float("nan")
        )

        # Top 10 representative selection
        selected = select_top_conformations(
            model_df=m_df,
            n_total=int(sel_cfg["total_per_model"]),
            n_medoids=int(sel_cfg["n_cluster_medoids"]),
            n_best_rmsd=int(sel_cfg["n_best_pocket_rmsd"]),
            n_best_pocket=int(sel_cfg["n_best_pocket_geometry"]),
            max_global_ca=max_global,
            max_clashes=max_clashes,
        )

        for rank_i, (s_row, reason) in enumerate(selected, start=1):
            docking_id = f"{mid}_sel{rank_i:02d}_{reason}"
            rel_path = f"{mid}/{docking_id}.pdb"
            if export_selected:
                src_pdb = resolve_path(cfg, s_row["pdb_path"])
                prot = filter_protein_heavy(
                    load_structure_pdb(src_pdb, altloc="occupancy"),
                    chain_id=chain_id,
                    canonical_sort=True,
                )
                aligned, _, _ = align_by_residues(holo_ref, prot, align_res_ids=core_res, atom_names=("CA",))
                write_clean_pdb(aligned, sel_root / rel_path)

            manifest_rows.append(
                {
                    "docking_id": docking_id,
                    "model_id": mid,
                    "source_frame_id": str(s_row["frame_id"]),
                    "selection_reason": reason,
                    "relative_pdb_path": rel_path,
                    "pocket_heavy_rmsd_1hka": s_row.get("pocket_heavy_rmsd_1hka", float("nan")),
                    "pocket_heavy_rmsd_3ip0": s_row.get("pocket_heavy_rmsd_3ip0", float("nan")),
                    "loop3_heavy_rmsd_3ip0": s_row.get("loop3_heavy_rmsd_3ip0", float("nan")),
                    "global_ca_rmsd_3ip0": s_row.get("global_ca_rmsd_3ip0", float("nan")),
                    "hhs_clash_count": s_row.get("hhs_clash_count", float("nan")),
                    "hhs_enclosure_contacts": s_row.get("hhs_enclosure_contacts", float("nan")),
                    "hhs_burial_fraction": s_row.get("hhs_burial_fraction", float("nan")),
                    "hhs_cavity_grid_vol": s_row.get("hhs_cavity_grid_vol", float("nan")),
                    "fpocket_volume": s_row.get("fpocket_volume", float("nan")),
                    "fpocket_druggability": s_row.get("fpocket_druggability", float("nan")),
                }
            )

        summary_rows.append(
            {
                "model_id": mid,
                "display_name": m_cfg["display_name"],
                "owner": m_cfg["owner"],
                "paradigm": m_cfg["paradigm"],
                "uses_msa": m_cfg["uses_msa"],
                "native_resolution": m_cfg["native_resolution"],
                "target_frames": m_cfg["target_frames"],
                "status": status,
                "found_frames": n_found,
                "valid_frames": n_valid,
                "selected_for_docking": len(selected),
                "best_pocket_rmsd_3ip0": best_pkt_3ip0,
                "median_pocket_rmsd_3ip0": med_pkt_3ip0,
                "best_pocket_rmsd_1hka": best_pkt_1hka,
                "best_loop3_rmsd_3ip0": best_loop3_3ip0,
                "best_global_ca_rmsd_3ip0": best_global_3ip0,
                "open_hits_strict": n_hits_strict,
                "hit_rate_strict_pct": hit_rate_strict,
                "open_hits_relaxed": n_hits_relaxed,
                "hit_rate_relaxed_pct": hit_rate_relaxed,
                "holo_biased_pct": holo_bias_pct,
                **boot_sum,
                "max_hhs_cavity_grid_vol": max_cav_vol,
                "max_fpocket_volume": max_fp_vol,
                "max_fpocket_druggability": max_fp_drug,
                "gpu_model": meta.get("gpu_model"),
                "peak_vram_gb": meta.get("peak_vram_gb"),
                "total_runtime_seconds": runtime_s_val,
                "avg_seconds_per_frame": round(avg_s_val, 3) if np.isfinite(avg_s_val) else float("nan"),
                "valid_frames_per_min": frames_per_min,
                "open_hits_per_min": hits_per_min,
            }
        )

    summary_df = pd.DataFrame(summary_rows)
    boot_df = pd.DataFrame(
        boot_details,
        columns=["model_id", "repeat", "sample_size", "best_pocket_heavy_rmsd_3ip0", "hit_rate_strict_pct"],
    )
    manifest_df = pd.DataFrame(manifest_rows)

    summary_df.to_csv(tbl_dir / "model_summary.csv", index=False)
    boot_df.to_csv(tbl_dir / "bootstrap_n100.csv", index=False)
    if export_selected:
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_df.to_csv(manifest_path, index=False)
        current = set(manifest_df["relative_pdb_path"])
        for mid in manifest_df["model_id"].unique():
            if mid == "control":
                continue
            for old in (sel_root / mid).glob(f"{mid}_sel[0-9][0-9]_*.pdb"):
                if old.relative_to(sel_root).as_posix() not in current:
                    old.unlink()
        print(f"[ok] Exported {len(manifest_df)} aligned docking structures & manifest -> {manifest_path}")

    print(f"[ok] Saved per_frame_metrics.csv ({len(merged)} rows) and model_summary.csv ({len(summary_df)} models) -> {tbl_dir}")
    return merged, summary_df, manifest_df


def main() -> None:
    parser = argparse.ArgumentParser(description="Aggregate ensemble statistics and select Top 10 conformations per model.")
    parser.add_argument("--config", type=str, default=None, help="Path to project_config.yaml")
    parser.add_argument("--ensembles-dir", type=str, default=None, help="Override data/ensembles directory")
    parser.add_argument("--tables-dir", type=str, default=None, help="Override results/tables directory")
    parser.add_argument("--clustering-dir", type=str, default=None, help="Override results/clustering directory")
    parser.add_argument("--fpocket-dir", type=str, default=None, help="Override results/fpocket directory")
    parser.add_argument("--selected-dir", type=str, default=None, help="Override data/selected_for_docking directory")
    parser.add_argument("--no-export", action="store_true", help="Compute summary tables without overwriting selected PDBs")
    args = parser.parse_args()

    cfg = load_config(args.config)
    run_summary_and_selection(
        cfg=cfg,
        ensembles_dir=Path(args.ensembles_dir) if args.ensembles_dir else None,
        tables_dir=Path(args.tables_dir) if args.tables_dir else None,
        clustering_dir=Path(args.clustering_dir) if args.clustering_dir else None,
        fpocket_dir=Path(args.fpocket_dir) if args.fpocket_dir else None,
        selected_dir=Path(args.selected_dir) if args.selected_dir else None,
        export_selected=not args.no_export,
    )


if __name__ == "__main__":
    main()
