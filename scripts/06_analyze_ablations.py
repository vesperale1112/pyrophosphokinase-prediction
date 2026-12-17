#!/usr/bin/env python3
"""Independent ablation analysis for controls outside the 7 primary models.

Analyzes the two supplementary ablation controls defined in project documentation:
  1. `atmos_1hka_init` (500 frames): ATMOS initialized from Apo crystal 1HKA_clean.pdb,
     paired against primary `atmos` (500 frames, initialized from alphafold3_frame_0001.pdb)
     to test initial-structure sensitivity across matched seeds 101-105.
  2. `bioemu2_holo` (25 frames): BioEmu2 equilibrium sampling with co-folded HHS ligand,
     paired against primary `bioemu2` (Apo equilibrium, 500 frames) and `bioemu2_static`
     (Apo static predict_structure, 25 frames) to quantify ligand-induced fit.

All metrics use the exact same Stage 3 definitions and code paths as `scripts/01..05`
(validation, dual-reference RMSD, built-in HHS cavity geometry, external fpocket,
open-pocket hit criteria, and N=100 bootstrap) without modifying any primary table,
primary PCA fit, or Stage 4 docking manifest.

Outputs under `results/ablations/`:
  - ablation_per_frame_metrics.csv
  - ablation_summary.csv
  - ablation_bootstrap_n100.csv
  - atmos_init_seed_comparison.csv
  - bioemu2_holo_ligand_metrics.csv
  - bioemu2_mode_comparison.csv
"""

from __future__ import annotations

import argparse
import concurrent.futures
import importlib
import re
import shutil
import tempfile
from pathlib import Path
from typing import Any

import biotite.structure.io.xtc as xtc
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA

from utils.utils_structure import (
    BACKBONE_ATOMS,
    align_by_residues,
    filter_protein_heavy,
    get_extended_pocket_residues,
    get_pocket_motif_residues,
    get_rigid_core_residues,
    list_model_pdbs,
    load_config,
    load_fasta_sequence,
    load_json,
    load_structure_cif,
    load_structure_pdb,
    match_common_atoms,
    resolve_path,
    write_clean_pdb,
)

ABLATION_SPECS: list[dict[str, str]] = [
    {
        "id": "atmos_1hka_init",
        "display_name": "ATMOS (1HKA Apo-Init Control)",
        "ablation_role": "initial_structure_sensitivity",
        "paired_primary_model": "atmos",
    },
    {
        "id": "bioemu2_holo",
        "display_name": "BioEmu2 (Holo + HHS Equilibrium Control)",
        "ablation_role": "ligand_induced_fit_control",
        "paired_primary_model": "bioemu2",
    },
]


def load_source_manifest(model_dir: Path) -> dict[str, dict[str, Any]]:
    """Read optional local source_manifest.csv to attach seed and trajectory step provenance."""
    manifest_path = model_dir / "source_manifest.csv"
    if not manifest_path.exists():
        return {}
    df = pd.read_csv(manifest_path)
    out: dict[str, dict[str, Any]] = {}
    for _, row in df.iterrows():
        fid = str(row["frame_id"])
        seed = str(row.get("seed_or_cluster", ""))
        src = str(row.get("source_file", ""))
        notes = str(row.get("notes", ""))
        step = np.nan
        m_traj = re.search(r"traj_frame=(\d+)", notes)
        if m_traj:
            step = int(m_traj.group(1))
        else:
            m_fr = re.search(r"#frame_(\d+)", src)
            if m_fr:
                step = int(m_fr.group(1)) + 1
        out[fid] = {
            "source_seed": seed,
            "source_step": step,
            "source_file": src,
        }
    return out


def fit_primary_pca_model(
    cfg: dict[str, Any],
    primary_val_csv: Path,
    primary_pca_csv: Path,
    holo_ref: Any,
    apo_ref: Any,
    core_res: list[int],
    pocket_ext_res: list[int],
) -> tuple[PCA, int] | tuple[None, int]:
    """Refit the exact read-only primary PCA basis to project ablation frames consistently."""
    if not primary_val_csv.exists() or not primary_pca_csv.exists():
        return None, 0

    chain_id = cfg["project"]["chain_id"]
    an_cfg = cfg["analysis"]
    val_df = pd.read_csv(primary_val_csv)
    valid_df = val_df[val_df["is_valid"] == True].copy().reset_index(drop=True)  # noqa: E712

    def extract_pca_vec(prot_arr: Any) -> np.ndarray:
        aligned, _, _ = align_by_residues(holo_ref, prot_arr, align_res_ids=core_res, atom_names=("CA",))
        ref_m, mob_m = match_common_atoms(holo_ref, aligned)
        pca_mask = np.isin(ref_m.res_id, pocket_ext_res) & np.isin(ref_m.atom_name, BACKBONE_ATOMS)
        return mob_m[pca_mask].coord.astype(np.float64).reshape(-1)

    frame_vecs = []
    for _, row in valid_df.iterrows():
        pdb_path = resolve_path(cfg, row["pdb_path"])
        if not pdb_path.exists():
            return None, 0
        prot = filter_protein_heavy(
            load_structure_pdb(pdb_path, altloc="occupancy"),
            chain_id=chain_id,
            canonical_sort=True,
        )
        frame_vecs.append(extract_pca_vec(prot))

    if len(frame_vecs) < 2:
        return None, 0

    X_models = np.vstack(frame_vecs)
    req_k = int(an_cfg.get("pca_n_components", 5))
    n_comp = min(req_k, len(X_models) - 1, X_models.shape[1])
    pca = PCA(n_components=n_comp, random_state=int(an_cfg.get("random_seed", 42)))
    pca.fit(X_models)

    # Verify exact alignment with primary pca_projection.csv on controls (guard against sign flips)
    primary_pca = pd.read_csv(primary_pca_csv)
    X_ctrl = np.vstack([extract_pca_vec(apo_ref), extract_pca_vec(holo_ref)])
    proj_ctrl = pca.transform(X_ctrl)
    ref_rows = []
    for ctrl_id in ["1HKA_apo_control", "3IP0_holo_control"]:
        sub = primary_pca[(primary_pca["model_id"] == "control") & (primary_pca["frame_id"] == ctrl_id)]
        if not sub.empty:
            ref_rows.append([float(sub[f"pc{c + 1}"].iloc[0]) for c in range(n_comp)])
    if len(ref_rows) == 2:
        ref_ctrl = np.asarray(ref_rows, dtype=np.float64)
        for c in range(n_comp):
            if np.allclose(ref_ctrl[:, c], proj_ctrl[:, c], atol=1e-2):
                continue
            if np.allclose(ref_ctrl[:, c], -proj_ctrl[:, c], atol=1e-2):
                pca.components_[c] *= -1.0
                proj_ctrl[:, c] *= -1.0
            else:
                raise RuntimeError(
                    f"Primary PCA reproduction mismatch on controls pc{c + 1}: "
                    f"expected {ref_ctrl[:, c].tolist()}, got {proj_ctrl[:, c].tolist()}"
                )
    return pca, n_comp


def evaluate_bioemu2_holo_cofolded_ligand(
    cfg: dict[str, Any],
    holo_ref: Any,
    hhs_heavy: Any,
    hhs_centroid: np.ndarray,
    core_res: list[int],
    holo_df: pd.DataFrame,
    raw_holo_dir: Path,
) -> pd.DataFrame:
    """Evaluate co-folded HHS ligand pose accuracy from raw BioEmu2 Holo complex trajectories."""
    cols = [
        "model_id",
        "frame_id",
        "source_seed",
        "source_step",
        "pocket_heavy_rmsd_3ip0",
        "hhs_clash_count",
        "is_open_strict",
        "cofolded_hhs_n_matched_atoms",
        "cofolded_hhs_centroid_dist",
        "cofolded_hhs_heavy_rmsd_direct",
        "cofolded_hhs_heavy_rmsd_sym",
        "cofolded_hhs_pose_success_lt2A",
    ]
    if not raw_holo_dir.exists() or holo_df.empty:
        return pd.DataFrame(columns=cols)

    hhs_ref_map = {
        str(a).strip(): xyz
        for a, xyz in zip(hhs_heavy.atom_name, hhs_heavy.coord.astype(np.float64))
    }
    cache_stacks: dict[str, Any] = {}
    rows: list[dict[str, Any]] = []

    for _, row in holo_df.iterrows():
        src = str(row.get("source_file", ""))
        m = re.match(r"^([^/]+)/samples\.xtc#frame_(\d+)$", src)
        if not m:
            continue
        batch_name, frame_idx_str = m.group(1), m.group(2)
        frame_idx = int(frame_idx_str)
        bdir = raw_holo_dir / batch_name
        if not (bdir / "topology.cif").exists() or not (bdir / "samples.xtc").exists():
            continue
        if batch_name not in cache_stacks:
            topo = load_structure_cif(bdir / "topology.cif", altloc="occupancy", model=1)
            cache_stacks[batch_name] = xtc.XTCFile.read(str(bdir / "samples.xtc")).get_structure(template=topo)
        stack = cache_stacks[batch_name]
        fr = stack[frame_idx]

        prot = filter_protein_heavy(fr, chain_id="A", canonical_sort=True)
        _, tf, _ = align_by_residues(holo_ref, prot, align_res_ids=core_res, atom_names=("CA",))

        lig = fr[fr.res_name == cfg["project"]["ligand_resname"]]
        lig_elem = np.char.upper(lig.element.astype(str))
        lig_h = lig[(lig_elem != "H") & (lig_elem != "D")]
        lig_aligned = tf.apply(lig_h)

        c_dist = float(np.linalg.norm(lig_aligned.coord.astype(np.float64).mean(axis=0) - hhs_centroid))
        mob_map = {
            str(a).strip(): xyz
            for a, xyz in zip(lig_aligned.atom_name, lig_aligned.coord.astype(np.float64))
        }
        common = sorted(set(hhs_ref_map) & set(mob_map))
        rmsd_direct = float("nan")
        rmsd_sym = float("nan")
        if len(common) == len(hhs_ref_map):
            r_xyz = np.array([hhs_ref_map[k] for k in common], dtype=np.float64)
            m_xyz = np.array([mob_map[k] for k in common], dtype=np.float64)
            rmsd_direct = float(np.sqrt(np.mean(np.sum((r_xyz - m_xyz) ** 2, axis=1))))
            rmsd_sym = rmsd_direct
            # Exact carboxylate oxygen symmetry swap (O6A <-> O6B)
            if "O6A" in mob_map and "O6B" in mob_map:
                mob_swap = dict(mob_map)
                mob_swap["O6A"], mob_swap["O6B"] = mob_swap["O6B"], mob_swap["O6A"]
                m_xyz_swap = np.array([mob_swap[k] for k in common], dtype=np.float64)
                rmsd_sym = min(rmsd_sym, float(np.sqrt(np.mean(np.sum((r_xyz - m_xyz_swap) ** 2, axis=1)))))

        rows.append(
            {
                "model_id": "bioemu2_holo",
                "frame_id": str(row["frame_id"]),
                "source_seed": str(row.get("source_seed", "")),
                "source_step": int(row["source_step"]) if pd.notna(row.get("source_step")) else np.nan,
                "pocket_heavy_rmsd_3ip0": round(float(row["pocket_heavy_rmsd_3ip0"]), 4),
                "hhs_clash_count": int(row["hhs_clash_count"]),
                "is_open_strict": bool(row["is_open_strict"]),
                "cofolded_hhs_n_matched_atoms": len(common),
                "cofolded_hhs_centroid_dist": round(c_dist, 4),
                "cofolded_hhs_heavy_rmsd_direct": round(rmsd_direct, 4) if np.isfinite(rmsd_direct) else np.nan,
                "cofolded_hhs_heavy_rmsd_sym": round(rmsd_sym, 4) if np.isfinite(rmsd_sym) else np.nan,
                "cofolded_hhs_pose_success_lt2A": bool(np.isfinite(rmsd_sym) and rmsd_sym < 2.0),
            }
        )

    return pd.DataFrame(rows, columns=cols)


def build_atmos_seed_comparison(
    primary_per_frame: pd.DataFrame,
    ablation_per_frame: pd.DataFrame,
    ens_root: Path,
) -> pd.DataFrame:
    """Compare primary ATMOS (AF3 init) vs ablation ATMOS (1HKA init) per matched seed."""
    atmos_primary = primary_per_frame[primary_per_frame["model_id"] == "atmos"].copy()
    atmos_ablation = ablation_per_frame[ablation_per_frame["model_id"] == "atmos_1hka_init"].copy()

    # Attach provenance to primary atmos if not already present
    prov_primary = load_source_manifest(ens_root / "atmos")
    atmos_primary["source_seed"] = atmos_primary["frame_id"].map(lambda f: prov_primary.get(str(f), {}).get("source_seed", ""))
    atmos_primary["source_step"] = atmos_primary["frame_id"].map(lambda f: prov_primary.get(str(f), {}).get("source_step", np.nan))

    rows: list[dict[str, Any]] = []
    for mid, init_label, df_sub in [
        ("atmos", "alphafold3_frame_0001 (Holo-like)", atmos_primary),
        ("atmos_1hka_init", "1HKA_clean (Apo crystal)", atmos_ablation),
    ]:
        if df_sub.empty:
            continue
        seeds = sorted(s for s in df_sub["source_seed"].dropna().unique() if s)
        groups: list[tuple[str, pd.DataFrame]] = [(s, df_sub[df_sub["source_seed"] == s]) for s in seeds]
        groups.append(("ALL", df_sub))

        for seed_label, g in groups:
            early = g[g["source_step"] <= 10] if "source_step" in g else pd.DataFrame()
            late = g[g["source_step"] >= 91] if "source_step" in g else pd.DataFrame()
            rows.append(
                {
                    "model_id": mid,
                    "init_structure": init_label,
                    "seed": seed_label,
                    "n_frames": int(len(g)),
                    "pocket_3ip0_min": round(float(g["pocket_heavy_rmsd_3ip0"].min()), 4),
                    "pocket_3ip0_median": round(float(g["pocket_heavy_rmsd_3ip0"].median()), 4),
                    "pocket_3ip0_mean": round(float(g["pocket_heavy_rmsd_3ip0"].mean()), 4),
                    "pocket_3ip0_max": round(float(g["pocket_heavy_rmsd_3ip0"].max()), 4),
                    "pocket_1hka_min": round(float(g["pocket_heavy_rmsd_1hka"].min()), 4),
                    "pocket_1hka_median": round(float(g["pocket_heavy_rmsd_1hka"].median()), 4),
                    "loop2_3ip0_median": round(float(g["loop2_heavy_rmsd_3ip0"].median()), 4),
                    "loop3_3ip0_median": round(float(g["loop3_heavy_rmsd_3ip0"].median()), 4),
                    "trp89_dist_min": round(float(g["trp89_ca_to_hhs_dist"].min()), 4),
                    "trp89_dist_median": round(float(g["trp89_ca_to_hhs_dist"].median()), 4),
                    "trp89_dist_max": round(float(g["trp89_ca_to_hhs_dist"].max()), 4),
                    "open_hits_strict": int(g["is_open_strict"].sum()),
                    "hit_rate_strict_pct": round(float(g["is_open_strict"].mean() * 100.0), 2),
                    "open_hits_relaxed": int(g["is_open_relaxed"].sum()),
                    "hit_rate_relaxed_pct": round(float(g["is_open_relaxed"].mean() * 100.0), 2),
                    "holo_biased_pct": round(float(g["closer_to_holo"].mean() * 100.0), 2),
                    "early_1_10_pocket_3ip0_median": round(float(early["pocket_heavy_rmsd_3ip0"].median()), 4)
                    if not early.empty
                    else np.nan,
                    "late_91_100_pocket_3ip0_median": round(float(late["pocket_heavy_rmsd_3ip0"].median()), 4)
                    if not late.empty
                    else np.nan,
                }
            )
    return pd.DataFrame(rows)


def build_bioemu2_mode_comparison(
    primary_per_frame: pd.DataFrame,
    ablation_per_frame: pd.DataFrame,
    lig_df: pd.DataFrame,
) -> pd.DataFrame:
    """Compare BioEmu2 across Apo static, Apo equilibrium, and Holo+HHS equilibrium modes."""
    rows: list[dict[str, Any]] = []
    specs = [
        ("bioemu2_static", "Apo static (predict_structure, step_scale=1.5)", False, primary_per_frame),
        ("bioemu2", "Apo equilibrium (sample_equilibrium, step_scale=1.0)", False, primary_per_frame),
        ("bioemu2_holo", "Holo + HHS equilibrium (induced-fit ablation control)", True, ablation_per_frame),
    ]
    for mid, mode_desc, has_lig, src_df in specs:
        g = src_df[src_df["model_id"] == mid]
        if g.empty:
            continue
        fp_matched_df = g[g["fpocket_status"] == "matched"] if "fpocket_status" in g else pd.DataFrame()
        fp_matched = int(len(fp_matched_df))
        rec: dict[str, Any] = {
            "model_id": mid,
            "mode_description": mode_desc,
            "ligand_included_during_sampling": has_lig,
            "n_valid_frames": int(len(g)),
            "pocket_3ip0_min": round(float(g["pocket_heavy_rmsd_3ip0"].min()), 4),
            "pocket_3ip0_median": round(float(g["pocket_heavy_rmsd_3ip0"].median()), 4),
            "pocket_3ip0_max": round(float(g["pocket_heavy_rmsd_3ip0"].max()), 4),
            "pocket_1hka_min": round(float(g["pocket_heavy_rmsd_1hka"].min()), 4),
            "pocket_1hka_median": round(float(g["pocket_heavy_rmsd_1hka"].median()), 4),
            "loop2_3ip0_median": round(float(g["loop2_heavy_rmsd_3ip0"].median()), 4),
            "loop3_3ip0_median": round(float(g["loop3_heavy_rmsd_3ip0"].median()), 4),
            "trp89_dist_median": round(float(g["trp89_ca_to_hhs_dist"].median()), 4),
            "open_hits_strict": int(g["is_open_strict"].sum()),
            "hit_rate_strict_pct": round(float(g["is_open_strict"].mean() * 100.0), 2),
            "open_hits_relaxed": int(g["is_open_relaxed"].sum()),
            "hit_rate_relaxed_pct": round(float(g["is_open_relaxed"].mean() * 100.0), 2),
            "holo_biased_pct": round(float(g["closer_to_holo"].mean() * 100.0), 2),
            "median_hhs_cavity_grid_vol": round(float(g["hhs_cavity_grid_vol"].median()), 2),
            "fpocket_matched_count": fp_matched,
            "fpocket_match_rate_pct": round(fp_matched / len(g) * 100.0, 2),
            "median_fpocket_volume_matched": round(float(fp_matched_df["fpocket_volume"].median()), 2)
            if fp_matched > 0
            else np.nan,
            "max_fpocket_volume": round(float(g["fpocket_volume"].max()), 2)
            if "fpocket_volume" in g and g["fpocket_volume"].notna().any()
            else np.nan,
            "cofolded_hhs_rmsd_min": round(float(lig_df["cofolded_hhs_heavy_rmsd_sym"].min()), 4)
            if has_lig and not lig_df.empty
            else np.nan,
            "cofolded_hhs_rmsd_median": round(float(lig_df["cofolded_hhs_heavy_rmsd_sym"].median()), 4)
            if has_lig and not lig_df.empty
            else np.nan,
            "cofolded_hhs_pose_lt2A_count": int(lig_df["cofolded_hhs_pose_success_lt2A"].sum())
            if has_lig and not lig_df.empty
            else np.nan,
            "cofolded_hhs_pose_lt2A_pct": round(float(lig_df["cofolded_hhs_pose_success_lt2A"].mean() * 100.0), 2)
            if has_lig and not lig_df.empty
            else np.nan,
        }
        rows.append(rec)
    return pd.DataFrame(rows)


def run_ablation_analysis(
    cfg: dict[str, Any],
    output_dir: Path,
    skip_fpocket: bool = False,
) -> None:
    mod_val = importlib.import_module("01_validate_ensembles")
    mod_rmsd = importlib.import_module("02_compute_rmsd")
    mod_pkt = importlib.import_module("04_detect_pockets")
    mod_sum = importlib.import_module("05_summarize_and_select")

    paths = cfg["paths"]
    sdef = cfg["structure_definitions"]
    val_cfg = cfg["validation"]
    an_cfg = cfg["analysis"]
    fp_cfg = an_cfg["fpocket"]
    boot_cfg = an_cfg["bootstrap"]
    chain_id = cfg["project"]["chain_id"]
    root = Path(cfg["_repo_root"])
    ens_root = resolve_path(cfg, paths["ensembles_dir"])
    tables_dir = resolve_path(cfg, paths["tables_dir"])
    clustering_dir = resolve_path(cfg, paths["clustering_dir"])

    ref_seq = load_fasta_sequence(resolve_path(cfg, paths["fasta_file"]))
    apo_ref = filter_protein_heavy(
        load_structure_pdb(resolve_path(cfg, paths["apo_clean_pdb"]), altloc="occupancy"),
        chain_id=chain_id,
        canonical_sort=True,
    )
    holo_ref = filter_protein_heavy(
        load_structure_pdb(resolve_path(cfg, paths["holo_clean_pdb"]), altloc="occupancy"),
        chain_id=chain_id,
        canonical_sort=True,
    )
    ref_atom_keys = {(int(r), str(a).strip()) for r, a in zip(holo_ref.res_id, holo_ref.atom_name)}

    hhs_lig = load_structure_pdb(resolve_path(cfg, paths["ligand_crystal_pdb"]), altloc="all")
    hhs_elem = np.char.upper(hhs_lig.element.astype(str))
    hhs_heavy = hhs_lig[(hhs_elem != "H") & (hhs_elem != "D")]
    hhs_coords = hhs_heavy.coord.astype(np.float64)
    hhs_centroid = hhs_coords.mean(axis=0)

    core_res = get_rigid_core_residues(cfg)
    pocket_res = get_pocket_motif_residues(cfg)
    pocket_ext_res = get_extended_pocket_residues(cfg)
    loop2_res = sorted(int(r) for r in sdef["loop2_residues"])
    loop3_res = sorted(int(r) for r in sdef["loop3_residues"])

    spacing = float(an_cfg.get("cavity_grid_spacing_angstrom", 1.0))
    padding = float(an_cfg.get("cavity_box_padding_angstrom", 3.5))
    probe_grid = mod_pkt.build_hhs_probe_grid(
        hhs_coords,
        spacing=spacing,
        padding=padding,
        max_dist_to_hhs=an_cfg["cavity_max_dist_to_hhs_angstrom"],
    )
    voxel_vol = spacing ** 3
    clash_cutoff = float(an_cfg.get("hhs_clash_cutoff_angstrom", 2.2))
    shell_min = float(an_cfg.get("hhs_contact_shell_min_angstrom", 2.8))
    shell_max = float(an_cfg.get("hhs_contact_shell_max_angstrom", 5.5))
    match_cutoff = float(fp_cfg.get("site_match_cutoff_angstrom", 4.5))

    fpocket_bin = shutil.which("fpocket")
    use_fpocket = bool(fp_cfg.get("enabled", True)) and (not skip_fpocket) and (fpocket_bin is not None)
    if not use_fpocket:
        print("[ablation] External fpocket disabled or unavailable; computing built-in geometry only.")

    # Optional read-only projection onto primary PCA space
    primary_pca_model, primary_n_comp = fit_primary_pca_model(
        cfg=cfg,
        primary_val_csv=tables_dir / "validation_report.csv",
        primary_pca_csv=clustering_dir / "pca_projection.csv",
        holo_ref=holo_ref,
        apo_ref=apo_ref,
        core_res=core_res,
        pocket_ext_res=pocket_ext_res,
    )
    if primary_pca_model is not None:
        print(f"[ablation] Projecting ablation frames onto primary {primary_n_comp}-PC coordinate system (read-only).")

    output_dir.mkdir(parents=True, exist_ok=True)

    all_frame_rows: list[dict[str, Any]] = []
    pca_vecs: list[np.ndarray] = []
    val_counts: dict[str, tuple[int, int]] = {}

    with tempfile.TemporaryDirectory(prefix="hppk_ablation_fpocket_") as tmp_dir_str:
        tmp_root = Path(tmp_dir_str)
        fpocket_tasks: list[tuple[str, str, str, np.ndarray, float]] = []

        for spec in ABLATION_SPECS:
            mid = spec["id"]
            mdir = ens_root / mid
            pdbs = list_model_pdbs(mdir)
            prov_map = load_source_manifest(mdir)
            valid_cnt = 0

            for p in pdbs:
                vrec = mod_val.validate_single_pdb(
                    pdb_path=p,
                    model_id=mid,
                    ref_seq=ref_seq,
                    ref_atom_keys=ref_atom_keys,
                    max_cn=float(val_cfg["max_peptide_bond_cn_angstrom"]),
                    max_caca=float(val_cfg["max_ca_ca_angstrom"]),
                    require_all_heavy=bool(val_cfg["require_all_heavy_atoms"]),
                    ligand_resname=cfg["project"]["ligand_resname"],
                    altloc_policy=sdef["altloc_policy"],
                )
                if not vrec["is_valid"]:
                    continue
                valid_cnt += 1

                rel_pdb = p.absolute().relative_to(root).as_posix() if p.absolute().is_relative_to(root) else str(p)
                prot = filter_protein_heavy(
                    load_structure_pdb(p, altloc="occupancy"),
                    chain_id=chain_id,
                    canonical_sort=True,
                )
                rrec = mod_rmsd.compute_frame_rmsd_record(
                    prot_atoms=prot,
                    apo_ref=apo_ref,
                    holo_ref=holo_ref,
                    hhs_centroid=hhs_centroid,
                    core_res=core_res,
                    pocket_res=pocket_res,
                    pocket_ext_res=pocket_ext_res,
                    loop2_res=loop2_res,
                    loop3_res=loop3_res,
                    gate_residues=sdef["gate_residues"],
                    model_id=mid,
                    frame_id=p.stem,
                    pdb_path=rel_pdb,
                )
                rrec["core_rmsd_warning"] = bool(
                    rrec["core_ca_rmsd_3ip0"] > float(val_cfg["min_core_fold_ca_rmsd_warning"])
                )

                aligned, _, _ = align_by_residues(holo_ref, prot, align_res_ids=core_res, atom_names=("CA",))
                geom = mod_pkt.compute_builtin_hhs_geometry(
                    prot_coords=aligned.coord.astype(np.float64),
                    hhs_coords=hhs_coords,
                    probe_grid=probe_grid,
                    voxel_vol=voxel_vol,
                    clash_cutoff=clash_cutoff,
                    shell_min=shell_min,
                    shell_max=shell_max,
                    ray_radius=an_cfg["cavity_ray_radius_angstrom"],
                    ray_cos_cutoff=an_cfg["cavity_ray_cos_cutoff"],
                    min_burial_fraction=an_cfg["cavity_min_burial_fraction"],
                )

                if primary_pca_model is not None:
                    ref_m, mob_m = match_common_atoms(holo_ref, aligned)
                    pca_mask = np.isin(ref_m.res_id, pocket_ext_res) & np.isin(ref_m.atom_name, BACKBONE_ATOMS)
                    pca_vecs.append(mob_m[pca_mask].coord.astype(np.float64).reshape(-1))

                prov = prov_map.get(p.stem, {})
                rec: dict[str, Any] = {
                    **rrec,
                    **geom,
                    "fpocket_status": "skipped" if not use_fpocket else "pending",
                    "fpocket_matched_id": np.nan,
                    "fpocket_volume": np.nan,
                    "fpocket_druggability": np.nan,
                    "fpocket_score": np.nan,
                    "fpocket_n_alpha_spheres": np.nan,
                    "fpocket_hhs_overlap_pts": np.nan,
                    "is_valid": True,
                    "n_residues": vrec["n_residues"],
                    "n_heavy_atoms": vrec["n_heavy_atoms"],
                    "mean_bfactor": vrec["mean_bfactor"],
                    "mean_plddt": vrec["mean_plddt"],
                    "source_seed": prov.get("source_seed", ""),
                    "source_step": prov.get("source_step", np.nan),
                    "source_file": prov.get("source_file", ""),
                }
                all_frame_rows.append(rec)

                if use_fpocket:
                    tmp_pdb = tmp_root / mid / f"{p.stem}.pdb"
                    write_clean_pdb(aligned, tmp_pdb)
                    fpocket_tasks.append((mid, p.stem, str(tmp_pdb), hhs_coords, match_cutoff))

            val_counts[mid] = (len(pdbs), valid_cnt)
            print(f"[ablation] {mid:16s}: {valid_cnt}/{len(pdbs)} valid all-atom structures")

        if use_fpocket and fpocket_tasks:
            n_workers = max(1, int(fp_cfg.get("n_workers", 4)))
            print(f"[ablation] Running fpocket on {len(fpocket_tasks)} ablation structures with {n_workers} workers...")
            fp_results: dict[tuple[str, str], dict[str, Any]] = {}
            with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as pool:
                for mid, fid, fp_out in pool.map(mod_pkt._fpocket_worker, fpocket_tasks):
                    fp_results[(mid, fid)] = fp_out
            for rec in all_frame_rows:
                key = (rec["model_id"], rec["frame_id"])
                if key in fp_results:
                    rec.update(fp_results[key])

    ablation_df = pd.DataFrame(all_frame_rows)

    if primary_pca_model is not None and len(pca_vecs) == len(ablation_df):
        X_proj = primary_pca_model.transform(np.vstack(pca_vecs))
        for c in range(primary_n_comp):
            ablation_df[f"primary_pc{c + 1}"] = np.round(X_proj[:, c], 4)

    strict_cut = float(an_cfg["open_pocket_rmsd_strict_cutoff"])
    relaxed_cut = float(an_cfg["open_pocket_rmsd_relaxed_cutoff"])
    max_global = float(an_cfg["max_global_ca_rmsd_valid"])
    max_clashes = int(an_cfg["max_hhs_clashes"])

    ablation_df["is_folded"] = ablation_df["global_ca_rmsd_3ip0"] <= max_global
    eligible = ablation_df["is_folded"] & (ablation_df["hhs_clash_count"] <= max_clashes)
    ablation_df["is_open_strict"] = eligible & (ablation_df["pocket_heavy_rmsd_3ip0"] <= strict_cut)
    ablation_df["is_open_relaxed"] = eligible & (ablation_df["pocket_heavy_rmsd_3ip0"] <= relaxed_cut)
    ablation_df["closer_to_holo"] = ablation_df["delta_pocket_rmsd"] > 0.0

    ablation_df.to_csv(output_dir / "ablation_per_frame_metrics.csv", index=False)

    # Summary & bootstrap
    summary_rows: list[dict[str, Any]] = []
    boot_rows_all: list[dict[str, Any]] = []
    boot_n = int(boot_cfg["sample_size"])
    boot_reps = int(boot_cfg["n_repeats"])
    base_seed = int(an_cfg["random_seed"]) + 100

    for idx, spec in enumerate(ABLATION_SPECS):
        mid = spec["id"]
        m_df = ablation_df[ablation_df["model_id"] == mid].copy()
        n_found, n_valid = val_counts.get(mid, (0, 0))
        meta_path = ens_root / mid / "run_metadata.json"
        meta = load_json(meta_path) if meta_path.exists() else {}

        status = meta.get("status", "pending")
        timing_matches = status == "completed" and meta.get("valid_frames") == n_valid
        runtime_s = meta.get("total_runtime_seconds") if timing_matches else None
        runtime_s_val = float(runtime_s) if runtime_s is not None else float("nan")
        avg_s = meta.get("avg_seconds_per_frame") if timing_matches else None
        avg_s_val = float(avg_s) if avg_s is not None else (
            runtime_s_val / n_valid if np.isfinite(runtime_s_val) and n_valid > 0 else float("nan")
        )

        n_hits_strict = int(m_df["is_open_strict"].sum()) if n_valid > 0 else 0
        n_hits_relaxed = int(m_df["is_open_relaxed"].sum()) if n_valid > 0 else 0
        fp_matched = int((m_df["fpocket_status"] == "matched").sum()) if n_valid > 0 else 0
        boot_sum, b_rows = mod_sum.bootstrap_subsampling(m_df, boot_n, boot_reps, base_seed + idx)
        boot_rows_all.extend(b_rows)

        summary_rows.append(
            {
                "model_id": mid,
                "display_name": spec["display_name"],
                "ablation_role": spec["ablation_role"],
                "paired_primary_model": spec["paired_primary_model"],
                "owner": meta.get("owner"),
                "paradigm": meta.get("paradigm"),
                "uses_msa": meta.get("uses_msa"),
                "ligand_included_during_sampling": meta.get("ligand_included_during_sampling"),
                "target_frames": meta.get("target_frames"),
                "status": status,
                "found_frames": n_found,
                "valid_frames": n_valid,
                "best_pocket_rmsd_3ip0": round(float(m_df["pocket_heavy_rmsd_3ip0"].min()), 4) if n_valid else np.nan,
                "median_pocket_rmsd_3ip0": round(float(m_df["pocket_heavy_rmsd_3ip0"].median()), 4) if n_valid else np.nan,
                "best_pocket_rmsd_1hka": round(float(m_df["pocket_heavy_rmsd_1hka"].min()), 4) if n_valid else np.nan,
                "median_pocket_rmsd_1hka": round(float(m_df["pocket_heavy_rmsd_1hka"].median()), 4) if n_valid else np.nan,
                "best_loop3_rmsd_3ip0": round(float(m_df["loop3_heavy_rmsd_3ip0"].min()), 4) if n_valid else np.nan,
                "median_trp89_dist": round(float(m_df["trp89_ca_to_hhs_dist"].median()), 4) if n_valid else np.nan,
                "best_global_ca_rmsd_3ip0": round(float(m_df["global_ca_rmsd_3ip0"].min()), 4) if n_valid else np.nan,
                "open_hits_strict": n_hits_strict,
                "hit_rate_strict_pct": round(n_hits_strict / n_valid * 100.0, 2) if n_valid else np.nan,
                "open_hits_relaxed": n_hits_relaxed,
                "hit_rate_relaxed_pct": round(n_hits_relaxed / n_valid * 100.0, 2) if n_valid else np.nan,
                "holo_biased_pct": round(float(m_df["closer_to_holo"].mean() * 100.0), 2) if n_valid else np.nan,
                **boot_sum,
                "median_hhs_cavity_grid_vol": round(float(m_df["hhs_cavity_grid_vol"].median()), 2) if n_valid else np.nan,
                "max_hhs_cavity_grid_vol": round(float(m_df["hhs_cavity_grid_vol"].max()), 2) if n_valid else np.nan,
                "fpocket_matched_count": fp_matched,
                "fpocket_match_rate_pct": round(fp_matched / n_valid * 100.0, 2) if n_valid else np.nan,
                "max_fpocket_volume": round(float(m_df["fpocket_volume"].max()), 2)
                if n_valid and m_df["fpocket_volume"].notna().any()
                else np.nan,
                "max_fpocket_druggability": round(float(m_df["fpocket_druggability"].max()), 4)
                if n_valid and m_df["fpocket_druggability"].notna().any()
                else np.nan,
                "gpu_model": meta.get("gpu_model"),
                "peak_vram_gb": meta.get("peak_vram_gb"),
                "total_runtime_seconds": runtime_s_val,
                "avg_seconds_per_frame": round(avg_s_val, 3) if np.isfinite(avg_s_val) else np.nan,
                "valid_frames_per_min": round(n_valid / (runtime_s_val / 60.0), 3)
                if np.isfinite(runtime_s_val) and runtime_s_val > 0 and n_valid
                else np.nan,
                "open_hits_per_min": round(n_hits_strict / (runtime_s_val / 60.0), 3)
                if np.isfinite(runtime_s_val) and runtime_s_val > 0 and n_valid
                else np.nan,
            }
        )

    pd.DataFrame(summary_rows).to_csv(output_dir / "ablation_summary.csv", index=False)
    pd.DataFrame(
        boot_rows_all,
        columns=["model_id", "repeat", "sample_size", "best_pocket_heavy_rmsd_3ip0", "hit_rate_strict_pct"],
    ).to_csv(output_dir / "ablation_bootstrap_n100.csv", index=False)

    # Co-folded HHS pose accuracy for bioemu2_holo (from raw complex trajectories if available)
    raw_holo_dir = ens_root / "_colab_work" / "bioemu2_controls" / "bioemu2_holo"
    lig_df = evaluate_bioemu2_holo_cofolded_ligand(
        cfg=cfg,
        holo_ref=holo_ref,
        hhs_heavy=hhs_heavy,
        hhs_centroid=hhs_centroid,
        core_res=core_res,
        holo_df=ablation_df[ablation_df["model_id"] == "bioemu2_holo"],
        raw_holo_dir=raw_holo_dir,
    )
    lig_df.to_csv(output_dir / "bioemu2_holo_ligand_metrics.csv", index=False)

    # Paired comparisons against primary Stage 3 outputs
    primary_pf_path = tables_dir / "per_frame_metrics.csv"
    if primary_pf_path.exists():
        primary_pf = pd.read_csv(primary_pf_path)
        atmos_cmp = build_atmos_seed_comparison(primary_pf, ablation_df, ens_root)
        atmos_cmp.to_csv(output_dir / "atmos_init_seed_comparison.csv", index=False)

        bioemu_cmp = build_bioemu2_mode_comparison(primary_pf, ablation_df, lig_df)
        bioemu_cmp.to_csv(output_dir / "bioemu2_mode_comparison.csv", index=False)
        print(f"[ok] Saved paired comparison tables -> {output_dir}")
    else:
        print(f"[warn] Primary {primary_pf_path} not found; skipped paired comparison tables.")

    print(f"[ok] Saved ablation analysis outputs ({len(ablation_df)} frames) -> {output_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Analyze independent ablation controls into results/ablations/.")
    parser.add_argument("--config", type=str, default=None, help="Path to project_config.yaml")
    parser.add_argument("--output-dir", type=str, default=None, help="Override results/ablations directory")
    parser.add_argument("--skip-fpocket", action="store_true", help="Skip external fpocket execution")
    args = parser.parse_args()

    cfg = load_config(args.config)
    out_dir = Path(args.output_dir) if args.output_dir else resolve_path(cfg, cfg["paths"]["results_dir"]) / "ablations"
    run_ablation_analysis(cfg=cfg, output_dir=out_dir, skip_fpocket=args.skip_fpocket)


if __name__ == "__main__":
    main()
