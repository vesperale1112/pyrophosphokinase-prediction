#!/usr/bin/env python3
"""Stage 3 Step 4: Cryptic pocket geometry & fpocket batch evaluation.

For every valid conformation (and 1HKA/3IP0 controls) aligned onto the 3IP0 rigid core:
  1. Always computes pure-Python HHS-site geometric pocket metrics:
     - hhs_min_heavy_dist: minimum protein heavy-atom distance to crystal HHS (A)
     - hhs_clash_count: count of protein heavy atoms < clash_cutoff (default 2.2 A) from crystal HHS
     - hhs_enclosure_contacts: count of protein heavy atoms in favorable contact shell [2.8, 5.5] A around HHS
     - hhs_cavity_grid_vol: clash-free, buried cavity grid volume (A^3) around the HHS site
       (default: within 3.5 A of HHS, >= 2.2 A from protein, enclosed in >= 75% of 26 directions)
  2. When `fpocket` is installed on PATH (and not skipped via --skip-fpocket):
     - Runs `fpocket -f <aligned_pdb>` in parallel
     - Matches detected pockets overlapping the crystal HHS binding site (within site_match_cutoff)
     - Extracts fpocket_volume, fpocket_druggability, fpocket_score, fpocket_n_alpha_spheres

Outputs:
  - results/fpocket/pocket_metrics.csv
"""

from __future__ import annotations

import argparse
import concurrent.futures
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from utils.utils_structure import (
    align_by_residues,
    filter_protein_heavy,
    get_rigid_core_residues,
    load_config,
    load_structure_pdb,
    resolve_path,
    write_clean_pdb,
)


def build_26_directions() -> np.ndarray:
    """Return 26 unit ray directions covering faces, edges, and corners of a 3D cube."""
    dirs = []
    for dx in (-1, 0, 1):
        for dy in (-1, 0, 1):
            for dz in (-1, 0, 1):
                if dx == 0 and dy == 0 and dz == 0:
                    continue
                v = np.array([dx, dy, dz], dtype=np.float64)
                dirs.append(v / np.linalg.norm(v))
    return np.array(dirs, dtype=np.float64)


RAY_DIRS_26 = build_26_directions()


def build_hhs_probe_grid(
    hhs_coords: np.ndarray,
    spacing: float = 1.0,
    padding: float = 3.5,
    max_dist_to_hhs: float = 3.5,
) -> np.ndarray:
    """Create a deterministic 3D voxel grid around the crystal HHS ligand in the 3IP0 frame."""
    mins = hhs_coords.min(axis=0) - padding
    maxs = hhs_coords.max(axis=0) + padding
    xs = np.arange(mins[0], maxs[0] + 1e-6, spacing)
    ys = np.arange(mins[1], maxs[1] + 1e-6, spacing)
    zs = np.arange(mins[2], maxs[2] + 1e-6, spacing)
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    pts = np.column_stack([gx.ravel(), gy.ravel(), gz.ravel()])
    d_hhs = cdist(pts, hhs_coords).min(axis=1)
    return pts[d_hhs <= max_dist_to_hhs]


def compute_builtin_hhs_geometry(
    prot_coords: np.ndarray,
    hhs_coords: np.ndarray,
    probe_grid: np.ndarray,
    voxel_vol: float,
    clash_cutoff: float = 2.2,
    shell_min: float = 2.8,
    shell_max: float = 5.5,
    ray_radius: float = 6.5,
    ray_cos_cutoff: float = 0.88,
    min_burial_fraction: float = 0.75,
) -> dict[str, Any]:
    """Compute clash, enclosure contact count, burial fraction, and buried pocket volume at the HHS site.

    Calibrated on 1HKA (Apo) vs 3IP0 (Holo):
      - 1HKA: buried_vol = 76 A^3, burial = 0.538, enclosure_contacts = 47
      - 3IP0: buried_vol = 208 A^3, burial = 0.778, enclosure_contacts = 76
    """
    d_prot_hhs = cdist(prot_coords, hhs_coords).min(axis=1)
    min_dist = float(d_prot_hhs.min())
    clash_count = int(np.sum(d_prot_hhs < clash_cutoff))
    enclosure_contacts = int(np.sum((d_prot_hhs >= shell_min) & (d_prot_hhs <= shell_max)))

    center = hhs_coords.mean(axis=0)
    near_prot = prot_coords[np.linalg.norm(prot_coords - center, axis=1) <= 15.0]

    d_grid_prot = cdist(probe_grid, near_prot) if len(near_prot) > 0 else np.full((len(probe_grid), 1), 99.0)
    free_mask = d_grid_prot.min(axis=1) >= clash_cutoff
    free_pts = probe_grid[free_mask]

    buried_count = 0
    mean_burial = 0.0
    if len(free_pts) > 0 and len(near_prot) > 0:
        diff = near_prot[None, :, :] - free_pts[:, None, :]  # (G, P, 3)
        dist = np.linalg.norm(diff, axis=2)  # (G, P)
        within_r = (dist > 0.1) & (dist <= ray_radius)
        safe_dist = np.where(dist > 1e-6, dist, 1.0)
        u = diff / safe_dist[:, :, None]
        dots = np.einsum("gpk,dk->gpd", u, RAY_DIRS_26)
        hit_dir = np.any(within_r[:, :, None] & (dots >= ray_cos_cutoff), axis=1)  # (G, 26)
        burial_fracs = hit_dir.mean(axis=1)
        buried_count = int(np.sum(burial_fracs >= min_burial_fraction))
        mean_burial = float(np.mean(burial_fracs))

    return {
        "hhs_min_heavy_dist": round(min_dist, 4),
        "hhs_clash_count": clash_count,
        "hhs_enclosure_contacts": enclosure_contacts,
        "hhs_burial_fraction": round(mean_burial, 4),
        "hhs_cavity_grid_vol": round(buried_count * voxel_vol, 2),
    }


def parse_fpocket_info(info_path: Path) -> dict[int, dict[str, float]]:
    """Parse fpocket `<stem>_info.txt` into {pocket_id: {score, druggability, volume, n_alpha}}."""
    pockets: dict[int, dict[str, float]] = {}
    if not info_path.exists():
        return pockets
    current_id: int | None = None
    for line in info_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        m = re.match(r"^\s*Pocket\s+(\d+)\s*:", line)
        if m:
            current_id = int(m.group(1))
            pockets[current_id] = {}
            continue
        if current_id is None or ":" not in line:
            continue
        key, val = line.split(":", 1)
        key = key.strip().lower()
        try:
            fval = float(val.strip())
        except ValueError:
            continue
        if key == "score":
            pockets[current_id]["fpocket_score"] = fval
        elif key == "druggability score":
            pockets[current_id]["fpocket_druggability"] = fval
        elif key == "number of alpha spheres":
            pockets[current_id]["fpocket_n_alpha_spheres"] = fval
        elif key == "volume":
            pockets[current_id]["fpocket_volume"] = fval
    return pockets


def parse_pqr_or_pdb_coords(path: Path) -> np.ndarray:
    coords: list[list[float]] = []
    if not path.exists():
        return np.empty((0, 3), dtype=np.float64)
    for line in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        if line.startswith(("ATOM", "HETATM")) and len(line) >= 54:
            try:
                coords.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            except ValueError:
                continue
    return np.array(coords, dtype=np.float64) if coords else np.empty((0, 3), dtype=np.float64)


def run_fpocket_single(
    aligned_pdb: Path,
    hhs_coords: np.ndarray,
    match_cutoff: float,
) -> dict[str, Any]:
    """Run fpocket on a single aligned PDB and match the pocket overlapping crystal HHS."""
    res = subprocess.run(
        ["fpocket", "-f", str(aligned_pdb)],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        check=False,
    )
    out_dir = aligned_pdb.parent / f"{aligned_pdb.stem}_out"
    info_file = out_dir / f"{aligned_pdb.stem}_info.txt"
    if res.returncode != 0 or not info_file.exists():
        return {
            "fpocket_status": f"error({res.returncode})",
            "fpocket_matched_id": np.nan,
            "fpocket_volume": np.nan,
            "fpocket_druggability": np.nan,
            "fpocket_score": np.nan,
            "fpocket_n_alpha_spheres": np.nan,
            "fpocket_hhs_overlap_pts": 0,
        }

    pockets_info = parse_fpocket_info(info_file)
    pockets_dir = out_dir / "pockets"

    best_pid: int | None = None
    best_overlap = 0
    best_vol = -1.0

    for pid, pinfo in pockets_info.items():
        # Prefer alpha-sphere vertices (_vert.pqr), fallback to _atm.pdb
        vert_file = pockets_dir / f"pocket{pid}_vert.pqr"
        atm_file = pockets_dir / f"pocket{pid}_atm.pdb"
        pts = parse_pqr_or_pdb_coords(vert_file)
        if len(pts) == 0:
            pts = parse_pqr_or_pdb_coords(atm_file)
        if len(pts) == 0:
            continue
        min_d = cdist(pts, hhs_coords).min(axis=1)
        n_overlap = int(np.sum(min_d <= match_cutoff))
        if n_overlap > 0:
            vol = float(pinfo.get("fpocket_volume", 0.0))
            if n_overlap > best_overlap or (n_overlap == best_overlap and vol > best_vol):
                best_overlap = n_overlap
                best_vol = vol
                best_pid = pid

    if best_pid is None:
        return {
            "fpocket_status": "no_hhs_pocket",
            "fpocket_matched_id": 0,
            "fpocket_volume": 0.0,
            "fpocket_druggability": 0.0,
            "fpocket_score": 0.0,
            "fpocket_n_alpha_spheres": 0,
            "fpocket_hhs_overlap_pts": 0,
        }

    chosen = pockets_info[best_pid]
    return {
        "fpocket_status": "matched",
        "fpocket_matched_id": best_pid,
        "fpocket_volume": round(float(chosen.get("fpocket_volume", 0.0)), 3),
        "fpocket_druggability": round(float(chosen.get("fpocket_druggability", 0.0)), 4),
        "fpocket_score": round(float(chosen.get("fpocket_score", 0.0)), 4),
        "fpocket_n_alpha_spheres": int(chosen.get("fpocket_n_alpha_spheres", 0)),
        "fpocket_hhs_overlap_pts": best_overlap,
    }


def _fpocket_worker(task: tuple[str, str, str, np.ndarray, float]) -> tuple[str, str, dict[str, Any]]:
    model_id, frame_id, pdb_str, hhs_coords, match_cutoff = task
    out = run_fpocket_single(Path(pdb_str), hhs_coords, match_cutoff)
    return model_id, frame_id, out


def run_pocket_detection(
    cfg: dict[str, Any],
    validation_csv: Path | None = None,
    output_dir: Path | None = None,
    skip_fpocket: bool = False,
) -> pd.DataFrame:
    paths = cfg["paths"]
    an_cfg = cfg["analysis"]
    fp_cfg = an_cfg["fpocket"]
    chain_id = cfg["project"]["chain_id"]

    val_path = validation_csv if validation_csv else resolve_path(cfg, paths["tables_dir"]) / "validation_report.csv"
    out_dir = output_dir if output_dir else resolve_path(cfg, paths["fpocket_dir"])
    out_dir.mkdir(parents=True, exist_ok=True)
    out_csv = out_dir / "pocket_metrics.csv"

    val_df = pd.read_csv(val_path)
    valid_df = val_df[val_df["is_valid"] == True].copy().reset_index(drop=True)  # noqa: E712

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
    hhs_lig = load_structure_pdb(resolve_path(cfg, paths["ligand_crystal_pdb"]), altloc="all")
    hhs_coords = hhs_lig.coord.astype(np.float64)

    core_res = get_rigid_core_residues(cfg)
    spacing = float(an_cfg.get("cavity_grid_spacing_angstrom", 1.0))
    padding = float(an_cfg.get("cavity_box_padding_angstrom", 3.5))
    probe_grid = build_hhs_probe_grid(hhs_coords, spacing=spacing, padding=padding,
                                      max_dist_to_hhs=an_cfg["cavity_max_dist_to_hhs_angstrom"])
    voxel_vol = spacing ** 3

    clash_cutoff = float(an_cfg.get("hhs_clash_cutoff_angstrom", 2.2))
    shell_min = float(an_cfg.get("hhs_contact_shell_min_angstrom", 2.8))
    shell_max = float(an_cfg.get("hhs_contact_shell_max_angstrom", 5.5))

    fpocket_bin = shutil.which("fpocket")
    use_fpocket = bool(fp_cfg.get("enabled", True)) and (not skip_fpocket) and (fpocket_bin is not None)
    if not skip_fpocket and fp_cfg.get("enabled", True) and fpocket_bin is None:
        print(
            "[info] `fpocket` executable not found on PATH; running built-in HHS cavity geometry only. "
            "Install via `conda install -c conda-forge fpocket` to enable fpocket Volume & Druggability."
        )

    work_root = out_dir / "work"
    rows: list[dict[str, Any]] = []
    fpocket_tasks: list[tuple[str, str, str, np.ndarray, float]] = []
    match_cutoff = float(fp_cfg.get("site_match_cutoff_angstrom", 4.5))

    items: list[tuple[str, str, Any]] = [
        ("control", "1HKA_apo_control", apo_ref),
        ("control", "3IP0_holo_control", holo_ref),
    ]
    for _, r in valid_df.iterrows():
        prot = filter_protein_heavy(
            load_structure_pdb(resolve_path(cfg, r["pdb_path"]), altloc="occupancy"),
            chain_id=chain_id,
            canonical_sort=True,
        )
        aligned, _, _ = align_by_residues(holo_ref, prot, align_res_ids=core_res, atom_names=("CA",))
        items.append((str(r["model_id"]), str(r["frame_id"]), aligned))

    for mid, fid, aligned_arr in items:
        geom = compute_builtin_hhs_geometry(
            prot_coords=aligned_arr.coord.astype(np.float64),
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
        rec = {
            "model_id": mid,
            "frame_id": fid,
            **geom,
            "fpocket_status": "skipped" if not use_fpocket else "pending",
            "fpocket_matched_id": np.nan,
            "fpocket_volume": np.nan,
            "fpocket_druggability": np.nan,
            "fpocket_score": np.nan,
            "fpocket_n_alpha_spheres": np.nan,
            "fpocket_hhs_overlap_pts": np.nan,
        }
        rows.append(rec)

        if use_fpocket:
            tmp_pdb = work_root / mid / f"{fid}.pdb"
            write_clean_pdb(aligned_arr, tmp_pdb)
            fpocket_tasks.append((mid, fid, str(tmp_pdb), hhs_coords, match_cutoff))

    if use_fpocket and fpocket_tasks:
        n_workers = max(1, int(fp_cfg.get("n_workers", 4)))
        print(f"[fpocket] Running fpocket on {len(fpocket_tasks)} structures with {n_workers} workers...")
        fp_results: dict[tuple[str, str], dict[str, Any]] = {}
        with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as pool:
            for mid, fid, fp_out in pool.map(_fpocket_worker, fpocket_tasks):
                fp_results[(mid, fid)] = fp_out
        for rec in rows:
            key = (rec["model_id"], rec["frame_id"])
            if key in fp_results:
                rec.update(fp_results[key])

    df = pd.DataFrame(rows)
    df.to_csv(out_csv, index=False)
    print(f"[ok] Saved pocket geometry table ({len(df)} rows) -> {out_csv}")
    return df


def main() -> None:
    parser = argparse.ArgumentParser(description="Compute cryptic pocket geometry and optional fpocket metrics.")
    parser.add_argument("--config", type=str, default=None, help="Path to project_config.yaml")
    parser.add_argument("--validation-csv", type=str, default=None, help="Path to validation_report.csv")
    parser.add_argument("--output-dir", type=str, default=None, help="Override fpocket output dir")
    parser.add_argument("--skip-fpocket", action="store_true", help="Skip external fpocket execution")
    args = parser.parse_args()

    cfg = load_config(args.config)
    run_pocket_detection(
        cfg=cfg,
        validation_csv=Path(args.validation_csv) if args.validation_csv else None,
        output_dir=Path(args.output_dir) if args.output_dir else None,
        skip_fpocket=args.skip_fpocket,
    )


if __name__ == "__main__":
    main()
