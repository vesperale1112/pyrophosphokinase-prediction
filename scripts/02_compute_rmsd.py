#!/usr/bin/env python3
"""Stage 3 Step 2: Dual-reference Global & Pocket Motif RMSD analysis.

Computes per valid conformation (relative to 1HKA Apo and 3IP0 Holo):
  - Global CA RMSD and Global Backbone RMSD
  - Rigid Core CA RMSD (scaffold integrity check)
  - Core-aligned Pocket Motif (5.0 A, 14 res) Heavy-atom & Backbone RMSD (PRIMARY metric, symmetry-aware)
  - Local Self-aligned Pocket Motif Heavy-atom RMSD (secondary metric matching course PPT slide 14)
  - Core-aligned Extended Pocket (31 res = Pocket U Loop 2 U Loop 3) Heavy-atom RMSD
  - Core-aligned Loop 2 (43-52) and Loop 3 (81-93) Heavy-atom & CA RMSDs
  - Delta Pocket RMSD = pocket_heavy_rmsd_1hka - pocket_heavy_rmsd_3ip0 (>0 means Holo-biased)
  - Radius of Gyration (Rg), TRP89 CA and LEU45 CA distances to crystal HHS centroid

Outputs:
  - results/tables/rmsd_metrics.csv
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from utils.utils_structure import (
    BACKBONE_ATOMS,
    align_by_residues,
    compute_radius_of_gyration,
    compute_rmsd_coords,
    compute_superposed_rmsd,
    compute_symmetry_aware_rmsd,
    filter_protein_heavy,
    get_extended_pocket_residues,
    get_pocket_motif_residues,
    get_rigid_core_residues,
    load_config,
    load_structure_pdb,
    match_common_atoms,
    resolve_path,
)


def compute_frame_rmsd_record(
    prot_atoms: Any,
    apo_ref: Any,
    holo_ref: Any,
    hhs_centroid: np.ndarray,
    core_res: list[int],
    pocket_res: list[int],
    pocket_ext_res: list[int],
    loop2_res: list[int],
    loop3_res: list[int],
    gate_residues: dict[str, int],
    model_id: str,
    frame_id: str,
    pdb_path: str,
) -> dict[str, Any]:
    # Align onto rigid core of 3IP0 (1HKA_clean is already in the exact 3IP0 rigid-core frame,
    # and we also compute an explicit core alignment to 1HKA for exact symmetry)
    aligned_to_holo, _, core_ca_3ip0 = align_by_residues(
        holo_ref, prot_atoms, align_res_ids=core_res, atom_names=("CA",)
    )
    aligned_to_apo, _, core_ca_1hka = align_by_residues(
        apo_ref, prot_atoms, align_res_ids=core_res, atom_names=("CA",)
    )

    h_m, mob_h = match_common_atoms(holo_ref, aligned_to_holo)
    a_m, mob_a = match_common_atoms(apo_ref, aligned_to_apo)

    ca_mask_h = h_m.atom_name == "CA"
    bb_mask_h = np.isin(h_m.atom_name, BACKBONE_ATOMS)
    ca_mask_a = a_m.atom_name == "CA"
    bb_mask_a = np.isin(a_m.atom_name, BACKBONE_ATOMS)

    global_ca_3ip0 = compute_superposed_rmsd(h_m, mob_h, atom_mask=ca_mask_h)
    global_bb_3ip0 = compute_superposed_rmsd(h_m, mob_h, atom_mask=bb_mask_h)
    global_ca_1hka = compute_superposed_rmsd(a_m, mob_a, atom_mask=ca_mask_a)
    global_bb_1hka = compute_superposed_rmsd(a_m, mob_a, atom_mask=bb_mask_a)

    def region_heavy_bb_ca(ref_arr: Any, mob_arr: Any, rlist: list[int]) -> tuple[float, float, float, float]:
        m_heavy = np.isin(ref_arr.res_id, rlist)
        m_bb = m_heavy & np.isin(ref_arr.atom_name, BACKBONE_ATOMS)
        m_ca = m_heavy & (ref_arr.atom_name == "CA")
        r_heavy = compute_symmetry_aware_rmsd(ref_arr[m_heavy], mob_arr[m_heavy])
        r_bb = compute_rmsd_coords(ref_arr[m_bb].coord, mob_arr[m_bb].coord)
        r_ca = compute_rmsd_coords(ref_arr[m_ca].coord, mob_arr[m_ca].coord)
        r_self = compute_superposed_rmsd(ref_arr, mob_arr, atom_mask=m_heavy)
        return r_heavy, r_bb, r_ca, r_self

    p_heavy_3ip0, p_bb_3ip0, p_ca_3ip0, p_self_3ip0 = region_heavy_bb_ca(h_m, mob_h, pocket_res)
    p_heavy_1hka, p_bb_1hka, p_ca_1hka, p_self_1hka = region_heavy_bb_ca(a_m, mob_a, pocket_res)

    pe_heavy_3ip0, pe_bb_3ip0, _, _ = region_heavy_bb_ca(h_m, mob_h, pocket_ext_res)
    pe_heavy_1hka, pe_bb_1hka, _, _ = region_heavy_bb_ca(a_m, mob_a, pocket_ext_res)

    l2_heavy_3ip0, _, l2_ca_3ip0, _ = region_heavy_bb_ca(h_m, mob_h, loop2_res)
    l2_heavy_1hka, _, l2_ca_1hka, _ = region_heavy_bb_ca(a_m, mob_a, loop2_res)

    l3_heavy_3ip0, _, l3_ca_3ip0, _ = region_heavy_bb_ca(h_m, mob_h, loop3_res)
    l3_heavy_1hka, _, l3_ca_1hka, _ = region_heavy_bb_ca(a_m, mob_a, loop3_res)

    # Collective variables in 3IP0 frame: TRP89 CA and LEU45 CA distances to HHS centroid
    trp89_sel = mob_h[(mob_h.res_id == gate_residues["trp"]) & (mob_h.atom_name == "CA")]
    leu45_sel = mob_h[(mob_h.res_id == gate_residues["leu"]) & (mob_h.atom_name == "CA")]
    trp89_dist = float(np.linalg.norm(trp89_sel.coord[0] - hhs_centroid)) if len(trp89_sel) else float("nan")
    leu45_dist = float(np.linalg.norm(leu45_sel.coord[0] - hhs_centroid)) if len(leu45_sel) else float("nan")

    rg = compute_radius_of_gyration(mob_h[ca_mask_h].coord)

    return {
        "model_id": model_id,
        "frame_id": frame_id,
        "pdb_path": pdb_path,
        "global_ca_rmsd_1hka": round(global_ca_1hka, 4),
        "global_ca_rmsd_3ip0": round(global_ca_3ip0, 4),
        "global_bb_rmsd_1hka": round(global_bb_1hka, 4),
        "global_bb_rmsd_3ip0": round(global_bb_3ip0, 4),
        "core_ca_rmsd_1hka": round(core_ca_1hka, 4),
        "core_ca_rmsd_3ip0": round(core_ca_3ip0, 4),
        "pocket_heavy_rmsd_1hka": round(p_heavy_1hka, 4),
        "pocket_heavy_rmsd_3ip0": round(p_heavy_3ip0, 4),
        "pocket_bb_rmsd_1hka": round(p_bb_1hka, 4),
        "pocket_bb_rmsd_3ip0": round(p_bb_3ip0, 4),
        "pocket_ca_rmsd_1hka": round(p_ca_1hka, 4),
        "pocket_ca_rmsd_3ip0": round(p_ca_3ip0, 4),
        "pocket_self_heavy_rmsd_1hka": round(p_self_1hka, 4),
        "pocket_self_heavy_rmsd_3ip0": round(p_self_3ip0, 4),
        "pocket_ext_heavy_rmsd_1hka": round(pe_heavy_1hka, 4),
        "pocket_ext_heavy_rmsd_3ip0": round(pe_heavy_3ip0, 4),
        "pocket_ext_bb_rmsd_1hka": round(pe_bb_1hka, 4),
        "pocket_ext_bb_rmsd_3ip0": round(pe_bb_3ip0, 4),
        "loop2_heavy_rmsd_1hka": round(l2_heavy_1hka, 4),
        "loop2_heavy_rmsd_3ip0": round(l2_heavy_3ip0, 4),
        "loop2_ca_rmsd_1hka": round(l2_ca_1hka, 4),
        "loop2_ca_rmsd_3ip0": round(l2_ca_3ip0, 4),
        "loop3_heavy_rmsd_1hka": round(l3_heavy_1hka, 4),
        "loop3_heavy_rmsd_3ip0": round(l3_heavy_3ip0, 4),
        "loop3_ca_rmsd_1hka": round(l3_ca_1hka, 4),
        "loop3_ca_rmsd_3ip0": round(l3_ca_3ip0, 4),
        "delta_pocket_rmsd": round(p_heavy_1hka - p_heavy_3ip0, 4),
        "trp89_ca_to_hhs_dist": round(trp89_dist, 4),
        "leu45_ca_to_hhs_dist": round(leu45_dist, 4),
        "rg_angstrom": round(rg, 4),
    }


def run_rmsd_analysis(
    cfg: dict[str, Any],
    validation_csv: Path | None = None,
    output_csv: Path | None = None,
) -> pd.DataFrame:
    paths = cfg["paths"]
    sdef = cfg["structure_definitions"]
    chain_id = cfg["project"]["chain_id"]

    val_path = validation_csv if validation_csv else resolve_path(cfg, paths["tables_dir"]) / "validation_report.csv"
    out_path = output_csv if output_csv else resolve_path(cfg, paths["tables_dir"]) / "rmsd_metrics.csv"

    val_df = pd.read_csv(val_path)
    valid_df = val_df[val_df["is_valid"] == True].copy()  # noqa: E712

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
    hhs_centroid = hhs_lig.coord.astype(np.float64).mean(axis=0)

    core_res = get_rigid_core_residues(cfg)
    pocket_res = get_pocket_motif_residues(cfg)
    pocket_ext_res = get_extended_pocket_residues(cfg)
    loop2_res = sorted(int(r) for r in sdef["loop2_residues"])
    loop3_res = sorted(int(r) for r in sdef["loop3_residues"])

    rows: list[dict[str, Any]] = []

    # Include reference baselines (controls) for plotting / sanity verification
    for ctrl_name, ctrl_arr, ctrl_path in [
        ("1HKA_apo_control", apo_ref, paths["apo_clean_pdb"]),
        ("3IP0_holo_control", holo_ref, paths["holo_clean_pdb"]),
    ]:
        rows.append(
            compute_frame_rmsd_record(
                prot_atoms=ctrl_arr,
                apo_ref=apo_ref,
                holo_ref=holo_ref,
                hhs_centroid=hhs_centroid,
                core_res=core_res,
                pocket_res=pocket_res,
                pocket_ext_res=pocket_ext_res,
                loop2_res=loop2_res,
                loop3_res=loop3_res,
                gate_residues=sdef["gate_residues"],
                model_id="control",
                frame_id=ctrl_name,
                pdb_path=ctrl_path,
            )
        )

    for _, row in valid_df.iterrows():
        pdb_path = resolve_path(cfg, row["pdb_path"])
        prot = filter_protein_heavy(
            load_structure_pdb(pdb_path, altloc="occupancy"),
            chain_id=chain_id,
            canonical_sort=True,
        )
        rows.append(
            compute_frame_rmsd_record(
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
                model_id=str(row["model_id"]),
                frame_id=str(row["frame_id"]),
                pdb_path=row["pdb_path"],
            )
        )

    df = pd.DataFrame(rows)
    df["core_rmsd_warning"] = df["core_ca_rmsd_3ip0"] > cfg["validation"]["min_core_fold_ca_rmsd_warning"]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)
    print(f"[ok] Saved dual-reference RMSD table ({len(df)} rows incl. 2 controls) -> {out_path}")
    return df


def main() -> None:
    parser = argparse.ArgumentParser(description="Compute dual-reference Global and Pocket Motif RMSDs.")
    parser.add_argument("--config", type=str, default=None, help="Path to project_config.yaml")
    parser.add_argument("--validation-csv", type=str, default=None, help="Path to validation_report.csv")
    parser.add_argument("--output", type=str, default=None, help="Path to rmsd_metrics.csv")
    args = parser.parse_args()

    cfg = load_config(args.config)
    run_rmsd_analysis(
        cfg=cfg,
        validation_csv=Path(args.validation_csv) if args.validation_csv else None,
        output_csv=Path(args.output) if args.output else None,
    )


if __name__ == "__main__":
    main()
