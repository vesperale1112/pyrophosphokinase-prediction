#!/usr/bin/env python3
"""Stage 1: Verify raw crystal structures (1HKA, 3IP0) and build unified reference data.

Generates:
  - data/raw/HPPK.fasta
  - data/raw/1HKA_clean.pdb (aligned to 3IP0 rigid core, heavy atoms, highest-occ altloc)
  - data/raw/3IP0_protein_clean.pdb (ligand-stripped Holo protein, heavy atoms, highest-occ altloc)
  - data/raw/HHS_crystal.pdb (crystal 6-carboxypterin heavy atoms from 3IP0 altloc B)
  - data/raw/pocket_motif.json (rigid core, pocket motif 4.5/5.0 A, loops, HHS centroid & docking box)
  - data/raw/reference_report.json (Apo vs Holo baseline RMSD & contact diagnostics)
  - data/selected_for_docking/controls/1HKA_apo_control.pdb
  - data/selected_for_docking/controls/3IP0_holo_control.pdb
"""

from __future__ import annotations

import argparse
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

from utils.utils_structure import (
    BACKBONE_ATOMS,
    align_by_residues,
    compute_rmsd_coords,
    compute_superposed_rmsd,
    compute_symmetry_aware_rmsd,
    extract_sequence_from_atoms,
    filter_protein_heavy,
    get_extended_pocket_residues,
    get_rigid_core_residues,
    load_config,
    load_structure_pdb,
    match_common_atoms,
    resolve_path,
    save_json,
    write_clean_pdb,
)


def download_if_missing(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    print(f"[download] Fetching {url} -> {dest}")
    urllib.request.urlretrieve(url, str(dest))


def extract_ligand_heavy(pdb_path: Path, resname: str) -> Any:
    """Extract ligand heavy atoms using altloc='all' so altloc-B ligands (e.g. BHHS) are preserved."""
    full = load_structure_pdb(pdb_path, altloc="all")
    elem = np.char.upper(full.element.astype(str))
    mask = (full.res_name == resname) & (elem != "H") & (elem != "D")
    lig = full[mask].copy()
    if len(lig) == 0:
        raise RuntimeError(f"Ligand '{resname}' not found in {pdb_path}")
    # Clear altloc-specific residue occupancy metadata if desired while keeping coordinates exact
    lig.occupancy[:] = 1.0
    return lig


def main() -> None:
    parser = argparse.ArgumentParser(description="Prepare HPPK Stage 1 baseline reference files.")
    parser.add_argument("--config", type=str, default=None, help="Path to project_config.yaml")
    parser.add_argument(
        "--download",
        action="store_true",
        help="Download missing 1HKA.pdb, 3IP0.pdb, HHS.cif and HHS_ideal.sdf from RCSB",
    )
    args = parser.parse_args()

    cfg = load_config(args.config)
    paths = cfg["paths"]
    proj = cfg["project"]
    sdef = cfg["structure_definitions"]

    apo_raw = resolve_path(cfg, paths["apo_raw_pdb"])
    holo_raw = resolve_path(cfg, paths["holo_raw_pdb"])
    hhs_sdf = resolve_path(cfg, paths["ligand_ideal_sdf"])

    if args.download:
        download_if_missing(f"https://files.rcsb.org/download/{proj['apo_pdb_id']}.pdb", apo_raw)
        download_if_missing(f"https://files.rcsb.org/download/{proj['holo_pdb_id']}.pdb", holo_raw)
        download_if_missing(
            f"https://files.rcsb.org/ligands/download/{proj['ligand_resname']}.cif",
            resolve_path(cfg, paths["ligand_cif"]),
        )
        download_if_missing(f"https://files.rcsb.org/ligands/download/{proj['ligand_resname']}_ideal.sdf", hhs_sdf)

    for p in (apo_raw, holo_raw):
        if not p.exists():
            raise FileNotFoundError(f"Missing raw PDB: {p}. Run with --download or place it manually.")

    altloc_policy = sdef.get("altloc_policy", "occupancy")
    chain_id = proj["chain_id"]

    apo_full = load_structure_pdb(apo_raw, altloc=altloc_policy)
    holo_full = load_structure_pdb(holo_raw, altloc=altloc_policy)

    apo_prot = filter_protein_heavy(apo_full, chain_id=chain_id, canonical_sort=True)
    holo_prot = filter_protein_heavy(holo_full, chain_id=chain_id, canonical_sort=True)
    hhs_lig = extract_ligand_heavy(holo_raw, proj["ligand_resname"])

    # 1. Verify sequence & numbering identity
    apo_seq, apo_res_ids = extract_sequence_from_atoms(apo_prot)
    holo_seq, holo_res_ids = extract_sequence_from_atoms(holo_prot)

    if apo_seq != holo_seq:
        raise ValueError(f"Sequence mismatch between 1HKA and 3IP0!\n1HKA: {apo_seq}\n3IP0: {holo_seq}")
    if apo_res_ids != holo_res_ids:
        raise ValueError("Residue numbering mismatch between 1HKA and 3IP0!")
    if len(apo_seq) != int(proj["expected_length"]):
        raise ValueError(f"Expected {proj['expected_length']} aa, got {len(apo_seq)}")
    if apo_res_ids != list(range(1, len(apo_seq) + 1)):
        raise ValueError(f"Expected contiguous numbering 1..{len(apo_seq)}, got {apo_res_ids[0]}..{apo_res_ids[-1]}")

    # 2. Align 1HKA onto 3IP0 rigid core
    core_res = get_rigid_core_residues(cfg)
    apo_aligned, _, core_ca_rmsd = align_by_residues(
        holo_prot, apo_prot, align_res_ids=core_res, atom_names=("CA",)
    )

    # 3. Compute exact HHS contacts in 3IP0 and per-residue displacements
    hhs_coords = hhs_lig.coord.astype(np.float64)
    hhs_centroid = hhs_coords.mean(axis=0)
    cutoff_strict = float(sdef["pocket_strict_cutoff_angstrom"])
    cutoff_main = float(sdef["pocket_contact_cutoff_angstrom"])

    holo_m, apo_m = match_common_atoms(holo_prot, apo_aligned)
    if len(holo_m) != len(holo_prot):
        raise RuntimeError(f"Heavy atom mismatch between 1HKA and 3IP0: {len(holo_m)} vs {len(holo_prot)}")

    contacts_45: list[dict[str, Any]] = []
    contacts_50: list[dict[str, Any]] = []

    for r in range(1, len(apo_seq) + 1):
        rmask = holo_m.res_id == r
        h_xyz = holo_m[rmask].coord.astype(np.float64)
        a_xyz = apo_m[rmask].coord.astype(np.float64)
        rn = str(holo_m[rmask].res_name[0])
        heavy_rmsd = compute_rmsd_coords(h_xyz, a_xyz)
        ca_h = holo_m[rmask & (holo_m.atom_name == "CA")].coord[0]
        ca_a = apo_m[rmask & (apo_m.atom_name == "CA")].coord[0]
        ca_disp = float(np.linalg.norm(ca_h - ca_a))
        min_hhs_holo = float(np.min(np.linalg.norm(h_xyz[:, None, :] - hhs_coords[None, :, :], axis=-1)))
        min_hhs_apo = float(np.min(np.linalg.norm(a_xyz[:, None, :] - hhs_coords[None, :, :], axis=-1)))
        entry = {
            "res_id": r,
            "res_name": rn,
            "min_dist_to_hhs_3ip0": round(min_hhs_holo, 3),
            "min_dist_to_hhs_1hka": round(min_hhs_apo, 3),
            "ca_displacement_1hka_3ip0": round(ca_disp, 3),
            "heavy_rmsd_1hka_3ip0": round(heavy_rmsd, 3),
        }
        if min_hhs_holo <= cutoff_strict:
            contacts_45.append(entry)
        if min_hhs_holo <= cutoff_main:
            contacts_50.append(entry)

    pocket_res_detected = [x["res_id"] for x in contacts_50]
    pocket_res_cfg = sorted(int(r) for r in sdef["pocket_motif_residues"])
    if pocket_res_detected != pocket_res_cfg:
        raise ValueError(f"Detected <= {cutoff_main} A residues {pocket_res_detected} differ from config {pocket_res_cfg}.")

    # 4. Compute Apo vs Holo reference benchmark metrics
    loop1 = sorted(int(r) for r in sdef["loop1_residues"])
    loop2 = sorted(int(r) for r in sdef["loop2_residues"])
    loop3 = sorted(int(r) for r in sdef["loop3_residues"])
    pocket_ext = get_extended_pocket_residues(cfg)

    def region_metrics(rlist: list[int]) -> dict[str, float]:
        m_heavy = np.isin(holo_m.res_id, rlist)
        m_bb = m_heavy & np.isin(holo_m.atom_name, BACKBONE_ATOMS)
        m_ca = m_heavy & (holo_m.atom_name == "CA")
        return {
            "core_aligned_heavy_rmsd": round(compute_symmetry_aware_rmsd(holo_m[m_heavy], apo_m[m_heavy]), 4),
            "core_aligned_bb_rmsd": round(compute_rmsd_coords(holo_m[m_bb].coord, apo_m[m_bb].coord), 4),
            "core_aligned_ca_rmsd": round(compute_rmsd_coords(holo_m[m_ca].coord, apo_m[m_ca].coord), 4),
            "self_aligned_heavy_rmsd": round(compute_superposed_rmsd(holo_m, apo_m, atom_mask=m_heavy), 4),
        }

    ca_mask = holo_m.atom_name == "CA"
    bb_mask = np.isin(holo_m.atom_name, BACKBONE_ATOMS)
    global_ca_rmsd = compute_superposed_rmsd(holo_m, apo_m, atom_mask=ca_mask)
    global_bb_rmsd = compute_superposed_rmsd(holo_m, apo_m, atom_mask=bb_mask)
    global_heavy_rmsd = compute_superposed_rmsd(holo_m, apo_m)

    pocket_motif_payload = {
        "protein": proj["protein_name"],
        "uniprot_id": proj["uniprot_id"],
        "sequence_length": len(apo_seq),
        "chain_id": chain_id,
        "apo_pdb_id": proj["apo_pdb_id"],
        "holo_pdb_id": proj["holo_pdb_id"],
        "altloc_policy": altloc_policy,
        "ligand": {
            "resname": proj["ligand_resname"],
            "name": proj["ligand_name"],
            "n_heavy_atoms": int(len(hhs_lig)),
            "smiles_neutral": proj["ligand_smiles_neutral"],
            "smiles_ph74": proj["ligand_smiles_ph74"],
            "centroid_3ip0_frame": [round(float(x), 3) for x in hhs_centroid],
            "bbox_min_3ip0_frame": [round(float(x), 3) for x in hhs_coords.min(axis=0)],
            "bbox_max_3ip0_frame": [round(float(x), 3) for x in hhs_coords.max(axis=0)],
            "recommended_docking_box_size": cfg["docking"]["box_size_angstrom"],
        },
        "rigid_core_residues": core_res,
        "rigid_core_count": len(core_res),
        "pocket_motif_residues_5_0A": pocket_res_detected,
        "pocket_motif_residues_4_5A": [x["res_id"] for x in contacts_45],
        "loop1_residues": loop1,
        "loop2_residues": loop2,
        "loop3_residues": loop3,
        "pocket_extended_residues": pocket_ext,
        "pocket_contact_details_5_0A": contacts_50,
        "pymol_selections": {
            "rigid_core": "resi " + "+".join(str(r) for r in core_res),
            "pocket_motif": "resi " + "+".join(str(r) for r in pocket_res_detected),
            "loop2": f"resi {loop2[0]}-{loop2[-1]}",
            "loop3": f"resi {loop3[0]}-{loop3[-1]}",
        },
    }

    report_payload = {
        "sequence_identical": True,
        "numbering_identical": True,
        "n_residues": len(apo_seq),
        "n_heavy_atoms_matched": int(len(holo_m)),
        "apo_vs_holo_benchmarks": {
            "global_ca_rmsd": round(global_ca_rmsd, 4),
            "global_bb_rmsd": round(global_bb_rmsd, 4),
            "global_heavy_rmsd": round(global_heavy_rmsd, 4),
            "rigid_core_ca_rmsd": round(core_ca_rmsd, 4),
            "pocket_motif_5_0A": region_metrics(pocket_res_detected),
            "pocket_motif_4_5A": region_metrics([x["res_id"] for x in contacts_45]),
            "loop2": region_metrics(loop2),
            "loop3": region_metrics(loop3),
            "pocket_extended": region_metrics(pocket_ext),
        },
        "crystallographic_notes": [
            "1HKA (1.50 A) and 3IP0 (0.89 A) share 100% identical mature sequence (residues 1-158, Thr1-Trp158; N-terminal Met1 of UniProt P26281 is cleaved).",
            "3IP0 contains 1423 protein hydrogen ATOM records plus 42 hydrogen HETATM records. The pterin site contains AHHR (occ 0.45) and BHHS (occ 0.55).",
            "Using altloc='occupancy' selects TRP89 altloc B (occ 0.51, 3.56 A from HHS, no clash) and ARG92 altloc A (occ 0.50, 2.65 A H-bond to HHS carboxyl), yielding clean Holo geometry.",
            "Loop 2 and Loop 3 are more solvent-exposed in 1HKA and enclose HHS in 3IP0. See pocket_motif.json for core-aligned displacements.",
        ],
    }

    # Write outputs only after checking residue numbering and the configured motif.
    # Write unified FASTA
    fasta_path = resolve_path(cfg, paths["fasta_file"])
    fasta_header = (
        f">HPPK_ECOLI|UniProt:{proj['uniprot_id']}|PDB:1HKA_A,3IP0_A|"
        f"len:{len(apo_seq)}|mature_res:1-{len(apo_seq)}"
    )
    fasta_path.write_text(f"{fasta_header}\n{apo_seq}\n", encoding="utf-8")
    print(f"[ok] Wrote unified FASTA ({len(apo_seq)} aa) -> {fasta_path}")

    # Save cleaned protein structures & crystal HHS
    apo_clean_path = resolve_path(cfg, paths["apo_clean_pdb"])
    holo_clean_path = resolve_path(cfg, paths["holo_clean_pdb"])
    hhs_crystal_path = resolve_path(cfg, paths["ligand_crystal_pdb"])

    write_clean_pdb(apo_aligned, apo_clean_path)
    write_clean_pdb(holo_prot, holo_clean_path)
    write_clean_pdb(hhs_lig, hhs_crystal_path)

    # Also populate controls/ in selected_for_docking/
    controls_dir = resolve_path(cfg, paths["controls_dir"])
    write_clean_pdb(apo_aligned, controls_dir / "1HKA_apo_control.pdb")
    write_clean_pdb(holo_prot, controls_dir / "3IP0_holo_control.pdb")
    print(f"[ok] Saved clean references and docking controls in {controls_dir}")

    pocket_json_path = resolve_path(cfg, paths["pocket_motif_json"])
    report_json_path = resolve_path(cfg, paths["reference_report_json"])
    save_json(pocket_motif_payload, pocket_json_path)
    save_json(report_payload, report_json_path)

    print(f"[ok] Wrote pocket motif definition -> {pocket_json_path}")
    print(f"[ok] Wrote reference benchmark report -> {report_json_path}")
    print(
        f"[summary] 1HKA vs 3IP0 | Global CA={global_ca_rmsd:.3f} A | Core CA={core_ca_rmsd:.3f} A | "
        f"Pocket(5A) Heavy={report_payload['apo_vs_holo_benchmarks']['pocket_motif_5_0A']['core_aligned_heavy_rmsd']:.3f} A | "
        f"Loop3 Heavy={report_payload['apo_vs_holo_benchmarks']['loop3']['core_aligned_heavy_rmsd']:.3f} A"
    )


if __name__ == "__main__":
    main()
