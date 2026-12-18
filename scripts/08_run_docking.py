#!/usr/bin/env python3
"""Stage 4: Unified AutoDock Vina docking and interaction recovery for HPPK + HHS.

Implements the repository Stage 4 docking contract defined in:
  - `docs/04_docking_interface_spec.md`
  - `configs/project_config.yaml`
  - `data/raw/pocket_motif.json`
  - `data/selected_for_docking/manifest.csv`

Protocol:
  1. Ligand preparation (unbiased de novo):
     - Reads pH 7.4 carboxylate SMILES (`project.ligand_smiles_ph74`) from config.
     - Generates a fresh 3D conformer with RDKit ETKDGv3 (seed from config) + MMFF94.
     - Prepares `.pdbqt` with Meeko (`MoleculePreparation` + `PDBQTWriterLegacy`).
     - Never uses `HHS_crystal.pdb` coordinates as docking input.
  2. Receptor preparation:
     - Reads every receptor row in `data/selected_for_docking/manifest.csv`.
     - Converts each aligned receptor PDB to `.pdbqt` using `mk_prepare_receptor.py`
       with polar hydrogens and Gasteiger charges (`--charge_model gasteiger`),
       verifying zero coordinate drift (max CA shift < 1e-3 A).
  3. Unified AutoDock Vina docking (controls gated first):
     - Docking box centered on `pocket_motif.json` `ligand.centroid_3ip0_frame`
       (`[-5.069, 6.965, 8.024]`), size `20 x 20 x 20 A^3` from config.
     - Fixed AutoDock Vina parameters: `--scoring vina`, `exhaustiveness = 32`,
       `num_modes = 9`, deterministic `--seed 42`.
     - Runs and verifies the two crystallographic controls (`3IP0_holo_control`
       redocking must pass symmetry-aware heavy-atom RMSD < 2.0 A; `1HKA_apo_control`
       negative control) before launching batch docking across the 70 predicted
       representative conformations.
  4. Quantitative & interaction evaluation:
     - Symmetry-aware in-place heavy-atom RMSD (`spyrmsd`, handling carboxylate
       `O6A`/`O6B` equivalence) against `data/raw/HHS_crystal.pdb` (with `HHS_ideal.sdf`
       bond graph) for all 9 docked modes (no superposition).
     - Native `3IP0` non-covalent interaction recovery on Top-1 pose:
         * Aromatic pi-pi stacking: `TYR53`, `PHE123` (centroid dist <= 4.5 A,
           plane dihedral <= 30 deg, lateral offset <= 2.0 A, vertical dist 2.5-4.2 A).
         * Key H-bonds / salt bridges (`THR42`, `PRO43` backbone O, `ASN55` bidentate,
           `ARG92` carboxylate salt bridge/H-bond, `ASP95`): D-A <= 3.5 A and
           D-H...A >= 115 deg matched to native `3IP0` functional-group pairings
           (preventing flipped non-native poses from falsely scoring as recovered).
         * Hydrophobic capping contacts: `LEU45`, `TRP89` (sidechain heavy-atom
           min distance <= 4.2 A to `HHS`).
  5. Deliverables:
     - `results/docking/docking_summary.csv` (exact 13-column schema; Git-tracked).
     - `results/docking/best_poses/` (2 controls + 1 best Top-1 pose per primary
       model = 9 `.sdf` + `.pdb` complexes + `inspect_best_poses.pml`; Git-ignored).
     - `results/docking/work/` (prepared PDBQTs, Vina outputs/logs, detailed per-pose
       interaction audit CSV; Git-ignored).

Environment:
  conda activate relax   # Requires vina, meeko, rdkit, spyrmsd, numpy, pyyaml
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import yaml
from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy, RDKitMolCreate
from rdkit import Chem
from rdkit.Chem import AllChem
from spyrmsd import graph as spy_graph
from spyrmsd import molecule as spy_mol
from spyrmsd import rmsd as spy_rmsd


SUMMARY_COLUMNS = [
    "docking_id",
    "model_id",
    "source_frame_id",
    "vina_top1_affinity",
    "vina_top1_ligand_rmsd",
    "vina_best_rmsd_pose_rank",
    "vina_best_ligand_rmsd",
    "vina_best_rmsd_affinity",
    "pose_success_lt2A",
    "recovered_pi_stack_tyr53_phe123",
    "recovered_hbonds_count",
    "recovered_key_residues",
    "notes",
]

KEY_RESIDUE_ORDER = [
    "THR42",
    "PRO43",
    "LEU45",
    "TYR53",
    "ASN55",
    "TRP89",
    "ARG92",
    "ASP95",
    "PHE123",
]

AROMATIC_RING_ATOMS = {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"}
BACKBONE_ATOMS = {"N", "CA", "C", "O"}


def get_repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


def load_config(config_path: str | None) -> dict[str, Any]:
    path = Path(config_path) if config_path else get_repo_root() / "configs" / "project_config.yaml"
    with path.open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def resolve_path(rel_or_abs: str) -> Path:
    p = Path(rel_or_abs)
    return p if p.is_absolute() else get_repo_root() / p


def find_executable(name: str) -> str:
    cand = Path(sys.executable).parent / name
    if cand.exists():
        return str(cand)
    found = shutil.which(name)
    if found:
        return found
    raise FileNotFoundError(f"Required executable '{name}' not found in {Path(sys.executable).parent} or PATH")


def build_crystal_reference_mol(ideal_sdf_path: Path, crystal_pdb_path: Path) -> tuple[Chem.Mol, list[str], spy_mol.Molecule]:
    """Construct bonded heavy-atom reference RDKit Mol & spyrmsd Molecule with crystal HHS coords."""
    ideal_mol = Chem.SDMolSupplier(str(ideal_sdf_path), removeHs=True)[0]
    if ideal_mol is None:
        raise RuntimeError(f"Failed to read {ideal_sdf_path}")
    cryst_mol = Chem.MolFromPDBFile(str(crystal_pdb_path), removeHs=True, sanitize=False)
    if cryst_mol is None:
        raise RuntimeError(f"Failed to read {crystal_pdb_path}")
    if ideal_mol.GetNumAtoms() != cryst_mol.GetNumAtoms():
        raise RuntimeError(
            f"Heavy atom count mismatch: ideal={ideal_mol.GetNumAtoms()} vs crystal={cryst_mol.GetNumAtoms()}"
        )

    cryst_names: list[str] = []
    cryst_conf = cryst_mol.GetConformer()
    rw = Chem.RWMol(ideal_mol)
    new_conf = Chem.Conformer(rw.GetNumAtoms())
    for i in range(rw.GetNumAtoms()):
        a_id = rw.GetAtomWithIdx(i)
        a_cr = cryst_mol.GetAtomWithIdx(i)
        if a_id.GetSymbol() != a_cr.GetSymbol():
            raise RuntimeError(f"Atom order mismatch at idx {i}: ideal={a_id.GetSymbol()} vs crystal={a_cr.GetSymbol()}")
        cryst_names.append(a_cr.GetPDBResidueInfo().GetName().strip())
        new_conf.SetAtomPosition(i, cryst_conf.GetAtomPosition(i))
    rw.RemoveAllConformers()
    rw.AddConformer(new_conf, assignId=True)
    ref_mol = rw.GetMol()

    ref_spy = spy_mol.Molecule.from_rdkit(ref_mol)
    ref_spy.strip()
    G = spy_graph.graph_from_adjacency_matrix(ref_spy.adjacency_matrix, ref_spy.atomicnums)
    isos = list(spy_graph.match_graphs(G, G))
    if len(isos) != 2:
        raise RuntimeError(f"Expected exactly 2 heavy-atom graph automorphisms for HHS (O6A<->O6B), got {len(isos)}")
    return ref_mol, cryst_names, ref_spy


def prepare_unbiased_ligand_pdbqt(smiles_ph74: str, seed: int, out_pdbqt: Path, out_sdf: Path) -> None:
    """Generate unbiased 3D HHS conformer from pH 7.4 SMILES via RDKit ETKDGv3 + MMFF94 + Meeko."""
    out_pdbqt.parent.mkdir(parents=True, exist_ok=True)
    mol = Chem.MolFromSmiles(smiles_ph74)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles_ph74}")
    mol_h = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = int(seed)
    embed_rc = AllChem.EmbedMolecule(mol_h, params)
    if embed_rc != 0:
        raise RuntimeError(f"RDKit ETKDGv3 embedding failed with code {embed_rc}")
    AllChem.MMFFOptimizeMolecule(mol_h)

    writer = Chem.SDWriter(str(out_sdf))
    mol_h.SetProp("_Name", "HHS_ph74_unbiased_input")
    mol_h.SetProp("SMILES_pH74", smiles_ph74)
    writer.write(mol_h)
    writer.close()

    prep = MoleculePreparation()
    setups = prep.prepare(mol_h)
    pdbqt_str, is_ok, err_msg = PDBQTWriterLegacy.write_string(setups[0])
    if not is_ok:
        raise RuntimeError(f"Meeko ligand preparation failed: {err_msg}")
    out_pdbqt.write_text(pdbqt_str, encoding="utf-8")


def parse_pdb_ca_coords(path: Path) -> dict[int, np.ndarray]:
    coords: dict[int, np.ndarray] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA":
            resseq = int(line[22:26])
            coords[resseq] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                dtype=np.float64,
            )
    return coords


def prepare_receptor_pdbqt(rec_pdb: Path, out_base: Path, meeko_rec_exe: str) -> tuple[Path, float]:
    """Convert receptor PDB to PDBQT with Meeko and verify zero coordinate translation."""
    out_base.parent.mkdir(parents=True, exist_ok=True)
    proc = subprocess.run(
        [
            meeko_rec_exe,
            "--read_pdb",
            str(rec_pdb),
            "-o",
            str(out_base),
            "-p",
            "--charge_model",
            "gasteiger",
        ],
        capture_output=True,
        text=True,
    )
    out_pdbqt = Path(f"{out_base}.pdbqt")
    if proc.returncode != 0 or not out_pdbqt.exists():
        raise RuntimeError(
            f"mk_prepare_receptor.py failed for {rec_pdb} (rc={proc.returncode}):\n{proc.stderr or proc.stdout}"
        )

    orig_ca = parse_pdb_ca_coords(rec_pdb)
    new_ca = parse_pdb_ca_coords(out_pdbqt)
    if set(orig_ca.keys()) != set(new_ca.keys()):
        raise RuntimeError(f"CA residue set changed after Meeko prep for {rec_pdb}")
    max_shift = max(float(np.linalg.norm(orig_ca[r] - new_ca[r])) for r in orig_ca)
    if max_shift > 1e-3:
        raise RuntimeError(f"Receptor coordinates shifted by {max_shift:.4f} A during Meeko prep for {rec_pdb}")
    return out_pdbqt, max_shift


def run_single_docking(task: dict[str, Any]) -> dict[str, Any]:
    """Worker function: prepare receptor PDBQT, run AutoDock Vina, and return timing + paths."""
    docking_id = task["docking_id"]
    rec_pdb = Path(task["rec_pdb"])
    rec_base = Path(task["rec_base"])
    lig_pdbqt = Path(task["lig_pdbqt"])
    out_pdbqt = Path(task["out_pdbqt"])
    log_path = Path(task["log_path"])
    meeko_rec_exe = task["meeko_rec_exe"]
    vina_exe = task["vina_exe"]
    center = task["center"]
    box_size = task["box_size"]
    exhaustiveness = task["exhaustiveness"]
    num_modes = task["num_modes"]
    seed = task["seed"]
    cpus_per_job = task["cpus_per_job"]
    reuse_existing = task["reuse_existing"]

    t0 = time.perf_counter()
    rec_pdbqt = Path(f"{rec_base}.pdbqt")
    if reuse_existing and rec_pdbqt.exists():
        max_shift = 0.0
    else:
        rec_pdbqt, max_shift = prepare_receptor_pdbqt(rec_pdb, rec_base, meeko_rec_exe)

    out_pdbqt.parent.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)

    if not (reuse_existing and out_pdbqt.exists() and log_path.exists()):
        cmd = [
            vina_exe,
            "--receptor",
            str(rec_pdbqt),
            "--ligand",
            str(lig_pdbqt),
            "--scoring",
            "vina",
            "--center_x",
            f"{center[0]:.3f}",
            "--center_y",
            f"{center[1]:.3f}",
            "--center_z",
            f"{center[2]:.3f}",
            "--size_x",
            f"{box_size[0]:.3f}",
            "--size_y",
            f"{box_size[1]:.3f}",
            "--size_z",
            f"{box_size[2]:.3f}",
            "--exhaustiveness",
            str(exhaustiveness),
            "--num_modes",
            str(num_modes),
            "--seed",
            str(seed),
            "--cpu",
            str(cpus_per_job),
            "--out",
            str(out_pdbqt),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        log_path.write_text(proc.stdout + ("\n--- STDERR ---\n" + proc.stderr if proc.stderr else ""), encoding="utf-8")
        if proc.returncode != 0 or not out_pdbqt.exists():
            raise RuntimeError(f"AutoDock Vina failed for {docking_id} (rc={proc.returncode}): {proc.stderr or proc.stdout}")

    dt = time.perf_counter() - t0
    return {
        "docking_id": docking_id,
        "rec_pdbqt": str(rec_pdbqt),
        "out_pdbqt": str(out_pdbqt),
        "log_path": str(log_path),
        "max_ca_shift": max_shift,
        "runtime_seconds": round(dt, 2),
    }


def parse_pdbqt_atoms(path: Path) -> list[dict[str, Any]]:
    atoms: list[dict[str, Any]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            atoms.append(
                {
                    "name": line[12:16].strip(),
                    "resname": line[17:20].strip(),
                    "chain": line[21].strip(),
                    "resseq": int(line[22:26]),
                    "xyz": np.array(
                        [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                        dtype=np.float64,
                    ),
                    "ad_type": line[77:79].strip(),
                }
            )
    return atoms


def angle_deg(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    """Angle A-B-C in degrees."""
    v1 = a - b
    v2 = c - b
    denom = float(np.linalg.norm(v1) * np.linalg.norm(v2))
    if denom < 1e-12:
        return 0.0
    cos_val = float(np.clip(np.dot(v1, v2) / denom, -1.0, 1.0))
    return float(np.degrees(np.arccos(cos_val)))


def ring_plane(pts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    centroid = pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts - centroid)
    normal = vt[-1]
    normal = normal / np.linalg.norm(normal)
    return centroid, normal


def evaluate_docked_poses(
    row: dict[str, str],
    rec_pdbqt_path: Path,
    out_pdbqt_path: Path,
    ref_spy: spy_mol.Molecule,
    cryst_names: list[str],
    box_center: np.ndarray,
    box_size: np.ndarray,
    success_cutoff: float,
) -> tuple[dict[str, Any], dict[str, Any], Chem.Mol, dict[int, str]]:
    """Compute Vina affinities, symmetry-aware spyrmsd RMSDs, and 3IP0 interaction recovery."""
    pdbqt_text = out_pdbqt_path.read_text(encoding="utf-8")
    energies: list[float] = []
    for line in pdbqt_text.splitlines():
        if line.startswith("REMARK VINA RESULT:"):
            energies.append(float(line.split()[3]))
    if not energies:
        raise RuntimeError(f"No VINA RESULT entries found in {out_pdbqt_path}")

    pmol = PDBQTMolecule(pdbqt_text)
    rdmols_h = RDKitMolCreate.from_pdbqt_mol(pmol)
    docked_mol_h = rdmols_h[0]
    docked_mol = Chem.RemoveHs(docked_mol_h)
    n_modes = docked_mol.GetNumConformers()
    if n_modes != len(energies):
        raise RuntimeError(f"Conformer count ({n_modes}) != energy count ({len(energies)}) for {out_pdbqt_path}")

    dock_spy = spy_mol.Molecule.from_rdkit(docked_mol)
    dock_spy.strip()

    # Exact symmetry-aware in-place heavy-atom RMSD across all docked modes
    rmsds: list[float] = []
    for cid in range(n_modes):
        conf = docked_mol.GetConformer(cid)
        dcoords = np.array([list(conf.GetAtomPosition(i)) for i in range(docked_mol.GetNumAtoms())], dtype=np.float64)
        val = float(
            spy_rmsd.symmrmsd(
                ref_spy.coordinates,
                dcoords,
                ref_spy.atomicnums,
                dock_spy.atomicnums,
                ref_spy.adjacency_matrix,
                dock_spy.adjacency_matrix,
                center=False,
                minimize=False,
            )
        )
        rmsds.append(val)

    top1_aff = energies[0]
    top1_rmsd = rmsds[0]
    best_idx = int(np.argmin(rmsds))
    best_rank = best_idx + 1
    best_rmsd = rmsds[best_idx]
    best_aff = energies[best_idx]
    pose_success = bool(top1_rmsd < success_cutoff)

    # Map docked heavy-atom indices -> canonical HHS crystal atom names via graph isomorphism
    # Pick the isomorphism that minimizes coordinate RMSD on Top-1 so O6A vs O6B is uniquely aligned
    G_ref = spy_graph.graph_from_adjacency_matrix(ref_spy.adjacency_matrix, ref_spy.atomicnums)
    G_dock = spy_graph.graph_from_adjacency_matrix(dock_spy.adjacency_matrix, dock_spy.atomicnums)
    isos = list(spy_graph.match_graphs(G_ref, G_dock))
    conf0_h = docked_mol_h.GetConformer(0)
    conf0 = docked_mol.GetConformer(0)
    top1_heavy_xyz = np.array([list(conf0.GetAtomPosition(i)) for i in range(docked_mol.GetNumAtoms())], dtype=np.float64)

    best_iso = isos[0]
    best_iso_sq = float("inf")
    for ref_idxs, dock_idxs in isos:
        sq = sum(
            float(np.sum((ref_spy.coordinates[r_i] - top1_heavy_xyz[d_i]) ** 2))
            for r_i, d_i in zip(ref_idxs, dock_idxs)
        )
        if sq < best_iso_sq:
            best_iso_sq = sq
            best_iso = (ref_idxs, dock_idxs)
    dock_to_cryst = {d_i: cryst_names[r_i] for r_i, d_i in zip(best_iso[0], best_iso[1])}
    cryst_to_dock = {name: d_i for d_i, name in dock_to_cryst.items()}

    # Extract Top-1 ligand heavy coords & polar hydrogens attached to each heavy atom
    # Note: In RDKit, RemoveHs preserves the exact index order of heavy atoms [0..14] in docked_mol_h!
    lig_xyz_by_name: dict[str, np.ndarray] = {}
    lig_h_by_name: dict[str, list[np.ndarray]] = {}
    for d_i, cname in dock_to_cryst.items():
        atom_h = docked_mol_h.GetAtomWithIdx(d_i)
        assert atom_h.GetAtomicNum() != 1, "Unexpected H at heavy-atom index"
        lig_xyz_by_name[cname] = np.array(list(conf0_h.GetAtomPosition(d_i)), dtype=np.float64)
        hs = [
            np.array(list(conf0_h.GetAtomPosition(nbr.GetIdx())), dtype=np.float64)
            for nbr in atom_h.GetNeighbors()
            if nbr.GetAtomicNum() == 1
        ]
        lig_h_by_name[cname] = hs

    # Parse prepared receptor PDBQT (with polar H)
    prot_atoms = parse_pdbqt_atoms(rec_pdbqt_path)
    prot_by_res: dict[int, list[dict[str, Any]]] = {}
    for a in prot_atoms:
        prot_by_res.setdefault(a["resseq"], []).append(a)

    def get_res_atom(resseq: int, atom_name: str) -> dict[str, Any] | None:
        for a in prot_by_res.get(resseq, []):
            if a["name"] == atom_name:
                return a
        return None

    def get_res_attached_hs(resseq: int, parent_xyz: np.ndarray) -> list[np.ndarray]:
        hs: list[np.ndarray] = []
        for a in prot_by_res.get(resseq, []):
            if a["ad_type"] == "HD" and float(np.linalg.norm(a["xyz"] - parent_xyz)) < 1.3:
                hs.append(a["xyz"])
        return hs

    def check_hbond_p2l(resseq: int, prot_atom_name: str, lig_acceptor_names: tuple[str, ...]) -> tuple[bool, float, float, str]:
        """Protein donor (D-H) -> Ligand acceptor (A): D-A <= 3.5 A and D-H...A >= 115 deg."""
        p = get_res_atom(resseq, prot_atom_name)
        if p is None:
            return False, 99.9, 0.0, ""
        hs = get_res_attached_hs(resseq, p["xyz"])
        best_hit: tuple[bool, float, float, str] = (False, 99.9, 0.0, "")
        for lname in lig_acceptor_names:
            l_xyz = lig_xyz_by_name[lname]
            da = float(np.linalg.norm(p["xyz"] - l_xyz))
            if da <= 3.5:
                for h_xyz in hs:
                    ang = angle_deg(p["xyz"], h_xyz, l_xyz)
                    if ang >= 115.0 and da < best_hit[1]:
                        best_hit = (True, da, ang, lname)
        return best_hit

    def check_hbond_l2p(lig_donor_name: str, resseq: int, prot_acceptor_names: tuple[str, ...]) -> tuple[bool, float, float, str]:
        """Ligand donor (D-H) -> Protein acceptor (A): D-A <= 3.5 A and D-H...A >= 115 deg."""
        d_xyz = lig_xyz_by_name[lig_donor_name]
        hs = lig_h_by_name.get(lig_donor_name, [])
        best_hit: tuple[bool, float, float, str] = (False, 99.9, 0.0, "")
        for pname in prot_acceptor_names:
            p = get_res_atom(resseq, pname)
            if p is None:
                continue
            da = float(np.linalg.norm(d_xyz - p["xyz"]))
            if da <= 3.5:
                for h_xyz in hs:
                    ang = angle_deg(d_xyz, h_xyz, p["xyz"])
                    if ang >= 115.0 and da < best_hit[1]:
                        best_hit = (True, da, ang, pname)
        return best_hit

    # --- 1. Native 3IP0 key H-bonds / salt bridges (THR42, PRO43, ASN55, ARG92, ASP95) ---
    hbonds_recovered = 0
    hbond_residues: set[str] = set()
    hbond_log: list[str] = []

    # THR 42: OG1 (or O) accepting from HHS N2-H (or THR42 OG1-H donating to N2 if accepted; primary is N2-H -> OG1)
    ok_t42, da_t42, ang_t42, pat_t42 = check_hbond_l2p("N2", 42, ("OG1", "O"))
    if ok_t42:
        hbonds_recovered += 1
        hbond_residues.add("THR42")
        hbond_log.append(f"HHS:N2->THR42:{pat_t42}({da_t42:.2f}A,{ang_t42:.0f}deg)")

    # PRO 43: backbone O accepting from HHS N2-H
    ok_p43, da_p43, ang_p43, pat_p43 = check_hbond_l2p("N2", 43, ("O",))
    if ok_p43:
        hbonds_recovered += 1
        hbond_residues.add("PRO43")
        hbond_log.append(f"HHS:N2->PRO43:{pat_p43}({da_p43:.2f}A,{ang_p43:.0f}deg)")

    # ASN 55 bidentate recognition motif: ND2 -> HHS O4 and HHS N3 -> OD1
    ok_n55_o4, da_n55_o4, ang_n55_o4, _ = check_hbond_p2l(55, "ND2", ("O4",))
    if ok_n55_o4:
        hbonds_recovered += 1
        hbond_residues.add("ASN55")
        hbond_log.append(f"ASN55:ND2->HHS:O4({da_n55_o4:.2f}A,{ang_n55_o4:.0f}deg)")
    ok_n55_n3, da_n55_n3, ang_n55_n3, _ = check_hbond_l2p("N3", 55, ("OD1",))
    if ok_n55_n3:
        hbonds_recovered += 1
        hbond_residues.add("ASN55")
        hbond_log.append(f"HHS:N3->ASN55:OD1({da_n55_n3:.2f}A,{ang_n55_n3:.0f}deg)")

    # ARG 92 Loop 3 gatekeeper: guanidinium NH1 / NH2 / NE -> HHS carboxylate O6A / O6B
    for arg_donor in ("NH1", "NH2", "NE"):
        ok_r92, da_r92, ang_r92, lat_r92 = check_hbond_p2l(92, arg_donor, ("O6A", "O6B"))
        if ok_r92:
            hbonds_recovered += 1
            hbond_residues.add("ARG92")
            hbond_log.append(f"ARG92:{arg_donor}->HHS:{lat_r92}({da_r92:.2f}A,{ang_r92:.0f}deg)")

    # ASP 95: native 3IP0 interaction is OD1/OD2 with HHS O6A/O6B (0 at pH 7.4 deprotonated without Mg2+)
    for lig_o in ("O6A", "O6B"):
        if lig_h_by_name.get(lig_o):
            ok_d95, da_d95, ang_d95, pat_d95 = check_hbond_l2p(lig_o, 95, ("OD1", "OD2"))
            if ok_d95:
                hbonds_recovered += 1
                hbond_residues.add("ASP95")
                hbond_log.append(f"HHS:{lig_o}->ASP95:{pat_d95}({da_d95:.2f}A,{ang_d95:.0f}deg)")

    # --- 2. Aromatic pi-pi stacking (TYR53, PHE123) ---
    lig_ring1_pts = np.array([lig_xyz_by_name[n] for n in ("N1", "C2", "N3", "C4", "C9", "C10")])
    lig_ring2_pts = np.array([lig_xyz_by_name[n] for n in ("N5", "C6A", "C7", "N8", "C9", "C10")])
    lig_rings = [("pyr", *ring_plane(lig_ring1_pts)), ("prz", *ring_plane(lig_ring2_pts))]

    pi_residues: set[str] = set()
    pi_details: dict[str, dict[str, Any]] = {}
    for resseq, rlabel in ((53, "TYR53"), (123, "PHE123")):
        rpts = np.array([a["xyz"] for a in prot_by_res[resseq] if a["name"] in AROMATIC_RING_ATOMS])
        rc, rn = ring_plane(rpts)
        best_geom: dict[str, Any] | None = None
        passed = False
        for rname, lc, ln in lig_rings:
            dist = float(np.linalg.norm(rc - lc))
            ang = float(np.degrees(np.arccos(np.clip(abs(float(np.dot(rn, ln))), 0.0, 1.0))))
            vert = abs(float(np.dot(rc - lc, ln)))
            lat = float(np.sqrt(max(0.0, dist * dist - vert * vert)))
            is_stack = (dist <= 4.5) and (ang <= 30.0) and (lat <= 2.0) and (2.5 <= vert <= 4.2)
            geom = {"ring": rname, "dist": round(dist, 3), "angle": round(ang, 1), "vert": round(vert, 3), "lat": round(lat, 3), "ok": is_stack}
            if best_geom is None or dist < best_geom["dist"]:
                best_geom = geom
            if is_stack:
                passed = True
                best_geom = geom
                break
        pi_details[rlabel] = best_geom or {}
        if passed:
            pi_residues.add(rlabel)

    # --- 3. Hydrophobic capping contacts (LEU45, TRP89) ---
    hydro_residues: set[str] = set()
    hydro_min_sc: dict[str, float] = {}
    for resseq, rlabel in ((45, "LEU45"), (89, "TRP89")):
        p_side = [a["xyz"] for a in prot_by_res[resseq] if a["ad_type"] != "HD" and a["name"] not in BACKBONE_ATOMS]
        min_d = min(float(np.linalg.norm(px - lx)) for px in p_side for lx in top1_heavy_xyz)
        hydro_min_sc[rlabel] = round(min_d, 3)
        if min_d <= 4.2:
            hydro_residues.add(rlabel)

    # Combine recovered key residues in canonical residue-number order
    all_recovered = hbond_residues | pi_residues | hydro_residues
    recovered_list = [r for r in KEY_RESIDUE_ORDER if r in all_recovered]

    # --- 4. Diagnostics & anomaly flags for `notes` ---
    prot_heavy_xyz = np.array([a["xyz"] for a in prot_atoms if a["ad_type"] != "HD"], dtype=np.float64)
    # Pairwise distances between ligand heavy atoms and protein heavy atoms
    diff = top1_heavy_xyz[:, None, :] - prot_heavy_xyz[None, :, :]
    min_prot_lig_dist = float(np.min(np.linalg.norm(diff, axis=2)))
    n_clashes_lt22 = int(np.sum(np.linalg.norm(diff, axis=2) < 2.2))

    # Check if ligand touches box boundary (within 1.0 A of any face of 20x20x20 box)
    half_box = box_size / 2.0
    box_min = box_center - half_box
    box_max = box_center + half_box
    min_margin = float(min(np.min(top1_heavy_xyz - box_min), np.min(box_max - top1_heavy_xyz)))

    notes_parts: list[str] = []
    if row["docking_id"] == "3IP0_holo_control":
        notes_parts.append("positive_control_redocking")
    elif row["docking_id"] == "1HKA_apo_control":
        notes_parts.append("negative_control_apo")
    if min_margin < 1.0:
        notes_parts.append(f"near_box_edge(margin={min_margin:.2f}A)")
    if n_clashes_lt22 > 0:
        notes_parts.append(f"steric_clash_lt2.2A(n={n_clashes_lt22},min={min_prot_lig_dist:.2f}A)")
    if not pose_success and best_rmsd < success_cutoff:
        notes_parts.append(f"top1_miss_mode{best_rank}_hit({best_rmsd:.2f}A)")

    summary_row = {
        "docking_id": row["docking_id"],
        "model_id": row["model_id"],
        "source_frame_id": row["source_frame_id"],
        "vina_top1_affinity": round(top1_aff, 3),
        "vina_top1_ligand_rmsd": round(top1_rmsd, 4),
        "vina_best_rmsd_pose_rank": best_rank,
        "vina_best_ligand_rmsd": round(best_rmsd, 4),
        "vina_best_rmsd_affinity": round(best_aff, 3),
        "pose_success_lt2A": pose_success,
        "recovered_pi_stack_tyr53_phe123": len(pi_residues),
        "recovered_hbonds_count": hbonds_recovered,
        "recovered_key_residues": ";".join(recovered_list),
        "notes": ";".join(notes_parts),
    }

    detail_row = {
        **summary_row,
        "n_modes": n_modes,
        "all_mode_affinities": ";".join(f"{e:.3f}" for e in energies),
        "all_mode_rmsds": ";".join(f"{r:.4f}" for r in rmsds),
        "tyr53_stack": pi_details["TYR53"].get("ok", False),
        "tyr53_dist": pi_details["TYR53"].get("dist", ""),
        "tyr53_angle": pi_details["TYR53"].get("angle", ""),
        "phe123_stack": pi_details["PHE123"].get("ok", False),
        "phe123_dist": pi_details["PHE123"].get("dist", ""),
        "phe123_angle": pi_details["PHE123"].get("angle", ""),
        "leu45_min_sc_dist": hydro_min_sc["LEU45"],
        "trp89_min_sc_dist": hydro_min_sc["TRP89"],
        "min_prot_lig_heavy_dist": round(min_prot_lig_dist, 3),
        "box_min_margin": round(min_margin, 3),
        "hbond_details": " | ".join(hbond_log),
    }
    return summary_row, detail_row, docked_mol_h, dock_to_cryst


def write_best_pose_files(
    label: str,
    rec_pdb: Path,
    docked_mol_h: Chem.Mol,
    dock_to_cryst: dict[int, str],
    summary_row: dict[str, Any],
    best_poses_dir: Path,
) -> tuple[Path, Path]:
    """Export Top-1 docked ligand SDF and receptor+HHS complex PDB with canonical HHS atom names."""
    best_poses_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{label}__{summary_row['docking_id']}"
    sdf_path = best_poses_dir / f"{stem}_ligand.sdf"
    pdb_path = best_poses_dir / f"{stem}_complex.pdb"

    # Extract Top-1 conformer only for SDF
    mol_top1 = Chem.Mol(docked_mol_h)
    conf0 = Chem.Conformer(docked_mol_h.GetConformer(0))
    mol_top1.RemoveAllConformers()
    mol_top1.AddConformer(conf0, assignId=True)
    mol_top1.SetProp("_Name", f"{summary_row['docking_id']}_HHS_top1")
    mol_top1.SetProp("docking_id", str(summary_row["docking_id"]))
    mol_top1.SetProp("model_id", str(summary_row["model_id"]))
    mol_top1.SetProp("source_frame_id", str(summary_row["source_frame_id"]))
    mol_top1.SetProp("vina_top1_affinity_kcal_mol", str(summary_row["vina_top1_affinity"]))
    mol_top1.SetProp("vina_top1_ligand_rmsd_A", str(summary_row["vina_top1_ligand_rmsd"]))
    writer = Chem.SDWriter(str(sdf_path))
    writer.write(mol_top1)
    writer.close()

    # Build combined receptor + docked HHS heavy-atom PDB (using canonical crystal HHS atom names)
    rec_lines = [
        ln for ln in rec_pdb.read_text(encoding="utf-8").splitlines()
        if ln.startswith(("ATOM  ", "TER"))
    ]
    out_lines = [
        f"REMARK   1 Stage 4 AutoDock Vina Top-1 complex: {summary_row['docking_id']}",
        f"REMARK   2 model_id={summary_row['model_id']} source_frame_id={summary_row['source_frame_id']}",
        f"REMARK   3 vina_top1_affinity={summary_row['vina_top1_affinity']} kcal/mol "
        f"vina_top1_ligand_rmsd={summary_row['vina_top1_ligand_rmsd']} A "
        f"pose_success_lt2A={summary_row['pose_success_lt2A']}",
    ]
    out_lines.extend(rec_lines)
    if not rec_lines or not rec_lines[-1].startswith("TER"):
        out_lines.append("TER")

    # Append 15 canonical heavy atoms of HHS in crystal order
    cryst_order = ["N1", "C2", "N2", "N3", "C4", "O4", "N5", "C6A", "O6A", "O6B", "C6", "C7", "N8", "C9", "C10"]
    cryst_to_dock = {cname: d_i for d_i, cname in dock_to_cryst.items()}
    serial = len([ln for ln in rec_lines if ln.startswith("ATOM  ")]) + 2
    for cname in cryst_order:
        d_i = cryst_to_dock[cname]
        pos = conf0.GetAtomPosition(d_i)
        elem = mol_top1.GetAtomWithIdx(d_i).GetSymbol()
        name_field = f" {cname:<3s}" if len(cname) < 4 else f"{cname:<4s}"
        out_lines.append(
            f"HETATM{serial:5d} {name_field} HHS B 182    "
            f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}  1.00  0.00          {elem:>2s}  "
        )
        serial += 1
    out_lines.append("END")
    pdb_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    return sdf_path, pdb_path


def write_pymol_inspection_script(best_poses_dir: Path, exported: list[tuple[str, Path, Path, dict[str, Any]]]) -> Path:
    """Generate a ready-to-run PyMOL .pml script for visual inspection of controls + best model poses."""
    pml_path = best_poses_dir / "inspect_best_poses.pml"
    lines = [
        "# PyMOL inspection script for Stage 4 AutoDock Vina best poses vs 3IP0 crystal ground truth",
        "reinitialize",
        "bg_color white",
        "load ../../../data/raw/3IP0_protein_clean.pdb, ref_3IP0_prot",
        "load ../../../data/raw/HHS_crystal.pdb, ref_HHS_crystal",
        "color gray80, ref_3IP0_prot",
        "color yellow, ref_HHS_crystal",
        "show sticks, ref_HHS_crystal",
        "util.cnc ref_HHS_crystal",
        "select pocket_motif_ref, ref_3IP0_prot and resi 8+42+43+44+45+46+53+55+89+92+95+97+121+123",
        "show sticks, pocket_motif_ref",
        "distance hbond_ref_3ip0, ref_HHS_crystal, ref_3IP0_prot and resi 42+43+55+92+95, mode=2",
        "",
    ]
    colors = ["cyan", "salmon", "marine", "tv_green", "orange", "magenta", "slate", "forest", "sand"]
    for idx, (label, _sdf_p, pdb_p, srow) in enumerate(exported):
        obj = f"pose_{label}"
        col = colors[idx % len(colors)]
        lines.extend(
            [
                f"# {label}: {srow['docking_id']} | aff={srow['vina_top1_affinity']} kcal/mol | rmsd={srow['vina_top1_ligand_rmsd']} A",
                f"load {pdb_p.name}, {obj}",
                f"color {col}, {obj} and resn HHS",
                f"show sticks, {obj} and resn HHS",
                f"util.cnc {obj} and resn HHS",
                f"show sticks, {obj} and resi 42+43+45+53+55+89+92+95+123",
                f"distance hbond_{label}, {obj} and resn HHS, {obj} and resi 42+43+55+92+95, mode=2",
                "",
            ]
        )
    lines.extend(
        [
            "hide lines",
            "hide cartoon",
            "show cartoon, ref_3IP0_prot",
            "set cartoon_transparency, 0.55",
            "disable pose_*",
            "disable hbond_*",
            "enable ref_3IP0_prot",
            "enable ref_HHS_crystal",
            "enable hbond_ref_3ip0",
            "enable pose_ctrl_3IP0_holo",
            "enable hbond_ctrl_3IP0_holo",
            "enable pose_bioemu2_static",
            "enable hbond_bioemu2_static",
            "zoom ref_HHS_crystal, 8",
            "center ref_HHS_crystal",
        ]
    )
    pml_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return pml_path


def main() -> None:
    parser = argparse.ArgumentParser(description="Stage 4 AutoDock Vina docking for all HPPK receptors in manifest.csv.")
    parser.add_argument("--config", type=str, default=None, help="Path to configs/project_config.yaml")
    parser.add_argument("--controls-only", action="store_true", help="Dock and verify only the two crystal controls")
    parser.add_argument("--models", nargs="+", default=None, help="Optional subset of model_ids (controls always run first)")
    parser.add_argument("--exhaustiveness", type=int, default=32, help="AutoDock Vina exhaustiveness (default: 32)")
    parser.add_argument("--num-modes", type=int, default=9, help="AutoDock Vina num_modes (default: 9)")
    parser.add_argument("--workers", type=int, default=5, help="Parallel receptor jobs (default: 5)")
    parser.add_argument("--cpus-per-job", type=int, default=4, help="Vina --cpu per job (default: 4)")
    parser.add_argument("--reuse-existing", action="store_true", help="Reuse existing PDBQT/Vina outputs in work dir")
    args = parser.parse_args()

    cfg = load_config(args.config)
    paths = cfg["paths"]
    smiles_ph74 = cfg["project"]["ligand_smiles_ph74"]
    seed = int(cfg["analysis"]["random_seed"])
    box_size = np.array(cfg["docking"]["box_size_angstrom"], dtype=np.float64)
    success_cutoff = float(cfg["docking"]["success_ligand_rmsd_angstrom"])

    pocket_motif = json.loads(resolve_path(paths["pocket_motif_json"]).read_text(encoding="utf-8"))
    box_center = np.array(pocket_motif["ligand"]["centroid_3ip0_frame"], dtype=np.float64)

    sel_root = resolve_path(paths["selected_dir"])
    manifest_path = resolve_path(paths["docking_manifest_csv"])
    docking_dir = resolve_path(paths["docking_results_dir"])
    work_dir = docking_dir / "work"
    best_poses_dir = docking_dir / "best_poses"
    summary_csv = docking_dir / "docking_summary.csv"
    detail_csv = docking_dir / "docking_interaction_details.csv"
    top1_ligands_sdf = docking_dir / "rigid_top1_ligands.sdf"
    best_rmsd_ligands_sdf = docking_dir / "rigid_best_rmsd_ligands.sdf"

    meeko_rec_exe = find_executable("mk_prepare_receptor.py")
    vina_exe = find_executable("vina")

    # 1. Build reference HHS crystal molecule & prepare unbiased pH 7.4 ligand PDBQT
    ref_mol, cryst_names, ref_spy = build_crystal_reference_mol(
        resolve_path(paths["ligand_ideal_sdf"]),
        resolve_path(paths["ligand_crystal_pdb"]),
    )
    lig_pdbqt = work_dir / "ligand" / "HHS_ph74.pdbqt"
    lig_sdf = work_dir / "ligand" / "HHS_ph74_unbiased.sdf"
    prepare_unbiased_ligand_pdbqt(smiles_ph74, seed=seed, out_pdbqt=lig_pdbqt, out_sdf=lig_sdf)
    print(f"[prep] Unbiased pH 7.4 HHS ligand ready -> {lig_pdbqt}")
    print(
        f"[cfg]  Box center={box_center.tolist()}, size={box_size.tolist()}, "
        f"exhaustiveness={args.exhaustiveness}, num_modes={args.num_modes}, seed={seed}, "
        f"workers={args.workers} x cpu={args.cpus_per_job}"
    )

    with manifest_path.open("r", encoding="utf-8") as fh:
        manifest_rows = list(csv.DictReader(fh))

    control_rows = [r for r in manifest_rows if r["model_id"] == "control"]
    pred_rows = [r for r in manifest_rows if r["model_id"] != "control"]
    if args.models:
        allowed = set(args.models)
        pred_rows = [r for r in pred_rows if r["model_id"] in allowed]

    def make_task(r: dict[str, str], cpus: int) -> dict[str, Any]:
        did = r["docking_id"]
        return {
            "docking_id": did,
            "rec_pdb": str(sel_root / r["relative_pdb_path"]),
            "rec_base": str(work_dir / "receptors_pdbqt" / did),
            "lig_pdbqt": str(lig_pdbqt),
            "out_pdbqt": str(work_dir / "poses_pdbqt" / f"{did}_out.pdbqt"),
            "log_path": str(work_dir / "logs" / f"{did}.log"),
            "meeko_rec_exe": meeko_rec_exe,
            "vina_exe": vina_exe,
            "center": box_center.tolist(),
            "box_size": box_size.tolist(),
            "exhaustiveness": args.exhaustiveness,
            "num_modes": args.num_modes,
            "seed": seed,
            "cpus_per_job": cpus,
            "reuse_existing": args.reuse_existing,
        }

    # 2. Mandatory Gate: Run and verify the two crystal controls FIRST
    t_all = time.perf_counter()
    print("\n=== Phase 1: Crystallographic Controls Verification ===")
    dock_results: dict[str, dict[str, Any]] = {}
    eval_results: dict[str, tuple[dict[str, Any], dict[str, Any], Chem.Mol, dict[int, str]]] = {}

    for r in control_rows:
        res = run_single_docking(make_task(r, cpus=min(8, os.cpu_count() or 4)))
        dock_results[r["docking_id"]] = res
        srow, drow, dmol_h, dmap = evaluate_docked_poses(
            r,
            Path(res["rec_pdbqt"]),
            Path(res["out_pdbqt"]),
            ref_spy,
            cryst_names,
            box_center,
            box_size,
            success_cutoff,
        )
        eval_results[r["docking_id"]] = (srow, drow, dmol_h, dmap)
        print(
            f"  [CTRL] {srow['docking_id']:24s} ({res['runtime_seconds']:4.1f}s) | "
            f"Top1={srow['vina_top1_affinity']:6.3f} kcal/mol | RMSD={srow['vina_top1_ligand_rmsd']:6.4f} A "
            f"(best={srow['vina_best_ligand_rmsd']:.4f} A @#{srow['vina_best_rmsd_pose_rank']}) | "
            f"ok={srow['pose_success_lt2A']} | pi={srow['recovered_pi_stack_tyr53_phe123']} | "
            f"hb={srow['recovered_hbonds_count']} | res={srow['recovered_key_residues']}"
        )

    holo_srow = eval_results["3IP0_holo_control"][0]
    if not holo_srow["pose_success_lt2A"]:
        raise RuntimeError(
            f"Positive control 3IP0_holo_control FAILED redocking gate: "
            f"RMSD={holo_srow['vina_top1_ligand_rmsd']} A >= {success_cutoff} A"
        )
    print(f"[PASS] Positive control redocking verified: RMSD = {holo_srow['vina_top1_ligand_rmsd']:.4f} A < {success_cutoff} A")

    if args.controls_only:
        return

    # 3. Phase 2: Parallel batch docking across predicted representative conformations
    print(f"\n=== Phase 2: Batch Docking ({len(pred_rows)} predicted receptors) ===")
    tasks = [make_task(r, cpus=args.cpus_per_job) for r in pred_rows]
    row_by_id = {r["docking_id"]: r for r in manifest_rows}

    done_count = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        future_to_id = {pool.submit(run_single_docking, t): t["docking_id"] for t in tasks}
        for fut in concurrent.futures.as_completed(future_to_id):
            did = future_to_id[fut]
            res = fut.result()
            dock_results[did] = res
            r = row_by_id[did]
            srow, drow, dmol_h, dmap = evaluate_docked_poses(
                r,
                Path(res["rec_pdbqt"]),
                Path(res["out_pdbqt"]),
                ref_spy,
                cryst_names,
                box_center,
                box_size,
                success_cutoff,
            )
            eval_results[did] = (srow, drow, dmol_h, dmap)
            done_count += 1
            print(
                f"  [{done_count:2d}/{len(pred_rows)}] {did:40s} ({res['runtime_seconds']:4.1f}s) | "
                f"Top1={srow['vina_top1_affinity']:6.3f} | RMSD={srow['vina_top1_ligand_rmsd']:6.3f} A "
                f"(best={srow['vina_best_ligand_rmsd']:.3f}@#{srow['vina_best_rmsd_pose_rank']}) | "
                f"hit={str(srow['pose_success_lt2A']):5s} | pi={srow['recovered_pi_stack_tyr53_phe123']} "
                f"hb={srow['recovered_hbonds_count']} | {srow['recovered_key_residues']}"
            )

    # 4. Write docking_summary.csv in exact manifest.csv order
    ordered_rows = [r for r in manifest_rows if r["docking_id"] in eval_results]
    summary_rows = [eval_results[r["docking_id"]][0] for r in ordered_rows]
    detail_rows = [eval_results[r["docking_id"]][1] for r in ordered_rows]

    if not args.models:
        docking_dir.mkdir(parents=True, exist_ok=True)
        with summary_csv.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=SUMMARY_COLUMNS)
            writer.writeheader()
            writer.writerows(summary_rows)
        print(f"\n[ok] Wrote {len(summary_rows)} rows -> {summary_csv}")

    detail_csv.parent.mkdir(parents=True, exist_ok=True)
    with detail_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(detail_rows[0].keys()))
        writer.writeheader()
        writer.writerows(detail_rows)
    print(f"[ok] Wrote detailed interaction audit ({len(detail_rows)} rows) -> {detail_csv}")

    # Export compact multi-record SDFs of ALL 72 Top-1 and Best-RMSD docked ligands
    if not args.models:
        w_top1 = Chem.SDWriter(str(top1_ligands_sdf))
        w_best = Chem.SDWriter(str(best_rmsd_ligands_sdf))
        for r in ordered_rows:
            did = r["docking_id"]
            srow, _drow, dmol_h, _dmap = eval_results[did]
            # Top-1 conformer
            m1 = Chem.Mol(dmol_h)
            c0 = Chem.Conformer(dmol_h.GetConformer(0))
            m1.RemoveAllConformers()
            m1.AddConformer(c0, assignId=True)
            m1.SetProp("_Name", f"{did}__top1")
            m1.SetProp("docking_id", did)
            m1.SetProp("model_id", str(srow["model_id"]))
            m1.SetProp("source_frame_id", str(srow["source_frame_id"]))
            m1.SetProp("pose_rank", "1")
            m1.SetProp("vina_affinity_kcal_mol", str(srow["vina_top1_affinity"]))
            m1.SetProp("ligand_rmsd_A", str(srow["vina_top1_ligand_rmsd"]))
            m1.SetProp("pose_success_lt2A", str(srow["pose_success_lt2A"]))
            w_top1.write(m1)

            # Best-RMSD conformer
            best_cid = int(srow["vina_best_rmsd_pose_rank"]) - 1
            mb = Chem.Mol(dmol_h)
            cb = Chem.Conformer(dmol_h.GetConformer(best_cid))
            mb.RemoveAllConformers()
            mb.AddConformer(cb, assignId=True)
            mb.SetProp("_Name", f"{did}__mode{best_cid + 1}")
            mb.SetProp("docking_id", did)
            mb.SetProp("model_id", str(srow["model_id"]))
            mb.SetProp("source_frame_id", str(srow["source_frame_id"]))
            mb.SetProp("pose_rank", str(best_cid + 1))
            mb.SetProp("vina_affinity_kcal_mol", str(srow["vina_best_rmsd_affinity"]))
            mb.SetProp("ligand_rmsd_A", str(srow["vina_best_ligand_rmsd"]))
            w_best.write(mb)
        w_top1.close()
        w_best.close()
        print(f"[ok] Wrote 72-pose ligand SDFs -> {top1_ligands_sdf.name}, {best_rmsd_ligands_sdf.name}")

    # 5. Export best poses (2 controls + 1 best Top-1 pose per primary model = 9 complexes)
    if not args.models:
        if best_poses_dir.exists():
            shutil.rmtree(best_poses_dir)
        best_poses_dir.mkdir(parents=True, exist_ok=True)

        exported: list[tuple[str, Path, Path, dict[str, Any]]] = []
        # Controls first
        for cid, label in (("3IP0_holo_control", "ctrl_3IP0_holo"), ("1HKA_apo_control", "ctrl_1HKA_apo")):
            srow, _drow, dmol_h, dmap = eval_results[cid]
            rec_pdb = sel_root / row_by_id[cid]["relative_pdb_path"]
            sdf_p, pdb_p = write_best_pose_files(label, rec_pdb, dmol_h, dmap, srow, best_poses_dir)
            exported.append((label, sdf_p, pdb_p, srow))

        # One best pose per primary model in config order:
        # Prefer pose_success_lt2A == True with most favorable Top-1 affinity (tie-break: lowest Top-1 RMSD);
        # if no receptor succeeds < 2.0 A, pick the lowest Top-1 RMSD receptor.
        model_order = [m["id"] for m in cfg["models"]]
        for mid in model_order:
            m_srows = [s for s in summary_rows if s["model_id"] == mid]
            if not m_srows:
                continue
            hits = [s for s in m_srows if s["pose_success_lt2A"]]
            if hits:
                chosen = min(hits, key=lambda s: (s["vina_top1_affinity"], s["vina_top1_ligand_rmsd"]))
            else:
                chosen = min(m_srows, key=lambda s: (s["vina_top1_ligand_rmsd"], s["vina_top1_affinity"]))
            did = chosen["docking_id"]
            srow, _drow, dmol_h, dmap = eval_results[did]
            rec_pdb = sel_root / row_by_id[did]["relative_pdb_path"]
            sdf_p, pdb_p = write_best_pose_files(mid, rec_pdb, dmol_h, dmap, srow, best_poses_dir)
            exported.append((mid, sdf_p, pdb_p, srow))

        pml_path = write_pymol_inspection_script(best_poses_dir, exported)
        print(f"[ok] Exported {len(exported)} best complexes (.sdf + .pdb) + {pml_path.name} -> {best_poses_dir}")

    # 6. Print concise per-model summary
    print("\n=== Stage 4 Docking Summary by Model ===")
    print(f"{'model_id':16s} {'N':>3s} {'Hit<2A':>7s} {'Any<2A':>7s} {'BestAff':>8s} {'BestRMSD':>9s} {'MedAff':>8s} {'MedRMSD':>8s} {'MaxPi':>5s} {'MaxHB':>5s}")
    groups = ["control"] + [m["id"] for m in cfg["models"]]
    for g in groups:
        grows = [s for s in summary_rows if s["model_id"] == g]
        if not grows:
            continue
        if g == "control":
            for s in grows:
                print(
                    f"{s['docking_id']:16s} {1:3d} {int(s['pose_success_lt2A']):4d}/1  "
                    f"{int(s['vina_best_ligand_rmsd'] < success_cutoff):4d}/1  "
                    f"{s['vina_top1_affinity']:8.3f} {s['vina_top1_ligand_rmsd']:9.4f} "
                    f"{s['vina_top1_affinity']:8.3f} {s['vina_top1_ligand_rmsd']:8.4f} "
                    f"{s['recovered_pi_stack_tyr53_phe123']:5d} {s['recovered_hbonds_count']:5d}"
                )
        else:
            n = len(grows)
            n_hit = sum(1 for s in grows if s["pose_success_lt2A"])
            n_any = sum(1 for s in grows if s["vina_best_ligand_rmsd"] < success_cutoff)
            affs = [s["vina_top1_affinity"] for s in grows]
            rmsds = [s["vina_top1_ligand_rmsd"] for s in grows]
            max_pi = max(s["recovered_pi_stack_tyr53_phe123"] for s in grows)
            max_hb = max(s["recovered_hbonds_count"] for s in grows)
            print(
                f"{g:16s} {n:3d} {n_hit:4d}/{n:<2d} {n_any:4d}/{n:<2d} "
                f"{min(affs):8.3f} {min(rmsds):9.4f} "
                f"{float(np.median(affs)):8.3f} {float(np.median(rmsds)):8.4f} "
                f"{max_pi:5d} {max_hb:5d}"
            )
    print(f"\n[done] Total wall time: {time.perf_counter() - t_all:.1f}s")


if __name__ == "__main__":
    main()
