#!/usr/bin/env python3
"""Flexible-Sidechain AutoDock Vina Ablation (ASN 55 + ARG 92) — Zero Ground-Truth Leakage.

Tests the induced-fit bottleneck hypothesis identified in rigid Stage 4 docking:
many Apo-predicted conformations (`alphafold3`, `bioemu2_static`, `bioemu2`,
`atmos`, `alphaflow`) already reproduce the Holo `3IP0` pocket backbone
(`Pocket Heavy RMSD ~ 0.66-1.4 A`), yet inherit the Apo `ASN 55` terminal amide
180-deg flip (like `1HKA`) and inward-shifted `ARG 92` sidechain, causing rigid
Vina to penalize the native `< 1.0 A` pose into Modes #2-#7.

Using Meeko's `-f A:55,A:92` (setting ONLY `ASN 55` and `ARG 92` sidechains
flexible during blind AutoDock Vina `--flex` docking, with zero Holo reference
information supplied), this ablation re-docks an objective, pre-docking-selected
panel across all 7 primary models plus both crystal controls:
  - Default panel (37 receptors):
      * 2 crystallographic controls (`1HKA_apo_control`, `3IP0_holo_control`)
      * For each of the 7 primary models:
          - `cluster_medoid_c1` (`sel01`, dominant conformational cluster)
          - all 4 `best_pocket_rmsd` representatives (`sel04`-`sel07`)
  - All box, ligand (`HHS_ph74.pdbqt`), exhaustiveness (32), num_modes (9), and
    seed (42) parameters are identical to Stage 4 rigid docking (`08_run_docking.py`).

Deliverables:
  - `results/ablations/docking_flex_ablation.csv` (per-receptor paired Rigid vs Flex
    table including autonomous `ASN 55` flip & `ARG 92` induced-fit RMSD to `3IP0`
    and full induced-fit interaction recovery).
  - `results/ablations/docking_flex_ablation_summary.csv` (per-model summary).
  - Local Git-ignored working files & best induced-fit complexes + PyMOL script in
    `results/docking/work/flex_ablation/`.
  - Does NOT modify `results/docking/docking_summary.csv`.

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
from meeko import PDBQTMolecule, RDKitMolCreate
from rdkit import Chem
from spyrmsd import graph as spy_graph
from spyrmsd import molecule as spy_mol
from spyrmsd import rmsd as spy_rmsd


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
ASN55_SC_ATOMS = ["CB", "CG", "OD1", "ND2"]
ARG92_SC_ATOMS = ["CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"]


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
    raise FileNotFoundError(f"Required executable '{name}' not found")


def build_crystal_reference_mol(ideal_sdf_path: Path, crystal_pdb_path: Path) -> tuple[list[str], spy_mol.Molecule, dict[str, np.ndarray]]:
    ideal_mol = Chem.SDMolSupplier(str(ideal_sdf_path), removeHs=True)[0]
    cryst_mol = Chem.MolFromPDBFile(str(crystal_pdb_path), removeHs=True, sanitize=False)
    assert ideal_mol is not None and cryst_mol is not None
    assert ideal_mol.GetNumAtoms() == cryst_mol.GetNumAtoms()

    cryst_names: list[str] = []
    cryst_xyz: dict[str, np.ndarray] = {}
    cryst_conf = cryst_mol.GetConformer()
    rw = Chem.RWMol(ideal_mol)
    new_conf = Chem.Conformer(rw.GetNumAtoms())
    for i in range(rw.GetNumAtoms()):
        name = cryst_mol.GetAtomWithIdx(i).GetPDBResidueInfo().GetName().strip()
        pos = cryst_conf.GetAtomPosition(i)
        cryst_names.append(name)
        cryst_xyz[name] = np.array([pos.x, pos.y, pos.z], dtype=np.float64)
        new_conf.SetAtomPosition(i, pos)
    rw.RemoveAllConformers()
    rw.AddConformer(new_conf, assignId=True)

    ref_spy = spy_mol.Molecule.from_rdkit(rw.GetMol())
    ref_spy.strip()
    return cryst_names, ref_spy, cryst_xyz


def parse_heavy_pdb_by_res(pdb_path: Path) -> dict[int, dict[str, np.ndarray]]:
    out: dict[int, dict[str, np.ndarray]] = {}
    for ln in pdb_path.read_text(encoding="utf-8").splitlines():
        if ln.startswith("ATOM  "):
            resseq = int(ln[22:26])
            name = ln[12:16].strip()
            elem = (ln[76:78].strip() or name[0]).upper()
            if elem == "H":
                continue
            xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64)
            out.setdefault(resseq, {})[name] = xyz
    return out


def parse_pdbqt_atom_lines(lines: list[str]) -> list[dict[str, Any]]:
    atoms: list[dict[str, Any]] = []
    for ln in lines:
        if ln.startswith(("ATOM  ", "HETATM")):
            atoms.append(
                {
                    "name": ln[12:16].strip(),
                    "resname": ln[17:20].strip(),
                    "chain": ln[21].strip(),
                    "resseq": int(ln[22:26]),
                    "xyz": np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])], dtype=np.float64),
                    "ad_type": ln[77:79].strip(),
                }
            )
    return atoms


def angle_deg(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    v1 = a - b
    v2 = c - b
    denom = float(np.linalg.norm(v1) * np.linalg.norm(v2))
    if denom < 1e-12:
        return 0.0
    return float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / denom, -1.0, 1.0))))


def ring_plane(pts: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    c = pts.mean(axis=0)
    _, _, vt = np.linalg.svd(pts - c)
    n = vt[-1]
    return c, n / np.linalg.norm(n)


def classify_asn55_orientation(res55_xyz: dict[str, np.ndarray], hhs_cryst: dict[str, np.ndarray]) -> str:
    """Classify ASN 55 amide orientation relative to crystal HHS N3/O4 (NATIVE=3IP0 vs FLIPPED=180 deg)."""
    d_native = float(np.linalg.norm(res55_xyz["OD1"] - hhs_cryst["N3"]) + np.linalg.norm(res55_xyz["ND2"] - hhs_cryst["O4"]))
    d_flipped = float(np.linalg.norm(res55_xyz["OD1"] - hhs_cryst["O4"]) + np.linalg.norm(res55_xyz["ND2"] - hhs_cryst["N3"]))
    return "NATIVE" if d_native < d_flipped else "FLIPPED"


def compute_asn55_rmsd(res55_xyz: dict[str, np.ndarray], ref55_xyz: dict[str, np.ndarray]) -> float:
    """Non-symmetry-swapped ASN 55 sidechain RMSD to 3IP0 (explicitly distinguishes OD1 vs ND2 flip)."""
    sq = [float(np.sum((res55_xyz[a] - ref55_xyz[a]) ** 2)) for a in ASN55_SC_ATOMS]
    return float(np.sqrt(np.mean(sq)))


def compute_arg92_rmsd(res92_xyz: dict[str, np.ndarray], ref92_xyz: dict[str, np.ndarray]) -> float:
    """Symmetry-aware ARG 92 sidechain RMSD to 3IP0 (allowing NH1 <-> NH2 equivalence)."""
    base = ["CB", "CG", "CD", "NE", "CZ"]
    sq_base = sum(float(np.sum((res92_xyz[a] - ref92_xyz[a]) ** 2)) for a in base)
    sq_id = float(np.sum((res92_xyz["NH1"] - ref92_xyz["NH1"]) ** 2) + np.sum((res92_xyz["NH2"] - ref92_xyz["NH2"]) ** 2))
    sq_sw = float(np.sum((res92_xyz["NH1"] - ref92_xyz["NH2"]) ** 2) + np.sum((res92_xyz["NH2"] - ref92_xyz["NH1"]) ** 2))
    return float(np.sqrt((sq_base + min(sq_id, sq_sw)) / len(ARG92_SC_ATOMS)))


def run_single_flex_docking(task: dict[str, Any]) -> dict[str, Any]:
    """Worker: prepare rigid+flex PDBQTs with Meeko `-f` and run AutoDock Vina `--flex`."""
    did = task["docking_id"]
    rec_pdb = Path(task["rec_pdb"])
    rec_base = Path(task["rec_base"])
    lig_pdbqt = Path(task["lig_pdbqt"])
    out_pdbqt = Path(task["out_pdbqt"])
    log_path = Path(task["log_path"])
    meeko_rec_exe = task["meeko_rec_exe"]
    vina_exe = task["vina_exe"]
    flex_spec = task["flex_spec"]
    center = task["center"]
    box_size = task["box_size"]
    exhaustiveness = task["exhaustiveness"]
    num_modes = task["num_modes"]
    seed = task["seed"]
    cpus_per_job = task["cpus_per_job"]
    reuse_existing = task["reuse_existing"]

    t0 = time.perf_counter()
    rigid_pdbqt = Path(f"{rec_base}_rigid.pdbqt")
    flex_pdbqt = Path(f"{rec_base}_flex.pdbqt")
    rec_base.parent.mkdir(parents=True, exist_ok=True)
    out_pdbqt.parent.mkdir(parents=True, exist_ok=True)
    log_path.parent.mkdir(parents=True, exist_ok=True)

    if not (reuse_existing and rigid_pdbqt.exists() and flex_pdbqt.exists()):
        proc = subprocess.run(
            [
                meeko_rec_exe,
                "--read_pdb",
                str(rec_pdb),
                "-o",
                str(rec_base),
                "-p",
                "--charge_model",
                "gasteiger",
                "-f",
                flex_spec,
            ],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0 or not rigid_pdbqt.exists() or not flex_pdbqt.exists():
            raise RuntimeError(
                f"mk_prepare_receptor.py -f {flex_spec} failed for {did} (rc={proc.returncode}):\n"
                f"{proc.stderr or proc.stdout}"
            )

    if not (reuse_existing and out_pdbqt.exists() and log_path.exists()):
        cmd = [
            vina_exe,
            "--receptor",
            str(rigid_pdbqt),
            "--flex",
            str(flex_pdbqt),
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
            raise RuntimeError(f"Vina --flex failed for {did} (rc={proc.returncode}): {proc.stderr or proc.stdout}")

    return {
        "docking_id": did,
        "rigid_pdbqt": str(rigid_pdbqt),
        "flex_pdbqt": str(flex_pdbqt),
        "out_pdbqt": str(out_pdbqt),
        "log_path": str(log_path),
        "runtime_seconds": round(time.perf_counter() - t0, 2),
    }


def split_flex_output_models(out_pdbqt: Path) -> tuple[list[float], str, list[list[dict[str, Any]]]]:
    """Split Vina --flex multi-model PDBQT into (energies, ligand_only_pdbqt_text, flex_atoms_per_model)."""
    text = out_pdbqt.read_text(encoding="utf-8")
    raw_models: list[list[str]] = []
    cur: list[str] = []
    in_m = False
    for ln in text.splitlines():
        if ln.startswith("MODEL "):
            in_m = True
            cur = [ln]
        elif ln.startswith("ENDMDL") and in_m:
            cur.append(ln)
            raw_models.append(cur)
            in_m = False
        elif in_m:
            cur.append(ln)

    energies: list[float] = []
    lig_chunks: list[str] = []
    flex_atoms_per_model: list[list[dict[str, Any]]] = []
    for mlines in raw_models:
        lig_lines: list[str] = []
        flex_lines: list[str] = []
        in_res = False
        for ln in mlines:
            if ln.startswith("REMARK VINA RESULT:"):
                energies.append(float(ln.split()[3]))
            if ln.startswith("BEGIN_RES"):
                in_res = True
            if in_res:
                flex_lines.append(ln)
            else:
                lig_lines.append(ln)
            if ln.startswith("END_RES"):
                in_res = False
        lig_chunks.append("\n".join(lig_lines))
        flex_atoms_per_model.append(parse_pdbqt_atom_lines(flex_lines))

    return energies, "\n".join(lig_chunks), flex_atoms_per_model


def evaluate_flex_result(
    m_row: dict[str, str],
    rigid_row: dict[str, str],
    rec_pdb: Path,
    rigid_pdbqt: Path,
    out_pdbqt: Path,
    ref_spy: spy_mol.Molecule,
    cryst_names: list[str],
    hhs_cryst: dict[str, np.ndarray],
    holo_prot_by_res: dict[int, dict[str, np.ndarray]],
    flex_spec: str,
    success_cutoff: float,
    runtime_s: float,
) -> tuple[dict[str, Any], Chem.Mol, dict[int, str], dict[int, dict[str, np.ndarray]]]:
    """Evaluate Vina --flex poses, induced-fit sidechain motion, and full complex interactions."""
    energies, lig_pdbqt_txt, flex_atoms_per_model = split_flex_output_models(out_pdbqt)
    pmol = PDBQTMolecule(lig_pdbqt_txt)
    docked_mol_h = RDKitMolCreate.from_pdbqt_mol(pmol)[0]
    docked_mol = Chem.RemoveHs(docked_mol_h)
    n_modes = docked_mol.GetNumConformers()
    assert n_modes == len(energies)

    dock_spy = spy_mol.Molecule.from_rdkit(docked_mol)
    dock_spy.strip()

    rmsds: list[float] = []
    for cid in range(n_modes):
        c = docked_mol.GetConformer(cid)
        dcoords = np.array([list(c.GetAtomPosition(i)) for i in range(docked_mol.GetNumAtoms())], dtype=np.float64)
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
    best_i = int(np.argmin(rmsds))
    best_rank = best_i + 1
    best_rmsd = rmsds[best_i]
    best_aff = energies[best_i]
    flex_hit = bool(top1_rmsd < success_cutoff)

    # Map Top-1 docked ligand heavy atoms -> canonical HHS crystal names
    G_ref = spy_graph.graph_from_adjacency_matrix(ref_spy.adjacency_matrix, ref_spy.atomicnums)
    G_dock = spy_graph.graph_from_adjacency_matrix(dock_spy.adjacency_matrix, dock_spy.atomicnums)
    isos = list(spy_graph.match_graphs(G_ref, G_dock))
    conf0_h = docked_mol_h.GetConformer(0)
    conf0 = docked_mol.GetConformer(0)
    top1_heavy_xyz = np.array([list(conf0.GetAtomPosition(i)) for i in range(docked_mol.GetNumAtoms())], dtype=np.float64)

    best_iso = min(
        isos,
        key=lambda iso: sum(
            float(np.sum((ref_spy.coordinates[r_i] - top1_heavy_xyz[d_i]) ** 2))
            for r_i, d_i in zip(iso[0], iso[1])
        ),
    )
    dock_to_cryst = {d_i: cryst_names[r_i] for r_i, d_i in zip(best_iso[0], best_iso[1])}
    lig_xyz_by_name: dict[str, np.ndarray] = {}
    lig_h_by_name: dict[str, list[np.ndarray]] = {}
    for d_i, cname in dock_to_cryst.items():
        atom_h = docked_mol_h.GetAtomWithIdx(d_i)
        lig_xyz_by_name[cname] = np.array(list(conf0_h.GetAtomPosition(d_i)), dtype=np.float64)
        lig_h_by_name[cname] = [
            np.array(list(conf0_h.GetAtomPosition(nbr.GetIdx())), dtype=np.float64)
            for nbr in atom_h.GetNeighbors()
            if nbr.GetAtomicNum() == 1
        ]

    # Merge rigid receptor PDBQT + Top-1 moved flex sidechain atoms into one full induced-fit receptor
    rigid_atoms = parse_pdbqt_atom_lines(rigid_pdbqt.read_text(encoding="utf-8").splitlines())
    flex_top1_atoms = flex_atoms_per_model[0]
    full_prot_atoms = rigid_atoms + flex_top1_atoms
    prot_by_res: dict[int, list[dict[str, Any]]] = {}
    for a in full_prot_atoms:
        prot_by_res.setdefault(a["resseq"], []).append(a)

    # Extract pre-flex & post-flex heavy-atom coordinates for ASN 55 and ARG 92
    pre_by_res = parse_heavy_pdb_by_res(rec_pdb)
    post_moved_heavy: dict[int, dict[str, np.ndarray]] = {}
    for a in flex_top1_atoms:
        if a["ad_type"] != "HD":
            post_moved_heavy.setdefault(a["resseq"], {})[a["name"]] = a["xyz"]

    post_res55 = {**pre_by_res[55], **post_moved_heavy.get(55, {})}
    post_res92 = {**pre_by_res[92], **post_moved_heavy.get(92, {})}

    asn55_pre = classify_asn55_orientation(pre_by_res[55], hhs_cryst)
    asn55_post = classify_asn55_orientation(post_res55, hhs_cryst)
    asn55_flipped_to_native = bool(asn55_pre == "FLIPPED" and asn55_post == "NATIVE")
    asn55_rmsd_pre = compute_asn55_rmsd(pre_by_res[55], holo_prot_by_res[55])
    asn55_rmsd_post = compute_asn55_rmsd(post_res55, holo_prot_by_res[55])
    arg92_rmsd_pre = compute_arg92_rmsd(pre_by_res[92], holo_prot_by_res[92])
    arg92_rmsd_post = compute_arg92_rmsd(post_res92, holo_prot_by_res[92])

    # Evaluate native 3IP0 interactions on the Top-1 induced-fit complex (exact same criteria as 08_run_docking.py)
    def get_res_atom(resseq: int, atom_name: str) -> dict[str, Any] | None:
        for a in prot_by_res.get(resseq, []):
            if a["name"] == atom_name:
                return a
        return None

    def get_res_attached_hs(resseq: int, parent_xyz: np.ndarray) -> list[np.ndarray]:
        return [
            a["xyz"]
            for a in prot_by_res.get(resseq, [])
            if a["ad_type"] == "HD" and float(np.linalg.norm(a["xyz"] - parent_xyz)) < 1.3
        ]

    def check_hbond_p2l(resseq: int, prot_atom_name: str, lig_acceptors: tuple[str, ...]) -> bool:
        p = get_res_atom(resseq, prot_atom_name)
        if p is None:
            return False
        hs = get_res_attached_hs(resseq, p["xyz"])
        for lname in lig_acceptors:
            l_xyz = lig_xyz_by_name[lname]
            if float(np.linalg.norm(p["xyz"] - l_xyz)) <= 3.5:
                for h_xyz in hs:
                    if angle_deg(p["xyz"], h_xyz, l_xyz) >= 115.0:
                        return True
        return False

    def check_hbond_l2p(lig_donor: str, resseq: int, prot_acceptors: tuple[str, ...]) -> bool:
        d_xyz = lig_xyz_by_name[lig_donor]
        hs = lig_h_by_name.get(lig_donor, [])
        for pname in prot_acceptors:
            p = get_res_atom(resseq, pname)
            if p is None:
                continue
            if float(np.linalg.norm(d_xyz - p["xyz"])) <= 3.5:
                for h_xyz in hs:
                    if angle_deg(d_xyz, h_xyz, p["xyz"]) >= 115.0:
                        return True
        return False

    hbonds = 0
    hb_res: set[str] = set()
    if check_hbond_l2p("N2", 42, ("OG1", "O")):
        hbonds += 1
        hb_res.add("THR42")
    if check_hbond_l2p("N2", 43, ("O",)):
        hbonds += 1
        hb_res.add("PRO43")
    if check_hbond_p2l(55, "ND2", ("O4",)):
        hbonds += 1
        hb_res.add("ASN55")
    if check_hbond_l2p("N3", 55, ("OD1",)):
        hbonds += 1
        hb_res.add("ASN55")
    for arg_donor in ("NH1", "NH2", "NE"):
        if check_hbond_p2l(92, arg_donor, ("O6A", "O6B")):
            hbonds += 1
            hb_res.add("ARG92")

    lig_ring1 = ring_plane(np.array([lig_xyz_by_name[n] for n in ("N1", "C2", "N3", "C4", "C9", "C10")]))
    lig_ring2 = ring_plane(np.array([lig_xyz_by_name[n] for n in ("N5", "C6A", "C7", "N8", "C9", "C10")]))
    pi_res: set[str] = set()
    for resseq, rlabel in ((53, "TYR53"), (123, "PHE123")):
        rpts = np.array([a["xyz"] for a in prot_by_res[resseq] if a["name"] in AROMATIC_RING_ATOMS])
        rc, rn = ring_plane(rpts)
        for lc, ln in (lig_ring1, lig_ring2):
            dist = float(np.linalg.norm(rc - lc))
            ang = float(np.degrees(np.arccos(np.clip(abs(float(np.dot(rn, ln))), 0.0, 1.0))))
            vert = abs(float(np.dot(rc - lc, ln)))
            lat = float(np.sqrt(max(0.0, dist * dist - vert * vert)))
            if (dist <= 4.5) and (ang <= 30.0) and (lat <= 2.0) and (2.5 <= vert <= 4.2):
                pi_res.add(rlabel)
                break

    hydro_res: set[str] = set()
    for resseq, rlabel in ((45, "LEU45"), (89, "TRP89")):
        p_side = [a["xyz"] for a in prot_by_res[resseq] if a["ad_type"] != "HD" and a["name"] not in BACKBONE_ATOMS]
        if min(float(np.linalg.norm(px - lx)) for px in p_side for lx in top1_heavy_xyz) <= 4.2:
            hydro_res.add(rlabel)

    recovered_list = [r for r in KEY_RESIDUE_ORDER if r in (hb_res | pi_res | hydro_res)]

    rigid_top1_rmsd = float(rigid_row["vina_top1_ligand_rmsd"])
    rigid_hit = rigid_row["pose_success_lt2A"] == "True"

    row = {
        "docking_id": m_row["docking_id"],
        "model_id": m_row["model_id"],
        "source_frame_id": m_row["source_frame_id"],
        "selection_reason": m_row["selection_reason"],
        "pocket_heavy_rmsd_3ip0": round(float(m_row["pocket_heavy_rmsd_3ip0"]), 4),
        "flex_residues": flex_spec,
        "rigid_top1_affinity": round(float(rigid_row["vina_top1_affinity"]), 3),
        "rigid_top1_ligand_rmsd": round(rigid_top1_rmsd, 4),
        "rigid_best_rmsd_pose_rank": int(rigid_row["vina_best_rmsd_pose_rank"]),
        "rigid_best_ligand_rmsd": round(float(rigid_row["vina_best_ligand_rmsd"]), 4),
        "rigid_pose_success_lt2A": rigid_hit,
        "rigid_pi_stack": int(rigid_row["recovered_pi_stack_tyr53_phe123"]),
        "rigid_hbonds_count": int(rigid_row["recovered_hbonds_count"]),
        "flex_top1_affinity": round(top1_aff, 3),
        "flex_top1_ligand_rmsd": round(top1_rmsd, 4),
        "flex_best_rmsd_pose_rank": best_rank,
        "flex_best_ligand_rmsd": round(best_rmsd, 4),
        "flex_best_rmsd_affinity": round(best_aff, 3),
        "flex_pose_success_lt2A": flex_hit,
        "delta_top1_ligand_rmsd": round(top1_rmsd - rigid_top1_rmsd, 4),
        "rescued_to_top1": bool((not rigid_hit) and flex_hit),
        "asn55_pre_orientation": asn55_pre,
        "asn55_post_orientation": asn55_post,
        "asn55_flipped_to_native": asn55_flipped_to_native,
        "asn55_sc_rmsd_3ip0_pre": round(asn55_rmsd_pre, 4),
        "asn55_sc_rmsd_3ip0_post": round(asn55_rmsd_post, 4),
        "arg92_sc_rmsd_3ip0_pre": round(arg92_rmsd_pre, 4),
        "arg92_sc_rmsd_3ip0_post": round(arg92_rmsd_post, 4),
        "flex_pi_stack": len(pi_res),
        "flex_hbonds_count": hbonds,
        "flex_recovered_key_residues": ";".join(recovered_list),
        "runtime_seconds": runtime_s,
    }
    return row, docked_mol_h, dock_to_cryst, post_moved_heavy


def write_induced_fit_complex_pdb(
    label: str,
    rec_pdb: Path,
    post_moved_heavy: dict[int, dict[str, np.ndarray]],
    docked_mol_h: Chem.Mol,
    dock_to_cryst: dict[int, str],
    row: dict[str, Any],
    out_dir: Path,
) -> tuple[Path, Path]:
    """Write Top-1 induced-fit ligand SDF and receptor PDB (with updated ASN55/ARG92 + docked HHS)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{label}__{row['docking_id']}_flex"
    sdf_path = out_dir / f"{stem}_ligand.sdf"
    pdb_path = out_dir / f"{stem}_complex.pdb"
    conf0 = docked_mol_h.GetConformer(0)

    mol_top1 = Chem.Mol(docked_mol_h)
    mol_top1.RemoveAllConformers()
    mol_top1.AddConformer(Chem.Conformer(conf0), assignId=True)
    mol_top1.SetProp("_Name", f"{row['docking_id']}_HHS_flex_top1")
    mol_top1.SetProp("docking_id", str(row["docking_id"]))
    mol_top1.SetProp("model_id", str(row["model_id"]))
    mol_top1.SetProp("flex_residues", str(row["flex_residues"]))
    mol_top1.SetProp("flex_top1_affinity_kcal_mol", str(row["flex_top1_affinity"]))
    mol_top1.SetProp("flex_top1_ligand_rmsd_A", str(row["flex_top1_ligand_rmsd"]))
    mol_top1.SetProp("asn55_transition", f"{row['asn55_pre_orientation']}->{row['asn55_post_orientation']}")
    w = Chem.SDWriter(str(sdf_path))
    w.write(mol_top1)
    w.close()

    out_lines = [
        f"REMARK   1 Flexible-sidechain Vina ablation ({row['flex_residues']}): {row['docking_id']}",
        f"REMARK   2 rigid_rmsd={row['rigid_top1_ligand_rmsd']} A -> flex_rmsd={row['flex_top1_ligand_rmsd']} A | "
        f"ASN55: {row['asn55_pre_orientation']}->{row['asn55_post_orientation']} | "
        f"flex_hbonds={row['flex_hbonds_count']} flex_pi={row['flex_pi_stack']}",
    ]
    n_prot = 0
    for ln in rec_pdb.read_text(encoding="utf-8").splitlines():
        if ln.startswith("ATOM  "):
            resseq = int(ln[22:26])
            aname = ln[12:16].strip()
            if resseq in post_moved_heavy and aname in post_moved_heavy[resseq]:
                xyz = post_moved_heavy[resseq][aname]
                ln = f"{ln[:30]}{xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}{ln[54:]}"
            out_lines.append(ln)
            n_prot += 1
        elif ln.startswith("TER"):
            out_lines.append(ln)
    if not out_lines[-1].startswith("TER"):
        out_lines.append("TER")

    cryst_order = ["N1", "C2", "N2", "N3", "C4", "O4", "N5", "C6A", "O6A", "O6B", "C6", "C7", "N8", "C9", "C10"]
    cryst_to_dock = {cname: d_i for d_i, cname in dock_to_cryst.items()}
    serial = n_prot + 2
    for cname in cryst_order:
        d_i = cryst_to_dock[cname]
        pos = conf0.GetAtomPosition(d_i)
        elem = docked_mol_h.GetAtomWithIdx(d_i).GetSymbol()
        name_field = f" {cname:<3s}" if len(cname) < 4 else f"{cname:<4s}"
        out_lines.append(
            f"HETATM{serial:5d} {name_field} HHS B 182    "
            f"{pos.x:8.3f}{pos.y:8.3f}{pos.z:8.3f}  1.00  0.00          {elem:>2s}  "
        )
        serial += 1
    out_lines.append("END")
    pdb_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    return sdf_path, pdb_path


def write_flex_pymol_script(best_dir: Path, exported: list[tuple[str, Path, Path, dict[str, Any]]]) -> Path:
    pml = best_dir / "inspect_flex_ablation.pml"
    lines = [
        "# PyMOL inspection script: Flexible-sidechain Vina ablation (ASN55 + ARG92) vs 3IP0 crystal",
        "# Run from this directory: cd results/docking/best_poses_flex && pymol inspect_flex_ablation.pml",
        "reinitialize",
        "bg_color white",
        "load ../../../data/raw/3IP0_protein_clean.pdb, ref_3IP0_prot",
        "load ../../../data/raw/HHS_crystal.pdb, ref_HHS_crystal",
        "color gray80, ref_3IP0_prot",
        "color yellow, ref_HHS_crystal",
        "show sticks, ref_HHS_crystal",
        "util.cnc ref_HHS_crystal",
        "show sticks, ref_3IP0_prot and resi 42+43+45+53+55+89+92+95+123",
        "distance hbond_ref_3ip0, ref_HHS_crystal, ref_3IP0_prot and resi 42+43+55+92+95, mode=2",
        "",
        "# Reference pre-flex AF3 receptor (showing Apo-flipped ASN 55 before induced fit)",
        "load ../../../data/selected_for_docking/alphafold3/alphafold3_sel05_best_pocket_rmsd.pdb, af3_sel05_preflex_prot",
        "color wheat, af3_sel05_preflex_prot",
        "show sticks, af3_sel05_preflex_prot and resi 55+92",
        "",
    ]
    colors = ["cyan", "salmon", "marine", "tv_green", "orange", "magenta", "slate", "forest", "sand"]
    for i, (label, _sdf_p, pdb_p, row) in enumerate(exported):
        obj = f"flex_{label}"
        col = colors[i % len(colors)]
        lines.extend(
            [
                f"# {label}: {row['docking_id']} | rigid={row['rigid_top1_ligand_rmsd']}A -> flex={row['flex_top1_ligand_rmsd']}A (ASN55 {row['asn55_pre_orientation']}->{row['asn55_post_orientation']})",
                f"load {pdb_p.name}, {obj}",
                f"color {col}, {obj} and resn HHS",
                f"show sticks, {obj} and resn HHS",
                f"util.cnc {obj} and resn HHS",
                f"show sticks, {obj} and resi 42+43+45+53+55+89+92+95+123",
                f"distance hbond_flex_{label}, {obj} and resn HHS, {obj} and resi 42+43+55+92+95, mode=2",
                "",
            ]
        )
    lines.extend(
        [
            "hide lines",
            "hide cartoon",
            "show cartoon, ref_3IP0_prot",
            "set cartoon_transparency, 0.55",
            "disable flex_*",
            "disable hbond_*",
            "enable ref_3IP0_prot",
            "enable ref_HHS_crystal",
            "enable hbond_ref_3ip0",
            "enable af3_sel05_preflex_prot",
            "enable flex_alphafold3",
            "enable hbond_flex_alphafold3",
            "zoom ref_HHS_crystal, 8",
            "center ref_HHS_crystal",
        ]
    )
    pml.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return pml


def main() -> None:
    parser = argparse.ArgumentParser(description="Flexible-sidechain AutoDock Vina ablation (ASN55 + ARG92).")
    parser.add_argument("--config", type=str, default=None)
    parser.add_argument("--flex-residues", type=str, default="A:55,A:92", help="Meeko -f spec (default: A:55,A:92)")
    parser.add_argument(
        "--panel",
        type=str,
        default="best_plus_medoid",
        choices=["best_plus_medoid", "best_only", "all"],
        help="Receptor subset: best_plus_medoid (2 ctrl + sel01 + sel04..07 = 37), best_only (30), or all (72)",
    )
    parser.add_argument("--exhaustiveness", type=int, default=32)
    parser.add_argument("--num-modes", type=int, default=9)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--cpus-per-job", type=int, default=4)
    parser.add_argument("--reuse-existing", action="store_true")
    args = parser.parse_args()

    cfg = load_config(args.config)
    paths = cfg["paths"]
    seed = int(cfg["analysis"]["random_seed"])
    box_size = np.array(cfg["docking"]["box_size_angstrom"], dtype=np.float64)
    success_cutoff = float(cfg["docking"]["success_ligand_rmsd_angstrom"])
    pocket_motif = json.loads(resolve_path(paths["pocket_motif_json"]).read_text(encoding="utf-8"))
    box_center = np.array(pocket_motif["ligand"]["centroid_3ip0_frame"], dtype=np.float64)

    sel_root = resolve_path(paths["selected_dir"])
    manifest_path = resolve_path(paths["docking_manifest_csv"])
    docking_dir = resolve_path(paths["docking_results_dir"])
    rigid_summary_path = docking_dir / "docking_summary.csv"
    lig_pdbqt = docking_dir / "work" / "ligand" / "HHS_ph74.pdbqt"
    if not lig_pdbqt.exists():
        raise FileNotFoundError(f"Unbiased ligand PDBQT missing: {lig_pdbqt} (run scripts/08_run_docking.py first)")

    work_dir = docking_dir / "work" / "flex_ablation"
    best_dir = docking_dir / "best_poses_flex"
    ablations_dir = resolve_path(paths["results_dir"]) / "ablations"
    out_csv = ablations_dir / "docking_flex_ablation.csv"
    summary_csv = ablations_dir / "docking_flex_ablation_summary.csv"

    meeko_rec_exe = find_executable("mk_prepare_receptor.py")
    vina_exe = find_executable("vina")

    cryst_names, ref_spy, hhs_cryst = build_crystal_reference_mol(
        resolve_path(paths["ligand_ideal_sdf"]),
        resolve_path(paths["ligand_crystal_pdb"]),
    )
    holo_prot_by_res = parse_heavy_pdb_by_res(resolve_path(paths["holo_clean_pdb"]))

    with manifest_path.open("r", encoding="utf-8") as fh:
        manifest_rows = list(csv.DictReader(fh))
    with rigid_summary_path.open("r", encoding="utf-8") as fh:
        rigid_by_id = {r["docking_id"]: r for r in csv.DictReader(fh)}

    # Objective pre-docking panel selection
    selected_rows: list[dict[str, str]] = []
    for r in manifest_rows:
        if r["model_id"] == "control":
            selected_rows.append(r)
        elif args.panel == "all":
            selected_rows.append(r)
        elif args.panel == "best_only" and r["selection_reason"] == "best_pocket_rmsd":
            selected_rows.append(r)
        elif args.panel == "best_plus_medoid" and r["selection_reason"] in {"cluster_medoid_c1", "best_pocket_rmsd"}:
            selected_rows.append(r)

    print(
        f"[flex] Panel='{args.panel}' ({len(selected_rows)} receptors), flex_residues='{args.flex_residues}', "
        f"exhaustiveness={args.exhaustiveness}, num_modes={args.num_modes}, seed={seed}, "
        f"workers={args.workers} x cpu={args.cpus_per_job}"
    )

    tasks: list[dict[str, Any]] = []
    for r in selected_rows:
        did = r["docking_id"]
        tasks.append(
            {
                "docking_id": did,
                "rec_pdb": str(sel_root / r["relative_pdb_path"]),
                "rec_base": str(work_dir / "receptors_pdbqt" / did),
                "lig_pdbqt": str(lig_pdbqt),
                "out_pdbqt": str(work_dir / "poses_pdbqt" / f"{did}_flex_out.pdbqt"),
                "log_path": str(work_dir / "logs" / f"{did}_flex.log"),
                "meeko_rec_exe": meeko_rec_exe,
                "vina_exe": vina_exe,
                "flex_spec": args.flex_residues,
                "center": box_center.tolist(),
                "box_size": box_size.tolist(),
                "exhaustiveness": args.exhaustiveness,
                "num_modes": args.num_modes,
                "seed": seed,
                "cpus_per_job": args.cpus_per_job,
                "reuse_existing": args.reuse_existing,
            }
        )

    t_all = time.perf_counter()
    row_by_id = {r["docking_id"]: r for r in selected_rows}
    eval_map: dict[str, tuple[dict[str, Any], Chem.Mol, dict[int, str], dict[int, dict[str, np.ndarray]]]] = {}

    done = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        futs = {pool.submit(run_single_flex_docking, t): t["docking_id"] for t in tasks}
        for fut in concurrent.futures.as_completed(futs):
            did = futs[fut]
            res = fut.result()
            m_row = row_by_id[did]
            ev = evaluate_flex_result(
                m_row=m_row,
                rigid_row=rigid_by_id[did],
                rec_pdb=sel_root / m_row["relative_pdb_path"],
                rigid_pdbqt=Path(res["rigid_pdbqt"]),
                out_pdbqt=Path(res["out_pdbqt"]),
                ref_spy=ref_spy,
                cryst_names=cryst_names,
                hhs_cryst=hhs_cryst,
                holo_prot_by_res=holo_prot_by_res,
                flex_spec=args.flex_residues,
                success_cutoff=success_cutoff,
                runtime_s=res["runtime_seconds"],
            )
            eval_map[did] = ev
            erow = ev[0]
            done += 1
            tag = "RESCUED!" if erow["rescued_to_top1"] else ("HIT" if erow["flex_pose_success_lt2A"] else "miss")
            print(
                f"  [{done:2d}/{len(selected_rows)}] {did:40s} ({res['runtime_seconds']:4.1f}s) | "
                f"RMSD: {erow['rigid_top1_ligand_rmsd']:5.2f}->{erow['flex_top1_ligand_rmsd']:5.2f} A ({tag:8s}) | "
                f"aff={erow['flex_top1_affinity']:6.3f} | ASN55:{erow['asn55_pre_orientation'][:3]}->{erow['asn55_post_orientation'][:3]} | "
                f"pi:{erow['rigid_pi_stack']}->{erow['flex_pi_stack']} hb:{erow['rigid_hbonds_count']}->{erow['flex_hbonds_count']}"
            )

    # Write per-receptor ablation CSV in manifest order
    ordered_rows = [eval_map[r["docking_id"]][0] for r in selected_rows]
    ablations_dir.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(ordered_rows[0].keys()))
        writer.writeheader()
        writer.writerows(ordered_rows)
    print(f"\n[ok] Wrote {len(ordered_rows)} rows -> {out_csv}")

    # Build per-model summary CSV
    model_order = [m["id"] for m in cfg["models"]]
    summary_rows: list[dict[str, Any]] = []
    for grp in ["1HKA_apo_control", "3IP0_holo_control"] + model_order:
        if grp in ("1HKA_apo_control", "3IP0_holo_control"):
            grows = [r for r in ordered_rows if r["docking_id"] == grp]
            label = grp
        else:
            grows = [r for r in ordered_rows if r["model_id"] == grp]
            label = grp
        if not grows:
            continue
        n = len(grows)
        n_rigid_hit = sum(1 for r in grows if r["rigid_pose_success_lt2A"])
        n_flex_hit = sum(1 for r in grows if r["flex_pose_success_lt2A"])
        n_flex_any = sum(1 for r in grows if r["flex_best_ligand_rmsd"] < success_cutoff)
        n_rescued = sum(1 for r in grows if r["rescued_to_top1"])
        n_asn_pre_flip = sum(1 for r in grows if r["asn55_pre_orientation"] == "FLIPPED")
        n_asn_rescued = sum(1 for r in grows if r["asn55_flipped_to_native"])
        summary_rows.append(
            {
                "group": label,
                "n_receptors": n,
                "rigid_top1_hits": n_rigid_hit,
                "flex_top1_hits": n_flex_hit,
                "flex_any_mode_hits": n_flex_any,
                "rescued_to_top1": n_rescued,
                "rigid_min_top1_rmsd": round(min(r["rigid_top1_ligand_rmsd"] for r in grows), 4),
                "flex_min_top1_rmsd": round(min(r["flex_top1_ligand_rmsd"] for r in grows), 4),
                "rigid_median_top1_rmsd": round(float(np.median([r["rigid_top1_ligand_rmsd"] for r in grows])), 4),
                "flex_median_top1_rmsd": round(float(np.median([r["flex_top1_ligand_rmsd"] for r in grows])), 4),
                "flex_best_top1_affinity": round(min(r["flex_top1_affinity"] for r in grows), 3),
                "asn55_pre_flipped_count": n_asn_pre_flip,
                "asn55_flipped_to_native_count": n_asn_rescued,
                "rigid_max_pi_stack": max(r["rigid_pi_stack"] for r in grows),
                "flex_max_pi_stack": max(r["flex_pi_stack"] for r in grows),
                "rigid_max_hbonds": max(r["rigid_hbonds_count"] for r in grows),
                "flex_max_hbonds": max(r["flex_hbonds_count"] for r in grows),
            }
        )

    with summary_csv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(summary_rows[0].keys()))
        writer.writeheader()
        writer.writerows(summary_rows)
    print(f"[ok] Wrote model summary ({len(summary_rows)} rows) -> {summary_csv}")

    # Export best induced-fit flex complex PDB per group (2 controls + 7 primary models) + PyMOL script
    if best_dir.exists():
        shutil.rmtree(best_dir)
    best_dir.mkdir(parents=True, exist_ok=True)
    exported: list[tuple[str, Path, Path, dict[str, Any]]] = []
    for cid, lbl in (("3IP0_holo_control", "ctrl_3IP0_holo"), ("1HKA_apo_control", "ctrl_1HKA_apo")):
        erow, dmol_h, dmap, moved = eval_map[cid]
        sdf_p, pdb_p = write_induced_fit_complex_pdb(lbl, sel_root / row_by_id[cid]["relative_pdb_path"], moved, dmol_h, dmap, erow, best_dir)
        exported.append((lbl, sdf_p, pdb_p, erow))
    for mid in model_order:
        mrows = [r for r in ordered_rows if r["model_id"] == mid]
        if not mrows:
            continue
        hits = [r for r in mrows if r["flex_pose_success_lt2A"]]
        chosen = min(hits, key=lambda r: (r["flex_top1_ligand_rmsd"], r["flex_top1_affinity"])) if hits else min(mrows, key=lambda r: r["flex_top1_ligand_rmsd"])
        did = chosen["docking_id"]
        erow, dmol_h, dmap, moved = eval_map[did]
        sdf_p, pdb_p = write_induced_fit_complex_pdb(mid, sel_root / row_by_id[did]["relative_pdb_path"], moved, dmol_h, dmap, erow, best_dir)
        exported.append((mid, sdf_p, pdb_p, erow))
    pml_p = write_flex_pymol_script(best_dir, exported)
    print(f"[ok] Exported {len(exported)} induced-fit flex complexes (.sdf + .pdb) + {pml_p.name} -> {best_dir}")

    # Print summary table
    print("\n=== Flexible-Sidechain Ablation Summary (A:55,A:92) ===")
    print(
        f"{'group':18s} {'N':>2s} {'RigHit':>6s} {'FlxHit':>6s} {'Resc':>4s} "
        f"{'RigMin':>7s} {'FlxMin':>7s} {'RigMed':>7s} {'FlxMed':>7s} "
        f"{'FlxAff':>7s} {'A55Flip':>7s} {'Pi(R->F)':>8s} {'HB(R->F)':>8s}"
    )
    for s in summary_rows:
        print(
            f"{s['group']:18s} {s['n_receptors']:2d} {s['rigid_top1_hits']:3d}/{s['n_receptors']:<2d} "
            f"{s['flex_top1_hits']:3d}/{s['n_receptors']:<2d} {s['rescued_to_top1']:4d} "
            f"{s['rigid_min_top1_rmsd']:7.3f} {s['flex_min_top1_rmsd']:7.3f} "
            f"{s['rigid_median_top1_rmsd']:7.3f} {s['flex_median_top1_rmsd']:7.3f} "
            f"{s['flex_best_top1_affinity']:7.3f} {s['asn55_flipped_to_native_count']:3d}/{s['asn55_pre_flipped_count']:<3d} "
            f"{s['rigid_max_pi_stack']:3d}->{s['flex_max_pi_stack']:<4d} "
            f"{s['rigid_max_hbonds']:3d}->{s['flex_max_hbonds']:<4d}"
        )
    print(f"\n[done] Total wall time: {time.perf_counter() - t_all:.1f}s")


if __name__ == "__main__":
    main()
