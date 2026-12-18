#!/usr/bin/env python3
"""Restrained OpenMM force-field relaxation for Stage 4 selected docking receptors.

Relieves unrelaxed steric clashes and compressed peptide bonds (observed in raw
AlphaFlow, IDPFold2+CG2ALL, and unrelaxed AF-Cluster outputs) uniformly across
all 70 predicted representative conformations in `data/selected_for_docking/`
while keeping the two crystal controls (`controls/*.pdb`) untouched.

Protocol (3-stage safeguarded Amber14 + GBn2 restrained minimization):
  - Topology/Hydrogen prep: PDBFixer adds temporary C-terminal OXT and pH 7.4 H.
  - Force field: `amber14-all.xml` + `implicit/gbn2.xml` (NoCutoff, double precision).
  - Stage 1 (clash relief with stereochemistry guards):
      Backbone heavy atoms restrained at 50 kcal/(mol*A^2), sidechains at
      5 kcal/(mol*A^2), plus flat-bottom L-chirality improper guard on
      (CA, N, C, CB) and flat-bottom trans-omega guard for initially trans
      peptide bonds, preventing L->D chiral inversions or trans->cis flips
      under extreme initial Lennard-Jones gradients.
  - Stage 2 (uniform restraint with guards):
      All 1,266 heavy atoms restrained uniformly at `stiffness` (default
      10.0 kcal/(mol*A^2), matching AlphaFold2 amber_relax) anchored to input
      coordinates.
  - Stage 3 (pure Amber14 + GBn2 + uniform restraint polish):
      Auxiliary chirality/omega guards turned off (`k_chi=0, k_om=0`), L-BFGS
      converged to 10 kJ/(mol*nm) (~2.39 kcal/(mol*nm)). If any residue ever
      inverts chirality during polish, Stage 2 coordinates with flat-bottom
      chirality guard are retained and re-polished cleanly.
  - Output normalization:
      Strips temporary hydrogens and OXT, re-aligns the 1,266 canonical heavy
      atoms onto the `3IP0` rigid core (127 CA atoms, exact Kabsch SVD), and
      writes clean PDB files preserving exact atom order, chain A, residue
      numbering 1..158, occupancy, and original B-factors (pLDDT).

Environment:
  conda activate relax   # Requires openmm, pdbfixer, numpy, pyyaml (+ optional meeko for verification)

Example usage:
  python scripts/07_relax_selected_receptors.py
  python scripts/07_relax_selected_receptors.py --models alphaflow --output-dir /tmp/test_rel
  python scripts/07_relax_selected_receptors.py --from-raw --verify-meeko
"""

from __future__ import annotations

import argparse
import csv
import math
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import openmm as mm
import openmm.app as app
import openmm.unit as unit
import yaml
from pdbfixer import PDBFixer

# Standard heavy-atom covalent bonds for canonical 20 amino acids (for pre/post audit)
AA_BONDS: dict[str, list[tuple[str, str]]] = {
    "GLY": [("N", "CA"), ("CA", "C"), ("C", "O")],
    "ALA": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB")],
    "SER": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "OG")],
    "CYS": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "SG")],
    "VAL": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG1"), ("CB", "CG2")],
    "ILE": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG1"), ("CB", "CG2"), ("CG1", "CD1")],
    "LEU": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD1"), ("CG", "CD2")],
    "THR": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "OG1"), ("CB", "CG2")],
    "ARG": [
        ("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"),
        ("CD", "NE"), ("NE", "CZ"), ("CZ", "NH1"), ("CZ", "NH2"),
    ],
    "LYS": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "CE"), ("CE", "NZ")],
    "ASP": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "OD1"), ("CG", "OD2")],
    "ASN": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "OD1"), ("CG", "ND2")],
    "GLU": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "OE1"), ("CD", "OE2")],
    "GLN": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "OE1"), ("CD", "NE2")],
    "MET": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "SD"), ("SD", "CE")],
    "HIS": [
        ("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
        ("CG", "ND1"), ("CG", "CD2"), ("ND1", "CE1"), ("CD2", "NE2"), ("CE1", "NE2"),
    ],
    "PRO": [("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"), ("CG", "CD"), ("CD", "N")],
    "PHE": [
        ("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
        ("CG", "CD1"), ("CG", "CD2"), ("CD1", "CE1"), ("CD2", "CE2"), ("CE1", "CZ"), ("CE2", "CZ"),
    ],
    "TYR": [
        ("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
        ("CG", "CD1"), ("CG", "CD2"), ("CD1", "CE1"), ("CD2", "CE2"), ("CE1", "CZ"), ("CE2", "CZ"), ("CZ", "OH"),
    ],
    "TRP": [
        ("N", "CA"), ("CA", "C"), ("C", "O"), ("CA", "CB"), ("CB", "CG"),
        ("CG", "CD1"), ("CG", "CD2"), ("CD1", "NE1"), ("NE1", "CE2"), ("CD2", "CE2"),
        ("CD2", "CE3"), ("CE2", "CZ2"), ("CE3", "CZ3"), ("CZ2", "CH2"), ("CZ3", "CH2"),
    ],
}

# Equivalent terminal/ring sidechain swaps matching scripts/utils/utils_structure.py
SYMMETRIC_SIDECHAIN_SWAPS: dict[str, list[tuple[tuple[str, str], ...]]] = {
    "ASP": [(("OD1", "OD2"),)],
    "GLU": [(("OE1", "OE2"),)],
    "VAL": [(("CG1", "CG2"),)],
    "LEU": [(("CD1", "CD2"),)],
    "ARG": [(("NH1", "NH2"),)],
    "PHE": [(("CD1", "CD2"), ("CE1", "CE2"))],
    "TYR": [(("CD1", "CD2"), ("CE1", "CE2"))],
}

COV_RAD: dict[str, float] = {"C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05}
BACKBONE_ATOMS = {"N", "CA", "C", "O"}


def get_repo_root() -> Path:
    return Path(__file__).resolve().parent.parent


def load_config(config_path: str | Path | None = None) -> dict[str, Any]:
    root = get_repo_root()
    cfg_path = Path(config_path) if config_path else root / "configs" / "project_config.yaml"
    if not cfg_path.is_absolute():
        cfg_path = root / cfg_path
    with cfg_path.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    cfg["_repo_root"] = str(root)
    return cfg


def resolve_path(cfg: dict[str, Any], rel_or_abs: str | Path) -> Path:
    p = Path(rel_or_abs)
    return p if p.is_absolute() else Path(cfg["_repo_root"]) / p


def get_rigid_core_residues(cfg: dict[str, Any]) -> list[int]:
    n_res = int(cfg["project"]["expected_length"])
    sdef = cfg["structure_definitions"]
    excl = set(sdef["loop1_residues"] + sdef["loop2_residues"] + sdef["loop3_residues"])
    return sorted(set(range(1, n_res + 1)) - excl)


def parse_pdb_heavy(
    pdb_path: Path,
    canonical_sort: bool = False,
) -> tuple[list[tuple[int, str, str]], dict[tuple[int, str], tuple[str, str, np.ndarray]]]:
    """Parse protein heavy atoms (excluding H/D and OXT).

    Returns:
      - lines: list of (res_id, atom_name, raw_pdb_line)
      - atoms: dict[(res_id, atom_name)] -> (res_name, element, xyz_angstrom)
    """
    raw_records: list[tuple[int, str, str, str, str, np.ndarray]] = []
    seen: set[tuple[int, str]] = set()
    with pdb_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("ATOM  "):
                continue
            an = line[12:16].strip()
            altloc = line[16].strip()
            if altloc not in ("", "A", "1"):
                continue
            rn = line[17:20].strip()
            rid = int(line[22:26].strip())
            elem = line[76:78].strip().upper() if len(line) >= 78 else ""
            if not elem:
                elem = an[0].upper()
            if elem in ("H", "D") or an == "OXT":
                continue
            key = (rid, an)
            if key in seen:
                continue
            seen.add(key)
            xyz = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                dtype=np.float64,
            )
            # Normalize chain ID to A on output line
            norm_line = f"{line[:21]}A{line[22:]}" if len(line) >= 22 else line
            raw_records.append((rid, an, rn, elem, norm_line.rstrip("\r\n"), xyz))

    if canonical_sort:
        raw_records.sort(key=lambda r: (r[0], r[1]))

    lines: list[tuple[int, str, str]] = []
    atoms: dict[tuple[int, str], tuple[str, str, np.ndarray]] = {}
    for idx, (rid, an, rn, elem, line_txt, xyz) in enumerate(raw_records, start=1):
        # Renumber serial if canonical_sort changed order
        if canonical_sort:
            line_txt = f"ATOM  {idx:5d}{line_txt[11:]}"
        lines.append((rid, an, line_txt))
        atoms[(rid, an)] = (rn, elem, xyz)
    return lines, atoms


def write_updated_pdb(
    lines: list[tuple[int, str, str]],
    coords: dict[tuple[int, str], tuple[str, str, np.ndarray]],
    out_path: Path,
) -> None:
    """Write PDB updating ONLY XYZ coordinates while preserving exact atom order and metadata."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_lines: list[str] = []
    for rid, an, line in lines:
        x, y, z = coords[(rid, an)][2]
        out_lines.append(f"{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}")
    out_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")


def kabsch_align(
    ref_atoms: dict[tuple[int, str], tuple[str, str, np.ndarray]],
    mob_atoms: dict[tuple[int, str], tuple[str, str, np.ndarray]],
    align_res_ids: list[int],
) -> tuple[dict[tuple[int, str], tuple[str, str, np.ndarray]], float]:
    """Rigid-body Kabsch superposition (det(R)=+1) of mob_atoms onto ref_atoms using core CA atoms."""
    ref_pts = np.array([ref_atoms[(r, "CA")][2] for r in align_res_ids], dtype=np.float64)
    mob_pts = np.array([mob_atoms[(r, "CA")][2] for r in align_res_ids], dtype=np.float64)

    ref_mean = ref_pts.mean(axis=0)
    mob_mean = mob_pts.mean(axis=0)
    p = mob_pts - mob_mean
    q = ref_pts - ref_mean

    cov = p.T @ q
    u, _, vt = np.linalg.svd(cov)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    corr = np.diag([1.0, 1.0, d])
    rot = vt.T @ corr @ u.T

    aligned_pts = p @ rot.T + ref_mean
    align_rmsd = float(np.sqrt(np.mean(np.sum((aligned_pts - ref_pts) ** 2, axis=1))))

    aligned: dict[tuple[int, str], tuple[str, str, np.ndarray]] = {}
    for k, (rn, elem, xyz) in mob_atoms.items():
        new_xyz = (xyz - mob_mean) @ rot.T + ref_mean
        aligned[k] = (rn, elem, new_xyz)
    return aligned, align_rmsd


def dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    b0 = p0 - p1
    b1 = p2 - p1
    b2 = p3 - p2
    b1_norm = float(np.linalg.norm(b1))
    if b1_norm < 1e-8:
        return float("nan")
    b1u = b1 / b1_norm
    v = b0 - np.dot(b0, b1u) * b1u
    w = b2 - np.dot(b2, b1u) * b1u
    return math.degrees(math.atan2(float(np.dot(np.cross(b1u, v), w)), float(np.dot(v, w))))


def compute_symmetry_aware_pocket_rmsd(
    ref_atoms: dict[tuple[int, str], tuple[str, str, np.ndarray]],
    mob_atoms: dict[tuple[int, str], tuple[str, str, np.ndarray]],
    res_ids: list[int],
) -> float:
    """Direct (unfitted) symmetry-aware heavy-atom RMSD matching scripts/utils/utils_structure.py."""
    rset = set(res_ids)
    keys = sorted(k for k in ref_atoms if k[0] in rset and k in mob_atoms)
    if not keys:
        return float("nan")
    by_res: dict[int, list[str]] = defaultdict(list)
    for r, an in keys:
        by_res[r].append(an)

    sq_sum = 0.0
    for r, anames in by_res.items():
        rn = ref_atoms[(r, anames[0])][0]
        base_sq = sum(float(np.sum((ref_atoms[(r, a)][2] - mob_atoms[(r, a)][2]) ** 2)) for a in anames)
        groups = SYMMETRIC_SIDECHAIN_SWAPS.get(rn, ())
        for group in groups:
            if all((r, a) in mob_atoms and (r, b) in mob_atoms for a, b in group):
                orig_g = sum(
                    float(np.sum((ref_atoms[(r, a)][2] - mob_atoms[(r, a)][2]) ** 2))
                    + float(np.sum((ref_atoms[(r, b)][2] - mob_atoms[(r, b)][2]) ** 2))
                    for a, b in group
                )
                swap_g = sum(
                    float(np.sum((ref_atoms[(r, a)][2] - mob_atoms[(r, b)][2]) ** 2))
                    + float(np.sum((ref_atoms[(r, b)][2] - mob_atoms[(r, a)][2]) ** 2))
                    for a, b in group
                )
                base_sq += min(0.0, swap_g - orig_g)
        sq_sum += base_sq
    return float(np.sqrt(max(sq_sum, 0.0) / len(keys)))


def audit_geometry(
    atoms: dict[tuple[int, str], tuple[str, str, np.ndarray]],
    n_res: int = 158,
) -> dict[str, Any]:
    """Compute backbone peptide bond, chirality, cis-peptide, and non-bonded clash metrics."""
    keys = sorted(atoms.keys())
    idx_of = {k: i for i, k in enumerate(keys)}
    res_names = {r: atoms[(r, "CA")][0] for r in range(1, n_res + 1)}

    adj: dict[int, set[int]] = defaultdict(set)
    for r in range(1, n_res + 1):
        for a1, a2 in AA_BONDS.get(res_names[r], []):
            i, j = idx_of.get((r, a1)), idx_of.get((r, a2))
            if i is not None and j is not None:
                adj[i].add(j)
                adj[j].add(i)

    cn_vals: list[float] = []
    caca_vals: list[float] = []
    cis_nonpro = 0
    for r in range(1, n_res):
        ic, in_ = idx_of[(r, "C")], idx_of[(r + 1, "N")]
        adj[ic].add(in_)
        adj[in_].add(ic)
        cn_vals.append(float(np.linalg.norm(atoms[(r, "C")][2] - atoms[(r + 1, "N")][2])))
        caca_vals.append(float(np.linalg.norm(atoms[(r, "CA")][2] - atoms[(r + 1, "CA")][2])))
        if res_names[r + 1] != "PRO":
            om = dihedral_deg(
                atoms[(r, "CA")][2],
                atoms[(r, "C")][2],
                atoms[(r + 1, "N")][2],
                atoms[(r + 1, "CA")][2],
            )
            if abs(om) < 90.0:
                cis_nonpro += 1

    # L-chirality check via signed volume det([N-CA, C-CA, CB-CA]) > 0
    d_chiral = 0
    for r in range(1, n_res + 1):
        if (r, "CB") not in atoms:
            continue
        ca = atoms[(r, "CA")][2]
        vol = float(np.dot(np.cross(atoms[(r, "N")][2] - ca, atoms[(r, "C")][2] - ca), atoms[(r, "CB")][2] - ca))
        if vol < 0.0:
            d_chiral += 1

    # Build 1-2 and 1-3 masks for vectorized pairwise distance audit
    n_at = len(keys)
    coords = np.array([atoms[k][2] for k in keys], dtype=np.float64)
    elems = [atoms[k][1] for k in keys]
    cov_arr = np.array([COV_RAD.get(e, 0.76) for e in elems], dtype=np.float64)

    diff = coords[:, None, :] - coords[None, :, :]
    dmat = np.sqrt(np.sum(diff * diff, axis=-1))

    is_12 = np.zeros((n_at, n_at), dtype=bool)
    np.fill_diagonal(is_12, True)
    for i, nbrs in adj.items():
        for j in nbrs:
            is_12[i, j] = True

    is_13 = np.zeros((n_at, n_at), dtype=bool)
    for mid, nbrs in adj.items():
        nl = list(nbrs)
        for p in range(len(nl)):
            for q in range(p + 1, len(nl)):
                is_13[nl[p], nl[q]] = True
                is_13[nl[q], nl[p]] = True

    upper = np.triu(np.ones((n_at, n_at), dtype=bool), k=1)
    nb_mask = upper & (~is_12) & (~is_13)
    not12_mask = upper & (~is_12)

    nb_dists = dmat[nb_mask]
    cov_thresh = cov_arr[:, None] + cov_arr[None, :] + 0.40
    n_spurious_cov = int(np.sum((dmat < cov_thresh) & not12_mask))

    return {
        "min_cn": round(min(cn_vals), 4),
        "max_cn": round(max(cn_vals), 4),
        "n_cn_lt10": int(sum(d < 1.0 for d in cn_vals)),
        "min_caca": round(min(caca_vals), 4),
        "max_caca": round(max(caca_vals), 4),
        "min_nb_dist": round(float(nb_dists.min()), 4),
        "n_nb_lt15": int(np.sum(nb_dists < 1.5)),
        "n_nb_lt20": int(np.sum(nb_dists < 2.0)),
        "n_spurious_cov": n_spurious_cov,
        "d_chiral": d_chiral,
        "cis_nonpro": cis_nonpro,
    }


def detect_l_chirality_sign(holo_clean_pdb: Path) -> float:
    """Empirically verify OpenMM CustomTorsionForce(CA, N, C, CB) sign on crystal 3IP0 THR1."""
    fixer = PDBFixer(filename=str(holo_clean_pdb))
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    idx_map = {(int(a.residue.id), a.name): a.index for a in fixer.topology.atoms()}
    sys0 = mm.System()
    for _ in range(fixer.topology.getNumAtoms()):
        sys0.addParticle(12.0)
    tf = mm.CustomTorsionForce("theta")
    tf.addTorsion(idx_map[(1, "CA")], idx_map[(1, "N")], idx_map[(1, "C")], idx_map[(1, "CB")], [])
    sys0.addForce(tf)
    ctx = mm.Context(sys0, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    ctx.setPositions(fixer.positions)
    theta = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    return 1.0 if theta > 0.0 else -1.0


def relax_single_pdb(
    pdb_path: Path,
    orig_atoms: dict[tuple[int, str], tuple[str, str, np.ndarray]],
    stiffness_kcal: float,
    ph: float,
    platform_name: str,
    l_sign: float,
    n_res: int = 158,
) -> tuple[dict[tuple[int, str], tuple[str, str, np.ndarray]], float, float, bool]:
    """Run 3-stage safeguarded Amber14+GBn2 restrained minimization.

    Returns (relaxed_atoms, pre_energy_kcal, post_energy_kcal, used_chirality_fallback).
    """
    fixer = PDBFixer(filename=str(pdb_path))
    fixer.findMissingResidues()
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(ph)

    forcefield = app.ForceField("amber14-all.xml", "implicit/gbn2.xml")
    system = forcefield.createSystem(
        fixer.topology,
        nonbondedMethod=app.NoCutoff,
        constraints=None,
    )

    atom_map = {(int(a.residue.id), a.name): a.index for a in fixer.topology.atoms()}
    pos_nm = fixer.positions.value_in_unit(unit.nanometers)

    # Separate backbone and sidechain heavy-atom harmonic restraints
    bb_restraint = mm.CustomExternalForce("0.5 * k_bb * ((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
    bb_restraint.addGlobalParameter("k_bb", 50.0 * unit.kilocalories_per_mole / (unit.angstroms ** 2))
    for p in ("x0", "y0", "z0"):
        bb_restraint.addPerParticleParameter(p)

    sc_restraint = mm.CustomExternalForce("0.5 * k_sc * ((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
    sc_restraint.addGlobalParameter("k_sc", 5.0 * unit.kilocalories_per_mole / (unit.angstroms ** 2))
    for p in ("x0", "y0", "z0"):
        sc_restraint.addPerParticleParameter(p)

    for atom in fixer.topology.atoms():
        if atom.element is not None and atom.element.symbol != "H" and atom.name != "OXT":
            p = pos_nm[atom.index]
            if atom.name in BACKBONE_ATOMS:
                bb_restraint.addParticle(atom.index, [p[0], p[1], p[2]])
            else:
                sc_restraint.addParticle(atom.index, [p[0], p[1], p[2]])
    system.addForce(bb_restraint)
    system.addForce(sc_restraint)

    # Flat-bottom L-chirality guard on (CA, N, C, CB): zero penalty when sign * theta >= 0.45 rad (~25.8 deg)
    chi_force = mm.CustomTorsionForce(
        f"0.5 * k_chi * step(0.45 - ({l_sign}) * theta) * (0.45 - ({l_sign}) * theta)^2"
    )
    chi_force.addGlobalParameter("k_chi", 2000.0)
    for r in range(1, n_res + 1):
        if (r, "CB") in atom_map:
            chi_force.addTorsion(
                atom_map[(r, "CA")],
                atom_map[(r, "N")],
                atom_map[(r, "C")],
                atom_map[(r, "CB")],
                [],
            )
    system.addForce(chi_force)

    # Flat-bottom trans-peptide omega guard for initially trans bonds: zero penalty when |omega| >= ~139 deg
    om_force = mm.CustomTorsionForce("0.5 * k_om * step(cos(theta) + 0.75) * (cos(theta) + 0.75)^2")
    om_force.addGlobalParameter("k_om", 1000.0)
    for r in range(1, n_res):
        om_pre = dihedral_deg(
            orig_atoms[(r, "CA")][2],
            orig_atoms[(r, "C")][2],
            orig_atoms[(r + 1, "N")][2],
            orig_atoms[(r + 1, "CA")][2],
        )
        if abs(om_pre) >= 90.0:
            om_force.addTorsion(
                atom_map[(r, "CA")],
                atom_map[(r, "C")],
                atom_map[(r + 1, "N")],
                atom_map[(r + 1, "CA")],
                [],
            )
    system.addForce(om_force)

    integrator = mm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    platform = mm.Platform.getPlatformByName(platform_name)
    props = {"Precision": "double"} if platform_name == "CUDA" else {}
    sim = app.Simulation(fixer.topology, system, integrator, platform, props)
    sim.context.setPositions(fixer.positions)

    k_std_kj = (
        stiffness_kcal * unit.kilocalories_per_mole / (unit.angstroms ** 2)
    ).value_in_unit(unit.kilojoules_per_mole / (unit.nanometers ** 2))
    tol = 10.0 * unit.kilojoules_per_mole / unit.nanometer

    # Measure raw pre-relaxation potential energy under standard uniform k (without auxiliary guards)
    sim.context.setParameter("k_bb", k_std_kj)
    sim.context.setParameter("k_sc", k_std_kj)
    sim.context.setParameter("k_chi", 0.0)
    sim.context.setParameter("k_om", 0.0)
    e0 = sim.context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)

    # Stage 1: Relieve severe sidechain clashes while protecting backbone, chirality, and trans-omega
    sim.context.setParameter(
        "k_bb",
        (50.0 * unit.kilocalories_per_mole / (unit.angstroms ** 2)).value_in_unit(
            unit.kilojoules_per_mole / (unit.nanometers ** 2)
        ),
    )
    sim.context.setParameter(
        "k_sc",
        (5.0 * unit.kilocalories_per_mole / (unit.angstroms ** 2)).value_in_unit(
            unit.kilojoules_per_mole / (unit.nanometers ** 2)
        ),
    )
    sim.context.setParameter("k_chi", 2000.0)
    sim.context.setParameter("k_om", 1000.0)
    sim.minimizeEnergy(tolerance=tol, maxIterations=500)

    # Stage 2: Uniform heavy-atom restraint with flat-bottom stereochemistry guards
    sim.context.setParameter("k_bb", k_std_kj)
    sim.context.setParameter("k_sc", k_std_kj)
    sim.minimizeEnergy(tolerance=tol, maxIterations=1000)
    stage2_pos = sim.context.getState(getPositions=True).getPositions()

    # Stage 3: Pure Amber14 + GBn2 + uniform heavy-atom restraint polish (auxiliary guards off)
    sim.context.setParameter("k_chi", 0.0)
    sim.context.setParameter("k_om", 0.0)
    sim.minimizeEnergy(tolerance=tol, maxIterations=0)

    def extract_heavy(state_obj: mm.State) -> dict[tuple[int, str], tuple[str, str, np.ndarray]]:
        pos_a = state_obj.getPositions(asNumpy=True).value_in_unit(unit.angstroms)
        out: dict[tuple[int, str], tuple[str, str, np.ndarray]] = {}
        for atom in fixer.topology.atoms():
            if atom.element is not None and atom.element.symbol != "H" and atom.name != "OXT":
                rid = int(atom.residue.id)
                key = (rid, atom.name)
                if key in orig_atoms:
                    rn, elem, _ = orig_atoms[key]
                    out[key] = (rn, elem, np.array(pos_a[atom.index], dtype=np.float64))
        return out

    state = sim.context.getState(getPositions=True, getEnergy=True)
    relaxed = extract_heavy(state)
    e1 = state.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)

    # Safety check: verify zero L->D chiral inversions and zero new trans->cis flips after unguarded polish
    used_fallback = False
    pre_cis_nonpro = audit_geometry(orig_atoms, n_res=n_res)["cis_nonpro"]
    post_chk = audit_geometry(relaxed, n_res=n_res)
    if post_chk["d_chiral"] > 0 or post_chk["cis_nonpro"] > pre_cis_nonpro:
        used_fallback = True
        sim.context.setPositions(stage2_pos)
        sim.context.setParameter("k_chi", 2000.0)
        sim.context.setParameter("k_om", 1000.0)
        sim.minimizeEnergy(tolerance=tol, maxIterations=0)
        state = sim.context.getState(getPositions=True, getEnergy=True)
        relaxed = extract_heavy(state)
        e1 = state.getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)

    return relaxed, e0, e1, used_fallback


def verify_meeko_strict(pdb_path: Path, meeko_exe: str | None) -> tuple[str, str]:
    """Run strict Meeko `mk_prepare_receptor.py` (no --forgive_extra_bonds, no --allow_bad_res)."""
    if not meeko_exe:
        return "skipped", ""
    with tempfile.TemporaryDirectory() as td:
        out_prefix = Path(td) / pdb_path.stem
        proc = subprocess.run(
            [meeko_exe, "--read_pdb", str(pdb_path), "-o", str(out_prefix), "-p"],
            capture_output=True,
            text=True,
        )
        ok = proc.returncode == 0 and Path(f"{out_prefix}.pdbqt").exists()
        if ok:
            return "True", ""
        msg = (proc.stderr.strip() or proc.stdout.strip()).splitlines()
        return "False", (msg[-1] if msg else f"exit_{proc.returncode}")


def compute_rmsd_dict(
    a: dict[tuple[int, str], tuple[str, str, np.ndarray]],
    b: dict[tuple[int, str], tuple[str, str, np.ndarray]],
    keys: list[tuple[int, str]],
) -> float:
    diffs = np.array([a[k][2] - b[k][2] for k in keys], dtype=np.float64)
    return float(np.sqrt(np.mean(np.sum(diffs * diffs, axis=1))))


def pick_platform(requested: str | None) -> str:
    available = [mm.Platform.getPlatform(i).getName() for i in range(mm.Platform.getNumPlatforms())]
    if requested:
        if requested not in available:
            raise ValueError(f"Requested OpenMM platform '{requested}' not in available {available}")
        return requested
    for cand in ("CUDA", "CPU", "Reference"):
        if cand in available:
            return cand
    return available[0]


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Restrained OpenMM relaxation for the 70 selected Stage 4 HPPK docking receptors."
    )
    parser.add_argument("--config", type=str, default=None, help="Path to configs/project_config.yaml")
    parser.add_argument("--models", nargs="+", default=None, help="Optional subset of model IDs to process")
    parser.add_argument("--docking-ids", nargs="+", default=None, help="Optional subset of docking IDs to process")
    parser.add_argument(
        "--from-raw",
        action="store_true",
        help="Read unrelaxed raw frames from data/ensembles/<model>/<source_frame_id>.pdb instead of data/selected_for_docking/",
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default=None,
        help="Optional alternate output root instead of overwriting data/selected_for_docking/ in place",
    )
    parser.add_argument(
        "--report-csv",
        type=str,
        default=None,
        help="Output CSV path (default: results/tables/docking_relaxation_report.csv)",
    )
    parser.add_argument(
        "--stiffness",
        type=float,
        default=10.0,
        help="Uniform heavy-atom harmonic restraint stiffness in kcal/(mol*A^2) (default: 10.0)",
    )
    parser.add_argument("--ph", type=float, default=7.4, help="Protonation pH for PDBFixer (default: 7.4)")
    parser.add_argument(
        "--platform",
        type=str,
        default=None,
        choices=["CUDA", "CPU", "Reference"],
        help="OpenMM platform (default: auto-prefer CUDA double, else CPU)",
    )
    parser.add_argument(
        "--no-verify-meeko",
        action="store_true",
        help="Skip strict mk_prepare_receptor.py verification on outputs",
    )
    parser.add_argument("--dry-run", action="store_true", help="List targets without modifying files")
    args = parser.parse_args()

    cfg = load_config(args.config)
    paths = cfg["paths"]
    n_res = int(cfg["project"]["expected_length"])
    core_res = get_rigid_core_residues(cfg)
    pocket_res = sorted(int(r) for r in cfg["structure_definitions"]["pocket_motif_residues"])

    sel_root = resolve_path(cfg, paths["selected_dir"])
    ens_root = resolve_path(cfg, paths["ensembles_dir"])
    out_root = Path(args.output_dir) if args.output_dir else sel_root
    manifest_path = resolve_path(cfg, paths["docking_manifest_csv"])
    holo_clean_pdb = resolve_path(cfg, paths["holo_clean_pdb"])
    report_path = (
        Path(args.report_csv)
        if args.report_csv
        else resolve_path(cfg, paths["tables_dir"]) / "docking_relaxation_report.csv"
    )

    _, holo_ref = parse_pdb_heavy(holo_clean_pdb, canonical_sort=True)
    l_sign = detect_l_chirality_sign(holo_clean_pdb)
    platform_name = pick_platform(args.platform)

    # Locate mk_prepare_receptor.py in the active Python bin dir or PATH
    meeko_exe: str | None = None
    if not args.no_verify_meeko:
        cand = Path(sys.executable).parent / "mk_prepare_receptor.py"
        meeko_exe = str(cand) if cand.exists() else shutil.which("mk_prepare_receptor.py")

    with manifest_path.open("r", encoding="utf-8") as fh:
        manifest_rows = list(csv.DictReader(fh))

    model_filter = set(args.models) if args.models else None
    id_filter = set(args.docking_ids) if args.docking_ids else None
    subset_mode = bool(model_filter or id_filter)

    targets: list[dict[str, str]] = []
    for row in manifest_rows:
        mid = row["model_id"]
        did = row["docking_id"]
        if model_filter and mid not in model_filter:
            continue
        if id_filter and did not in id_filter:
            continue
        targets.append(row)

    print(
        f"[relax] Targets={len(targets)} (from_raw={args.from_raw}, platform={platform_name}, "
        f"k={args.stiffness} kcal/mol/A^2, pH={args.ph}, meeko_verify={bool(meeko_exe)})"
    )
    if args.dry_run:
        for row in targets:
            print(f"  {row['docking_id']:40s} ({row['model_id']}) -> {out_root / row['relative_pdb_path']}")
        return

    report_rows: list[dict[str, Any]] = []
    t_all = time.perf_counter()

    for idx, row in enumerate(targets, start=1):
        did = row["docking_id"]
        mid = row["model_id"]
        src_fid = row["source_frame_id"]
        rel_path = row["relative_pdb_path"]
        dst_pdb = out_root / rel_path

        if mid == "control":
            # Never modify crystallographic controls; audit & Meeko-verify only
            src_pdb = sel_root / rel_path
            _, atoms = parse_pdb_heavy(src_pdb, canonical_sort=True)
            pre = audit_geometry(atoms, n_res=n_res)
            pkt_3ip0 = round(compute_symmetry_aware_pocket_rmsd(holo_ref, atoms, pocket_res), 4)
            mok, merr = verify_meeko_strict(src_pdb, meeko_exe)
            report_rows.append(
                {
                    "docking_id": did,
                    "model_id": mid,
                    "source_frame_id": src_fid,
                    "relaxed": False,
                    "forcefield": "none_crystal_control",
                    "restraint_k_kcal_mol_a2": 0.0,
                    "pre_min_cn": pre["min_cn"],
                    "pre_max_cn": pre["max_cn"],
                    "pre_n_cn_lt10": pre["n_cn_lt10"],
                    "pre_min_nb_dist": pre["min_nb_dist"],
                    "pre_n_nb_lt15": pre["n_nb_lt15"],
                    "pre_n_nb_lt20": pre["n_nb_lt20"],
                    "pre_n_spurious_cov": pre["n_spurious_cov"],
                    "pre_d_chiral": pre["d_chiral"],
                    "pre_cis_nonpro": pre["cis_nonpro"],
                    "pre_pocket_rmsd_3ip0": pkt_3ip0,
                    "pre_energy_kcal": "",
                    "post_min_cn": pre["min_cn"],
                    "post_max_cn": pre["max_cn"],
                    "post_n_cn_lt10": pre["n_cn_lt10"],
                    "post_min_nb_dist": pre["min_nb_dist"],
                    "post_n_nb_lt15": pre["n_nb_lt15"],
                    "post_n_nb_lt20": pre["n_nb_lt20"],
                    "post_n_spurious_cov": pre["n_spurious_cov"],
                    "post_d_chiral": pre["d_chiral"],
                    "post_cis_nonpro": pre["cis_nonpro"],
                    "post_pocket_rmsd_3ip0": pkt_3ip0,
                    "post_energy_kcal": "",
                    "core_ca_rmsd_drift": 0.0,
                    "global_ca_rmsd_drift": 0.0,
                    "all_heavy_rmsd_drift": 0.0,
                    "pocket_heavy_rmsd_drift": 0.0,
                    "delta_pocket_rmsd_3ip0": 0.0,
                    "chirality_fallback": False,
                    "meeko_ok": mok,
                    "meeko_error": merr,
                    "runtime_seconds": 0.0,
                }
            )
            print(f"[{idx:2d}/{len(targets)}] {did:40s} CONTROL (untouched) | meeko={mok}")
            continue

        t0 = time.perf_counter()
        if args.from_raw:
            raw_pdb = ens_root / mid / f"{src_fid}.pdb"
            lines, raw_atoms = parse_pdb_heavy(raw_pdb, canonical_sort=True)
            orig_atoms, _ = kabsch_align(holo_ref, raw_atoms, align_res_ids=core_res)
            with tempfile.TemporaryDirectory() as td:
                aligned_tmp = Path(td) / f"{did}.pdb"
                write_updated_pdb(lines, orig_atoms, aligned_tmp)
                relaxed_raw, e0, e1, used_fb = relax_single_pdb(
                    aligned_tmp, orig_atoms, args.stiffness, args.ph, platform_name, l_sign, n_res
                )
        else:
            src_pdb = sel_root / rel_path
            lines, orig_atoms = parse_pdb_heavy(src_pdb, canonical_sort=False)
            relaxed_raw, e0, e1, used_fb = relax_single_pdb(
                src_pdb, orig_atoms, args.stiffness, args.ph, platform_name, l_sign, n_res
            )

        # Re-align relaxed heavy atoms onto 3IP0 rigid core (127 CA) to eliminate any net rigid-body drift
        relaxed_atoms, _ = kabsch_align(holo_ref, relaxed_raw, align_res_ids=core_res)
        write_updated_pdb(lines, relaxed_atoms, dst_pdb)

        pre = audit_geometry(orig_atoms, n_res=n_res)
        post = audit_geometry(relaxed_atoms, n_res=n_res)

        all_keys = sorted(orig_atoms.keys())
        core_ca_keys = [(r, "CA") for r in core_res]
        all_ca_keys = [(r, "CA") for r in range(1, n_res + 1)]
        pkt_keys = [k for k in all_keys if k[0] in set(pocket_res)]

        core_drift = round(compute_rmsd_dict(orig_atoms, relaxed_atoms, core_ca_keys), 4)
        ca_drift = round(compute_rmsd_dict(orig_atoms, relaxed_atoms, all_ca_keys), 4)
        hvy_drift = round(compute_rmsd_dict(orig_atoms, relaxed_atoms, all_keys), 4)
        pkt_drift = round(compute_rmsd_dict(orig_atoms, relaxed_atoms, pkt_keys), 4)

        pre_pkt_3ip0 = round(compute_symmetry_aware_pocket_rmsd(holo_ref, orig_atoms, pocket_res), 4)
        post_pkt_3ip0 = round(compute_symmetry_aware_pocket_rmsd(holo_ref, relaxed_atoms, pocket_res), 4)
        delta_pkt = round(post_pkt_3ip0 - pre_pkt_3ip0, 4)

        mok, merr = verify_meeko_strict(dst_pdb, meeko_exe)
        dt = round(time.perf_counter() - t0, 2)

        report_rows.append(
            {
                "docking_id": did,
                "model_id": mid,
                "source_frame_id": src_fid,
                "relaxed": True,
                "forcefield": "amber14-all+gbn2",
                "restraint_k_kcal_mol_a2": args.stiffness,
                "pre_min_cn": pre["min_cn"],
                "pre_max_cn": pre["max_cn"],
                "pre_n_cn_lt10": pre["n_cn_lt10"],
                "pre_min_nb_dist": pre["min_nb_dist"],
                "pre_n_nb_lt15": pre["n_nb_lt15"],
                "pre_n_nb_lt20": pre["n_nb_lt20"],
                "pre_n_spurious_cov": pre["n_spurious_cov"],
                "pre_d_chiral": pre["d_chiral"],
                "pre_cis_nonpro": pre["cis_nonpro"],
                "pre_pocket_rmsd_3ip0": pre_pkt_3ip0,
                "pre_energy_kcal": round(e0, 1),
                "post_min_cn": post["min_cn"],
                "post_max_cn": post["max_cn"],
                "post_n_cn_lt10": post["n_cn_lt10"],
                "post_min_nb_dist": post["min_nb_dist"],
                "post_n_nb_lt15": post["n_nb_lt15"],
                "post_n_nb_lt20": post["n_nb_lt20"],
                "post_n_spurious_cov": post["n_spurious_cov"],
                "post_d_chiral": post["d_chiral"],
                "post_cis_nonpro": post["cis_nonpro"],
                "post_pocket_rmsd_3ip0": post_pkt_3ip0,
                "post_energy_kcal": round(e1, 1),
                "core_ca_rmsd_drift": core_drift,
                "global_ca_rmsd_drift": ca_drift,
                "all_heavy_rmsd_drift": hvy_drift,
                "pocket_heavy_rmsd_drift": pkt_drift,
                "delta_pocket_rmsd_3ip0": delta_pkt,
                "chirality_fallback": used_fb,
                "meeko_ok": mok,
                "meeko_error": merr,
                "runtime_seconds": dt,
            }
        )
        print(
            f"[{idx:2d}/{len(targets)}] {did:40s} {dt:4.1f}s | "
            f"CN:{pre['min_cn']:.3f}->{post['min_cn']:.3f} NB:{pre['min_nb_dist']:.3f}->{post['min_nb_dist']:.3f} "
            f"sp:{pre['n_spurious_cov']:2d}->{post['n_spurious_cov']:1d} "
            f"Dchi:{post['d_chiral']} dCA:{ca_drift:.3f} dPkt:{pkt_drift:.3f} meeko={mok}"
        )

    if not subset_mode or args.report_csv is not None:
        report_path.parent.mkdir(parents=True, exist_ok=True)
        fieldnames = list(report_rows[0].keys())
        with report_path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(report_rows)
        print(f"[ok] Saved relaxation audit report ({len(report_rows)} rows) -> {report_path}")

    tot_s = time.perf_counter() - t_all
    n_rel = sum(1 for r in report_rows if r["relaxed"])
    n_sp0 = sum(1 for r in report_rows if r["post_n_spurious_cov"] == 0)
    n_dchi0 = sum(1 for r in report_rows if r["post_d_chiral"] == 0)
    n_meeko = sum(1 for r in report_rows if r["meeko_ok"] == "True")
    print(
        f"[done] Relaxed {n_rel} receptors (+{len(report_rows)-n_rel} controls) in {tot_s:.1f}s | "
        f"spurious=0: {n_sp0}/{len(report_rows)} | D-chiral=0: {n_dchi0}/{len(report_rows)} | "
        f"strict Meeko OK: {n_meeko}/{len(report_rows)}"
    )


if __name__ == "__main__":
    main()
