"""Shared structure I/O, alignment, RMSD, and configuration utilities.

Designed for Biotite >= 1.0 (tested on Biotite 2.0.0) + NumPy.
All coordinate operations operate strictly on protein heavy atoms unless noted.
"""

from __future__ import annotations

import io
import json
import warnings
from pathlib import Path
from typing import Any, Iterable

import biotite.structure as struc
import biotite.structure.io.pdb as pdb
import biotite.structure.io.pdbx as pdbx
import numpy as np
import yaml

AA3_TO_1: dict[str, str] = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "MSE": "M",
}

BACKBONE_ATOMS = ("N", "CA", "C", "O")

# Chemically equivalent terminal/ring sidechain atom swap pairs for symmetry-aware RMSD
SYMMETRIC_SIDECHAIN_SWAPS: dict[str, list[tuple[tuple[str, str], ...]]] = {
    "ASP": [(("OD1", "OD2"),)],
    "GLU": [(("OE1", "OE2"),)],
    "VAL": [(("CG1", "CG2"),)],
    "LEU": [(("CD1", "CD2"),)],
    "ARG": [(("NH1", "NH2"),)],
    "PHE": [(("CD1", "CD2"), ("CE1", "CE2"))],
    "TYR": [(("CD1", "CD2"), ("CE1", "CE2"))],
}


def sidechain_permutations(atoms: struc.AtomArray) -> Iterable[tuple[list[int], list[int]]]:
    """Yield atom indices before/after each independent swap. Ring pairs move together."""
    for r in np.unique(atoms.res_id):
        idx = np.flatnonzero(atoms.res_id == r)
        groups = SYMMETRIC_SIDECHAIN_SWAPS.get(str(atoms.res_name[idx[0]]), ())
        for group in groups:
            by_name = {str(atoms.atom_name[i]): int(i) for i in idx}
            if all(a in by_name and b in by_name for a, b in group):
                original = [by_name[name] for pair in group for name in pair]
                swapped = [by_name[name] for pair in group for name in reversed(pair)]
                yield original, swapped


def compute_symmetry_aware_rmsd(
    ref_atoms: struc.AtomArray,
    mob_atoms: struc.AtomArray,
) -> float:
    """Compute direct (unfitted) RMSD allowing chemically equivalent sidechain atom swaps.

    Assumes ref_atoms and mob_atoms are already matched 1-to-1 by (res_id, atom_name)
    and aligned in the same coordinate frame.
    """
    n_atoms = len(ref_atoms)
    if n_atoms == 0:
        return float("nan")
    ref_xyz = ref_atoms.coord.astype(np.float64)
    mob_xyz = mob_atoms.coord.astype(np.float64)
    sq_dist_sum = float(np.sum((ref_xyz - mob_xyz) ** 2))

    for orig, swap in sidechain_permutations(ref_atoms):
        orig_sq = np.sum((ref_xyz[orig] - mob_xyz[orig]) ** 2)
        swap_sq = np.sum((ref_xyz[orig] - mob_xyz[swap]) ** 2)
        sq_dist_sum += min(0.0, swap_sq - orig_sq)

    return float(np.sqrt(max(sq_dist_sum, 0.0) / n_atoms))


def get_repo_root() -> Path:
    """Return the repository root directory (parent of scripts/utils/)."""
    return Path(__file__).resolve().parent.parent.parent


def load_config(config_path: str | Path | None = None) -> dict[str, Any]:
    """Load project_config.yaml and attach resolved repo root."""
    root = get_repo_root()
    cfg_path = Path(config_path) if config_path else root / "configs" / "project_config.yaml"
    if not cfg_path.is_absolute():
        cfg_path = root / cfg_path
    with cfg_path.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    cfg["_repo_root"] = str(root)
    cfg["_config_path"] = str(cfg_path)
    return cfg


def resolve_path(cfg: dict[str, Any], rel_or_abs: str | Path) -> Path:
    """Resolve a path relative to repository root if not absolute."""
    p = Path(rel_or_abs)
    if p.is_absolute():
        return p
    return Path(cfg["_repo_root"]) / p


def load_fasta_sequence(fasta_path: str | Path) -> str:
    """Read the first sequence from a FASTA file."""
    seq_parts: list[str] = []
    with Path(fasta_path).open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(">"):
                if seq_parts and line.startswith(">"):
                    break
                continue
            seq_parts.append(line)
    return "".join(seq_parts)


def get_rigid_core_residues(cfg: dict[str, Any]) -> list[int]:
    """Return sorted 1-based residue IDs belonging to the rigid core."""
    n_res = int(cfg["project"]["expected_length"])
    sdef = cfg["structure_definitions"]
    excl = set(sdef["loop1_residues"] + sdef["loop2_residues"] + sdef["loop3_residues"])
    return sorted(set(range(1, n_res + 1)) - excl)


def get_pocket_motif_residues(cfg: dict[str, Any]) -> list[int]:
    """Return sorted 1-based residue IDs belonging to the primary HHS pocket motif."""
    return sorted(int(r) for r in cfg["structure_definitions"]["pocket_motif_residues"])


def get_extended_pocket_residues(cfg: dict[str, Any]) -> list[int]:
    """Return sorted union of Pocket Motif + Loop 2 + Loop 3 residues."""
    sdef = cfg["structure_definitions"]
    union_res = (
        set(int(r) for r in sdef["pocket_motif_residues"])
        | set(int(r) for r in sdef["loop2_residues"])
        | set(int(r) for r in sdef["loop3_residues"])
    )
    return sorted(union_res)


def load_structure_pdb(
    pdb_path: str | Path,
    altloc: str = "occupancy",
) -> struc.AtomArray:
    """Load one PDB frame with b_factor and occupancy fields."""
    pdb_file = pdb.PDBFile.read(str(pdb_path))
    n_models = pdb_file.get_model_count()
    if n_models != 1:
        raise ValueError(f"expected_single_model(found_{n_models})")
    return pdb_file.get_structure(
        model=1,
        altloc=altloc,
        extra_fields=["b_factor", "occupancy"],
    )


def load_structure_cif(
    cif_source: str | Path | io.TextIOBase,
    altloc: str = "occupancy",
    model: int | None = None,
    use_author_fields: bool = True,
) -> struc.AtomArray:
    """Load one mmCIF frame with b_factor and occupancy fields.

    Parameters
    ----------
    cif_source : str, Path, or io.TextIOBase
        Path to a `.cif` file or a text stream (e.g. `io.StringIO`).
    altloc : {"first", "occupancy", "all"}, optional
        Alternate location selection policy (default: `"occupancy"`).
    model : int or None, optional
        1-based model index to extract. When `None` (default), enforces a
        single-model file to match `load_structure_pdb`.
    use_author_fields : bool, optional
        Prefer author residue/chain numbering (`auth_seq_id`, `auth_asym_id`)
        when present (default: `True`).
    """
    source: Any = str(cif_source) if isinstance(cif_source, Path) else cif_source
    cif_file = pdbx.CIFFile.read(source)
    n_models = pdbx.get_model_count(cif_file)
    if model is None:
        if n_models != 1:
            raise ValueError(f"expected_single_model(found_{n_models})")
        target_model = 1
    else:
        if model < 1 or model > n_models:
            raise ValueError(f"model_index_out_of_range(requested_{model},found_{n_models})")
        target_model = model

    with warnings.catch_warnings():
        # AlphaFold3 mmCIFs provide label_comp_id/label_atom_id alongside auth_seq_id/auth_asym_id
        warnings.filterwarnings(
            "ignore",
            message=r"Attribute 'auth_(comp|atom)_id' not found within 'atom_site' category.*",
            category=UserWarning,
        )
        atoms = pdbx.get_structure(
            cif_file,
            model=target_model,
            altloc=altloc,
            extra_fields=["b_factor", "occupancy"],
            use_author_fields=use_author_fields,
        )
    if isinstance(atoms, struc.AtomArrayStack):
        atoms = atoms[0]
    return atoms


def filter_protein_heavy(
    atom_array: struc.AtomArray,
    chain_id: str | None = None,
    canonical_sort: bool = True,
) -> struc.AtomArray:
    """Filter an AtomArray to amino-acid heavy atoms (excluding H/D and OXT)."""
    mask = struc.filter_amino_acids(atom_array)
    # Exclude hydrogens/deuterium and C-terminal OXT if inconsistently present
    elem = np.char.upper(atom_array.element.astype(str))
    aname = np.char.strip(atom_array.atom_name.astype(str))
    is_h = (elem == "H") | (elem == "D") | ((elem == "") & np.char.startswith(aname, "H"))
    mask = mask & (~is_h) & (aname != "OXT")
    if chain_id is not None:
        chains = set(str(c) for c in np.unique(atom_array.chain_id[mask]))
        if chain_id in chains:
            mask = mask & (atom_array.chain_id == chain_id)
        elif len(chains) == 1:
            # Allow single-chain predicted PDBs with blank or alternate chain ID
            pass
        else:
            mask = mask & (atom_array.chain_id == chain_id)
    out = atom_array[mask].copy()
    # Normalize blank chain IDs to requested chain_id when saving/comparing
    if chain_id is not None and len(out) > 0:
        out.chain_id[:] = chain_id
    if canonical_sort and len(out) > 0:
        order = np.lexsort((out.atom_name, out.res_id))
        out = out[order]
    return out


def extract_sequence_from_atoms(prot_atoms: struc.AtomArray) -> tuple[str, list[int]]:
    """Extract 1-letter amino acid sequence and sorted unique residue IDs."""
    ca = prot_atoms[prot_atoms.atom_name == "CA"]
    if len(ca) == 0:
        return "", []
    order = np.argsort(ca.res_id)
    ca = ca[order]
    res_ids = [int(r) for r in ca.res_id]
    seq = "".join(AA3_TO_1.get(str(rn).strip().upper(), "X") for rn in ca.res_name)
    return seq, res_ids


def superpose_compat(
    fixed: struc.AtomArray | np.ndarray,
    mobile: struc.AtomArray | np.ndarray,
    atom_mask: np.ndarray | None = None,
) -> tuple[struc.AtomArray | np.ndarray, Any]:
    """Biotite 1.x and 2.x compatible wrapper around biotite.structure.superimpose."""
    res = struc.superimpose(fixed, mobile, atom_mask=atom_mask)
    if isinstance(res, tuple):
        fitted, transform = res
        return fitted, transform
    transform = res
    fitted = transform.apply(mobile)
    return fitted, transform


def match_common_atoms(
    ref_atoms: struc.AtomArray,
    mob_atoms: struc.AtomArray,
) -> tuple[struc.AtomArray, struc.AtomArray]:
    """Return identically ordered AtomArrays containing only shared (res_id, atom_name) pairs."""
    ref_keys = [(int(r), str(a).strip()) for r, a in zip(ref_atoms.res_id, ref_atoms.atom_name)]
    mob_map: dict[tuple[int, str], int] = {}
    for idx, (r, a) in enumerate(zip(mob_atoms.res_id, mob_atoms.atom_name)):
        key = (int(r), str(a).strip())
        if key not in mob_map:
            mob_map[key] = idx

    ref_idx: list[int] = []
    mob_idx: list[int] = []
    for i, key in enumerate(ref_keys):
        j = mob_map.get(key)
        if j is not None:
            ref_idx.append(i)
            mob_idx.append(j)
    return ref_atoms[ref_idx], mob_atoms[mob_idx]


def compute_rmsd_coords(coords_a: np.ndarray, coords_b: np.ndarray) -> float:
    """Compute direct (unfitted) RMSD in Angstroms between two (N, 3) coordinate arrays."""
    diff = np.asarray(coords_a, dtype=np.float64) - np.asarray(coords_b, dtype=np.float64)
    if diff.shape[0] == 0:
        return float("nan")
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def compute_superposed_rmsd(
    fixed_atoms: struc.AtomArray,
    mobile_atoms: struc.AtomArray,
    atom_mask: np.ndarray | None = None,
) -> float:
    """Superpose mobile_atoms onto fixed_atoms (optionally on atom_mask) and return RMSD."""
    if atom_mask is not None:
        fixed_sub = fixed_atoms[atom_mask]
        mobile_sub = mobile_atoms[atom_mask]
    else:
        fixed_sub = fixed_atoms
        mobile_sub = mobile_atoms
    if len(fixed_sub) == 0 or len(mobile_sub) == 0:
        return float("nan")
    fitted, _ = superpose_compat(fixed_sub, mobile_sub)
    return compute_rmsd_coords(fixed_sub.coord, fitted.coord)


def align_by_residues(
    fixed_atoms: struc.AtomArray,
    mobile_atoms: struc.AtomArray,
    align_res_ids: Iterable[int],
    atom_names: Iterable[str] = ("CA",),
) -> tuple[struc.AtomArray, Any, float]:
    """Align mobile_atoms onto fixed_atoms using specified residues and atom names.

    Returns (aligned_mobile_full, transform, alignment_subset_rmsd).
    """
    ref_m, mob_m = match_common_atoms(fixed_atoms, mobile_atoms)
    res_arr = np.array(list(align_res_ids), dtype=int)
    aname_arr = np.array(list(atom_names), dtype=str)
    mask = np.isin(ref_m.res_id, res_arr) & np.isin(ref_m.atom_name, aname_arr)
    if int(np.sum(mask)) < 3:
        raise ValueError(f"Too few matched atoms ({int(np.sum(mask))}) for alignment.")
    fitted_sub, transform = superpose_compat(ref_m[mask], mob_m[mask])
    align_rmsd = compute_rmsd_coords(ref_m[mask].coord, fitted_sub.coord)
    aligned_full = transform.apply(mobile_atoms)
    return aligned_full, transform, align_rmsd


def compute_radius_of_gyration(coords: np.ndarray) -> float:
    """Compute unweighted geometric Radius of Gyration (Rg) in Angstroms."""
    c = np.asarray(coords, dtype=np.float64)
    if len(c) == 0:
        return float("nan")
    center = c.mean(axis=0, keepdims=True)
    return float(np.sqrt(np.mean(np.sum((c - center) ** 2, axis=1))))


def write_clean_pdb(atom_array: struc.AtomArray, output_path: str | Path) -> None:
    """Write a Biotite AtomArray cleanly to a PDB file."""
    out_path = Path(output_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    pdb_file = pdb.PDBFile()
    # Ensure PDB-safe occupancy and b_factor defaults if missing
    arr = atom_array.copy()
    if "occupancy" not in arr.get_annotation_categories():
        arr.set_annotation("occupancy", np.ones(len(arr), dtype=np.float32))
    if "b_factor" not in arr.get_annotation_categories():
        arr.set_annotation("b_factor", np.zeros(len(arr), dtype=np.float32))
    pdb_file.set_structure(arr)
    pdb_file.write(str(out_path))


def load_json(path: str | Path) -> dict[str, Any]:
    with Path(path).open("r", encoding="utf-8") as fh:
        return json.load(fh)


def save_json(data: Any, path: str | Path) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=2, ensure_ascii=False)


def list_model_pdbs(model_dir: Path) -> list[Path]:
    """Return sorted list of .pdb files in a model directory (excluding hidden files)."""
    if not model_dir.exists():
        return []
    return sorted(
        p for p in model_dir.glob("*.pdb")
        if p.is_file() and not p.name.startswith(".")
    )
