#!/usr/bin/env python3
"""Stage 2/3 Step 1: Validate raw model ensemble PDBs against HPPK baseline.

Checks per PDB frame:
  - Readable PDB structure with valid coordinates (no NaN/Inf)
  - Sequence matches data/raw/HPPK.fasta (158 aa)
  - Residue numbering matches 1..158 continuously
  - All 1266 standard heavy atoms present exactly once (catches missing CG2ALL)
  - Backbone continuity (C(i)-N(i+1) peptide bond <= 2.0 A, CA(i)-CA(i+1) <= 4.5 A)
  - Extracts mean pLDDT if B-factor column holds non-constant confidence scores

Outputs:
  - results/tables/validation_report.csv or results/preview/tables/validation_report.csv
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from utils.utils_structure import (
    extract_sequence_from_atoms,
    filter_protein_heavy,
    list_model_pdbs,
    load_config,
    load_fasta_sequence,
    load_structure_pdb,
    resolve_path,
)


def extract_plddt(prot_atoms: Any) -> tuple[float, float]:
    """Return (mean_bfactor, mean_plddt). mean_plddt is NaN if B-factors are constant 0/1."""
    if "b_factor" not in prot_atoms.get_annotation_categories():
        return float("nan"), float("nan")
    ca = prot_atoms[prot_atoms.atom_name == "CA"]
    bf = np.asarray(ca.b_factor if len(ca) > 0 else prot_atoms.b_factor, dtype=np.float64)
    if len(bf) == 0 or not np.all(np.isfinite(bf)):
        return float("nan"), float("nan")
    mean_bf = float(np.mean(bf))
    std_bf = float(np.std(bf))
    # Models without confidence output often write 0.0 or 1.0 uniformly
    if std_bf < 1e-6 and (abs(mean_bf) < 1e-6 or abs(mean_bf - 1.0) < 1e-6):
        return mean_bf, float("nan")
    # Convert 0-1 confidence scale to 0-100 pLDDT if clearly fractional
    if float(np.min(bf)) >= 0.0 and float(np.max(bf)) <= 1.0:
        return mean_bf, mean_bf * 100.0
    if float(np.min(bf)) >= 0.0 and float(np.max(bf)) <= 100.0:
        return mean_bf, mean_bf
    return mean_bf, float("nan")


def validate_single_pdb(
    pdb_path: Path,
    model_id: str,
    ref_seq: str,
    ref_atom_keys: set[tuple[int, str]],
    max_cn: float,
    max_caca: float,
    require_all_heavy: bool,
    ligand_resname: str,
    altloc_policy: str,
) -> dict[str, Any]:
    frame_id = pdb_path.stem
    issues: list[str] = []
    try:
        raw = load_structure_pdb(pdb_path, altloc=altloc_policy)
        # Check the whole frame before normalizing a single chain to A downstream.
        prot = filter_protein_heavy(raw, chain_id=None, canonical_sort=True)
    except Exception as exc:
        return {
            "model_id": model_id,
            "frame_id": frame_id,
            "is_valid": False,
            "n_residues": 0,
            "n_heavy_atoms": 0,
            "matched_ref_heavy_atoms": 0,
            "missing_ref_heavy_atoms": len(ref_atom_keys),
            "is_all_atom": False,
            "seq_match": False,
            "numbering_match": False,
            "n_chain_breaks_cn": -1,
            "max_cn_dist": float("nan"),
            "max_caca_dist": float("nan"),
            "mean_bfactor": float("nan"),
            "mean_plddt": float("nan"),
            "issues": f"parse_error:{exc}",
        }

    if not re.fullmatch(rf"{re.escape(model_id)}_frame_(?!0000)[0-9]{{4}}", frame_id):
        issues.append("invalid_frame_name")
    if np.any(raw.res_name == ligand_resname):
        issues.append(f"unexpected_ligand({ligand_resname})")
    if len(prot) == 0:
        issues.append("no_protein_atoms")
    elif len(np.unique(prot.chain_id)) != 1:
        issues.append("multiple_protein_chains")
    if np.any(prot.ins_code != ""):
        issues.append("insertion_code")

    if not np.all(np.isfinite(prot.coord)):
        issues.append("non_finite_coordinates")

    seq, res_ids = extract_sequence_from_atoms(prot)
    n_res = len(res_ids)
    expected_res_ids = list(range(1, len(ref_seq) + 1))

    seq_match = seq == ref_seq
    numbering_match = res_ids == expected_res_ids
    if not seq_match:
        if len(seq) != len(ref_seq):
            issues.append(f"length_mismatch({len(seq)}!= {len(ref_seq)})")
        else:
            diffs = sum(a != b for a, b in zip(seq, ref_seq))
            issues.append(f"sequence_mismatch({diffs}_res)")
    if not numbering_match:
        if res_ids and res_ids[0] == 0 and len(res_ids) == len(ref_seq):
            issues.append("zero_based_residue_numbering")
        elif res_ids:
            issues.append(f"numbering_mismatch({res_ids[0]}..{res_ids[-1]})")
        else:
            issues.append("missing_ca_atoms")

    mob_keys = {(int(r), str(a).strip()) for r, a in zip(prot.res_id, prot.atom_name)}
    matched_keys = ref_atom_keys & mob_keys
    missing_count = len(ref_atom_keys - mob_keys)
    if len(mob_keys) != len(prot):
        issues.append("duplicate_heavy_atom")
    if mob_keys - ref_atom_keys:
        issues.append(f"unexpected_heavy_atoms({len(mob_keys - ref_atom_keys)})")
    is_all_atom = mob_keys == ref_atom_keys and len(prot) == len(ref_atom_keys)
    if missing_count and require_all_heavy:
        if len(prot) <= len(ref_seq) + 5:
            issues.append(f"ca_only_or_coarse_grained(missing_{missing_count}_heavy_atoms_need_CG2ALL)")
        elif len(prot) <= len(ref_seq) * 5:
            issues.append(f"backbone_only_missing_sidechains(missing_{missing_count}_heavy_atoms)")
        else:
            issues.append(f"missing_heavy_atoms({missing_count})")

    # Backbone continuity checks
    cn_dists: list[float] = []
    caca_dists: list[float] = []
    c_map = {
        int(r): xyz
        for r, xyz in zip(
            prot[prot.atom_name == "C"].res_id,
            prot[prot.atom_name == "C"].coord,
        )
    }
    n_map = {
        int(r): xyz
        for r, xyz in zip(
            prot[prot.atom_name == "N"].res_id,
            prot[prot.atom_name == "N"].coord,
        )
    }
    ca_map = {
        int(r): xyz
        for r, xyz in zip(
            prot[prot.atom_name == "CA"].res_id,
            prot[prot.atom_name == "CA"].coord,
        )
    }
    for r in range(1, len(ref_seq)):
        if r in c_map and (r + 1) in n_map:
            cn_dists.append(float(np.linalg.norm(c_map[r] - n_map[r + 1])))
        if r in ca_map and (r + 1) in ca_map:
            caca_dists.append(float(np.linalg.norm(ca_map[r] - ca_map[r + 1])))

    n_breaks_cn = int(sum(d > max_cn for d in cn_dists))
    max_cn_val = float(max(cn_dists)) if cn_dists else float("nan")
    max_caca_val = float(max(caca_dists)) if caca_dists else float("nan")
    if n_breaks_cn > 0:
        issues.append(f"chain_break_cn({n_breaks_cn},max={max_cn_val:.2f}A)")
    if np.isfinite(max_caca_val) and max_caca_val > max_caca:
        issues.append(f"ca_gap(max={max_caca_val:.2f}A)")

    mean_bf, mean_plddt = extract_plddt(prot)

    return {
        "model_id": model_id,
        "frame_id": frame_id,
        "is_valid": not issues,
        "n_residues": n_res,
        "n_heavy_atoms": int(len(prot)),
        "matched_ref_heavy_atoms": int(len(matched_keys)),
        "missing_ref_heavy_atoms": int(missing_count),
        "is_all_atom": bool(is_all_atom),
        "seq_match": bool(seq_match),
        "numbering_match": bool(numbering_match),
        "n_chain_breaks_cn": n_breaks_cn,
        "max_cn_dist": round(max_cn_val, 3) if np.isfinite(max_cn_val) else float("nan"),
        "max_caca_dist": round(max_caca_val, 3) if np.isfinite(max_caca_val) else float("nan"),
        "mean_bfactor": round(mean_bf, 3) if np.isfinite(mean_bf) else float("nan"),
        "mean_plddt": round(mean_plddt, 3) if np.isfinite(mean_plddt) else float("nan"),
        "issues": ";".join(issues),
    }


def run_validation(
    cfg: dict[str, Any],
    models: list[str] | None = None,
    ensembles_dir: Path | None = None,
    output_csv: Path | None = None,
) -> pd.DataFrame:
    paths = cfg["paths"]
    val_cfg = cfg["validation"]
    chain_id = cfg["project"]["chain_id"]

    ref_seq = load_fasta_sequence(resolve_path(cfg, paths["fasta_file"]))
    ref_holo = filter_protein_heavy(
        load_structure_pdb(resolve_path(cfg, paths["holo_clean_pdb"]), altloc="occupancy"),
        chain_id=chain_id,
        canonical_sort=True,
    )
    ref_atom_keys = {(int(r), str(a).strip()) for r, a in zip(ref_holo.res_id, ref_holo.atom_name)}

    ens_root = ensembles_dir if ensembles_dir else resolve_path(cfg, paths["ensembles_dir"])
    out_path = output_csv if output_csv else resolve_path(cfg, paths["tables_dir"]) / "validation_report.csv"

    known_ids = [m["id"] for m in cfg["models"]]
    model_ids = list(dict.fromkeys(models)) if models else known_ids
    unknown = set(model_ids) - set(known_ids)
    if unknown:
        raise ValueError(f"Unknown model IDs: {sorted(unknown)}. Choose from {known_ids}")
    rows: list[dict[str, Any]] = []

    root = Path(cfg["_repo_root"])
    for mid in model_ids:
        mdir = ens_root / mid
        pdbs = list_model_pdbs(mdir)
        if not pdbs:
            print(f"[validate] {mid:12s}: 0 PDB files found in {mdir}")
            continue
        valid_cnt = 0
        for p in pdbs:
            rec = validate_single_pdb(
                pdb_path=p,
                model_id=mid,
                ref_seq=ref_seq,
                ref_atom_keys=ref_atom_keys,
                max_cn=float(val_cfg["max_peptide_bond_cn_angstrom"]),
                max_caca=float(val_cfg["max_ca_ca_angstrom"]),
                require_all_heavy=bool(val_cfg["require_all_heavy_atoms"]),
                ligand_resname=cfg["project"]["ligand_resname"],
                altloc_policy=cfg["structure_definitions"]["altloc_policy"],
            )
            recorded_path = p.absolute()
            if recorded_path.is_relative_to(root):
                recorded_path = recorded_path.relative_to(root)
            rec["pdb_path"] = recorded_path.as_posix()
            if rec["is_valid"]:
                valid_cnt += 1
            rows.append(rec)
        print(f"[validate] {mid:12s}: {valid_cnt}/{len(pdbs)} valid all-atom structures")

    cols = [
        "model_id",
        "frame_id",
        "pdb_path",
        "is_valid",
        "n_residues",
        "n_heavy_atoms",
        "matched_ref_heavy_atoms",
        "missing_ref_heavy_atoms",
        "is_all_atom",
        "seq_match",
        "numbering_match",
        "n_chain_breaks_cn",
        "max_cn_dist",
        "max_caca_dist",
        "mean_bfactor",
        "mean_plddt",
        "issues",
    ]
    df = pd.DataFrame(rows, columns=cols)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)
    print(f"[ok] Saved validation report ({len(df)} rows) -> {out_path}")
    return df


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate HPPK model ensemble PDBs.")
    parser.add_argument("--config", type=str, default=None, help="Path to project_config.yaml")
    parser.add_argument("--models", nargs="+", default=None, help="Subset of model IDs to validate")
    parser.add_argument("--ensembles-dir", type=str, default=None, help="Override data/ensembles directory")
    parser.add_argument("--output", type=str, default=None, help="Override output CSV path")
    args = parser.parse_args()

    cfg = load_config(args.config)
    out = Path(args.output) if args.output else None
    if out is None and (args.models or args.ensembles_dir):
        out = resolve_path(cfg, cfg["paths"]["results_dir"]) / "preview/tables/validation_report.csv"
    run_validation(
        cfg=cfg,
        models=args.models,
        ensembles_dir=Path(args.ensembles_dir) if args.ensembles_dir else None,
        output_csv=out,
    )


if __name__ == "__main__":
    main()
