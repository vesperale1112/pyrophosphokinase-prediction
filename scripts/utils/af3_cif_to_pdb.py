#!/usr/bin/env python3
"""Batch-convert AlphaFold3 mmCIF outputs or AlphaFold Server .zip exports to PDB.

Delegates fundamental mmCIF reading and PDB writing to `utils_structure.py`
(`load_structure_cif`, `filter_protein_heavy`, `write_clean_pdb`), and handles
AlphaFold3-specific zip unpacking, template filtering, sequential frame naming,
and confidence manifest generation.

Examples:
  # Batch-convert AlphaFold Server zip exports to alphafold3_frame_0001.pdb..0025.pdb
  python scripts/utils/af3_cif_to_pdb.py data/ensembles/alphafold3/raw_server_zips \
      --output-dir data/ensembles/alphafold3 --prefix alphafold3_frame_ \
      --manifest data/ensembles/alphafold3/source_manifest.csv

  # Convert a single .cif file
  python scripts/utils/af3_cif_to_pdb.py model_0.cif -o alphafold3_frame_0001.pdb
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import zipfile
from pathlib import Path
from typing import Any

import numpy as np

try:
    from .utils_structure import filter_protein_heavy, load_structure_cif, write_clean_pdb
except ImportError:
    from utils_structure import filter_protein_heavy, load_structure_cif, write_clean_pdb

AF3_MODEL_CIF_RE = re.compile(r"(?:^|/)([^/]+)_model_(\d+)\.cif$")
NATURAL_SPLIT_RE = re.compile(r"(\d+)")


def natural_sort_key(text: str) -> list[int | str]:
    """Sort strings with embedded integers in natural numeric order."""
    return [int(tok) if tok.isdigit() else tok.lower() for tok in NATURAL_SPLIT_RE.split(text)]


def collect_sources(inputs: list[Path]) -> list[dict[str, Any]]:
    """Collect ordered AF3 mmCIF sources from .zip exports, .cif files, or directories."""
    expanded: list[Path] = []
    for inp in inputs:
        if inp.is_dir():
            zips = sorted(inp.glob("*.zip"), key=lambda p: natural_sort_key(p.name))
            cifs = sorted(inp.glob("*.cif"), key=lambda p: natural_sort_key(p.name))
            expanded.extend(zips if zips else cifs)
        else:
            expanded.append(inp)

    sources: list[dict[str, Any]] = []
    for path in sorted(expanded, key=lambda p: natural_sort_key(p.name)):
        if not path.exists():
            raise FileNotFoundError(f"Input path does not exist: {path}")

        if path.suffix.lower() == ".zip":
            with zipfile.ZipFile(path, "r") as zf:
                names = zf.namelist()
                job_name: str | None = None
                seed: int | None = None
                req_names = [n for n in names if n.endswith("_job_request.json")]
                if req_names:
                    req_data = json.loads(zf.read(req_names[0]).decode("utf-8"))
                    first_req = req_data[0] if isinstance(req_data, list) else req_data
                    job_name = first_req.get("name")
                    seeds = first_req.get("modelSeeds") or []
                    if seeds:
                        seed = int(seeds[0])

                model_entries: list[tuple[int, str, str]] = []
                for name in names:
                    # Skip template hits under templates/
                    if name.startswith("templates/") or "/templates/" in name:
                        continue
                    match = AF3_MODEL_CIF_RE.search(name)
                    if match:
                        model_entries.append((int(match.group(2)), match.group(1), name))
                model_entries.sort(key=lambda item: item[0])

                for model_idx, stem_prefix, member in model_entries:
                    sc_member = f"{stem_prefix}_summary_confidences_{model_idx}.json"
                    sc_data = (
                        json.loads(zf.read(sc_member).decode("utf-8"))
                        if sc_member in names
                        else {}
                    )
                    sources.append(
                        {
                            "kind": "zip",
                            "archive": path,
                            "member": member,
                            "job_name": job_name or path.stem,
                            "seed": seed,
                            "model_index": model_idx,
                            "ranking_score": sc_data.get("ranking_score"),
                            "ptm": sc_data.get("ptm"),
                            "fraction_disordered": sc_data.get("fraction_disordered"),
                            "has_clash": sc_data.get("has_clash"),
                        }
                    )
        elif path.suffix.lower() == ".cif":
            sources.append(
                {
                    "kind": "cif",
                    "path": path,
                    "job_name": path.stem,
                    "seed": None,
                    "model_index": None,
                    "ranking_score": None,
                    "ptm": None,
                    "fraction_disordered": None,
                    "has_clash": None,
                }
            )
        else:
            raise ValueError(f"Unsupported input type (expected .zip, .cif, or directory): {path}")

    return sources


def load_source_atoms(src: dict[str, Any], model: int | None = None) -> Any:
    """Load an AtomArray from a collected .zip member or .cif file via `load_structure_cif`."""
    if src["kind"] == "zip":
        with zipfile.ZipFile(src["archive"], "r") as zf:
            cif_text = zf.read(src["member"]).decode("utf-8")
        return load_structure_cif(io.StringIO(cif_text), altloc="occupancy", model=model)
    return load_structure_cif(src["path"], altloc="occupancy", model=model)


def compute_plddt_stats(atoms: Any) -> tuple[float, float]:
    """Compute (mean_ca_plddt, mean_atom_plddt) from AtomArray b_factor annotations."""
    if "b_factor" not in atoms.get_annotation_categories() or len(atoms) == 0:
        return float("nan"), float("nan")
    all_bf = np.asarray(atoms.b_factor, dtype=np.float64)
    ca = atoms[atoms.atom_name == "CA"]
    ca_bf = np.asarray(ca.b_factor, dtype=np.float64) if len(ca) > 0 else np.array([], dtype=np.float64)
    mean_ca = float(np.mean(ca_bf)) if len(ca_bf) > 0 else float("nan")
    mean_all = float(np.mean(all_bf)) if len(all_bf) > 0 else float("nan")
    return mean_ca, mean_all


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Convert AlphaFold3 .cif files or AlphaFold Server .zip archives into standard PDB files."
    )
    parser.add_argument(
        "inputs",
        nargs="+",
        type=Path,
        help="Input AlphaFold Server .zip archive(s), .cif file(s), or directory containing them.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Output .pdb path (single-structure mode only).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="Output directory for batch conversion.",
    )
    parser.add_argument(
        "--prefix",
        type=str,
        default=None,
        help="Sequential filename prefix (e.g. 'alphafold3_frame_' -> alphafold3_frame_0001.pdb).",
    )
    parser.add_argument(
        "--start-index",
        type=int,
        default=1,
        help="Starting index when --prefix is used (default: 1).",
    )
    parser.add_argument(
        "--digits",
        type=int,
        default=4,
        help="Zero-padding width when --prefix is used (default: 4).",
    )
    parser.add_argument(
        "--chain-id",
        type=str,
        default="A",
        help="Chain ID to assign in output PDB (default: A; pass '' to preserve original chain ID).",
    )
    parser.add_argument(
        "--model",
        type=int,
        default=None,
        help="Optional 1-based model index for multi-model CIFs (default: enforce single-model).",
    )
    parser.add_argument(
        "--heavy-only",
        action="store_true",
        help="Filter to canonical protein heavy atoms (drops H/D and OXT via filter_protein_heavy).",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help="Optional CSV path to save frame-to-source mapping and AF3 confidence metadata.",
    )
    args = parser.parse_args()

    sources = collect_sources(args.inputs)
    if not sources:
        raise SystemExit("No AlphaFold3 model .cif structures found in the provided inputs.")

    if args.output is not None and len(sources) != 1:
        raise SystemExit("--output only supports a single input structure; use --output-dir for batch mode.")
    if args.output is None and args.output_dir is None:
        raise SystemExit("Specify either -o/--output (single file) or --output-dir (batch conversion).")

    chain_id = args.chain_id if args.chain_id != "" else None
    manifest_rows: list[dict[str, Any]] = []

    for offset, src in enumerate(sources):
        atoms = load_source_atoms(src, model=args.model)
        if args.heavy_only:
            atoms = filter_protein_heavy(atoms, chain_id=chain_id, canonical_sort=False)
        elif chain_id is not None and len(atoms) > 0:
            atoms = atoms.copy()
            atoms.chain_id[:] = chain_id

        if args.output is not None:
            out_path = args.output
        else:
            assert args.output_dir is not None
            if args.prefix:
                idx = args.start_index + offset
                out_name = f"{args.prefix}{idx:0{args.digits}d}.pdb"
            else:
                stem = Path(src["member"]).stem if src["kind"] == "zip" else Path(src["path"]).stem
                out_name = f"{stem}.pdb"
            out_path = args.output_dir / out_name

        write_clean_pdb(atoms, out_path)

        mean_ca_plddt, mean_atom_plddt = compute_plddt_stats(atoms)
        manifest_rows.append(
            {
                "frame_id": out_path.stem,
                "output_pdb": out_path.name,
                "source_archive": src["archive"].name if src["kind"] == "zip" else "",
                "source_cif": src["member"] if src["kind"] == "zip" else src["path"].name,
                "job_name": src["job_name"],
                "seed": src["seed"] if src["seed"] is not None else "",
                "model_index": src["model_index"] if src["model_index"] is not None else "",
                "ranking_score": src["ranking_score"] if src["ranking_score"] is not None else "",
                "ptm": src["ptm"] if src["ptm"] is not None else "",
                "fraction_disordered": src["fraction_disordered"] if src["fraction_disordered"] is not None else "",
                "has_clash": src["has_clash"] if src["has_clash"] is not None else "",
                "mean_ca_plddt": round(mean_ca_plddt, 4) if np.isfinite(mean_ca_plddt) else "",
                "mean_atom_plddt": round(mean_atom_plddt, 4) if np.isfinite(mean_atom_plddt) else "",
            }
        )

    if args.manifest is not None:
        args.manifest.parent.mkdir(parents=True, exist_ok=True)
        with args.manifest.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(manifest_rows[0].keys()))
            writer.writeheader()
            writer.writerows(manifest_rows)
        print(f"[ok] Wrote conversion manifest ({len(manifest_rows)} rows) -> {args.manifest}")

    print(f"[ok] Converted {len(sources)} AlphaFold3 mmCIF structure(s) to PDB.")


if __name__ == "__main__":
    main()
