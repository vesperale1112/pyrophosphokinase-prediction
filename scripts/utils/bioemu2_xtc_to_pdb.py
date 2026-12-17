#!/usr/bin/env python3
"""Batch-convert BioEmu2 `.xtc` + topology (`.cif`/`.pdb`) outputs into standard single-frame PDBs.

Delegates fundamental structure loading, protein heavy-atom filtering, and PDB writing
to `utils_structure.py` (`load_structure_cif`, `load_structure_pdb`, `filter_protein_heavy`,
`write_clean_pdb`), and reads `.xtc` trajectories natively via Biotite `XTCFile`.

Examples:
  # Convert a 10-frame smoke test directory
  python scripts/utils/bioemu2_xtc_to_pdb.py data/ensembles/_colab_work/bioemu2/smoke_10 \
      --output-dir data/ensembles/bioemu2 --prefix bioemu2_frame_ \
      --manifest data/ensembles/bioemu2/source_manifest.csv

  # Merge 5 batch directories into bioemu2_frame_0001.pdb..0500.pdb, filtering non-physical frames
  python scripts/utils/bioemu2_xtc_to_pdb.py data/ensembles/_colab_work/bioemu2/batch_01 \
      data/ensembles/_colab_work/bioemu2/batch_02 \
      --output-dir data/ensembles/bioemu2 --prefix bioemu2_frame_ \
      --filter-physicality --manifest data/ensembles/bioemu2/source_manifest.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path
from typing import Any

import biotite.structure.io.xtc as xtc
import numpy as np

try:
    from .utils_structure import (
        filter_protein_heavy,
        load_structure_cif,
        load_structure_pdb,
        write_clean_pdb,
    )
except ImportError:
    from utils_structure import (
        filter_protein_heavy,
        load_structure_cif,
        load_structure_pdb,
        write_clean_pdb,
    )

NONSTANDARD_RESNAME_MAP: dict[str, str] = {
    "HID": "HIS",
    "HIE": "HIS",
    "HIP": "HIS",
    "HSD": "HIS",
    "HSE": "HIS",
    "HSP": "HIS",
    "CYX": "CYS",
    "CYM": "CYS",
    "ASH": "ASP",
    "GLH": "GLU",
}

NATURAL_SPLIT_RE = re.compile(r"(\d+)")


def natural_sort_key(text: str) -> list[int | str]:
    return [int(tok) if tok.isdigit() else tok.lower() for tok in NATURAL_SPLIT_RE.split(text)]


def find_topology_file(batch_dir: Path) -> Path:
    for name in ("topology.cif", "topology.pdb"):
        candidate = batch_dir / name
        if candidate.exists():
            return candidate
    cifs = sorted(batch_dir.glob("*.cif"), key=lambda p: natural_sort_key(p.name))
    if cifs:
        return cifs[0]
    pdbs = sorted(batch_dir.glob("*.pdb"), key=lambda p: natural_sort_key(p.name))
    if pdbs:
        return pdbs[0]
    raise FileNotFoundError(f"No topology .cif or .pdb found in {batch_dir}")


def load_topology(topo_path: Path) -> Any:
    suffix = topo_path.suffix.lower()
    if suffix == ".cif":
        return load_structure_cif(topo_path, altloc="occupancy", model=1)
    if suffix == ".pdb":
        return load_structure_pdb(topo_path, altloc="occupancy")
    raise ValueError(f"Unsupported topology format: {topo_path}")


def load_physicality_map(batch_dir: Path) -> dict[int, dict[str, Any]]:
    phys_path = batch_dir / "physicality.json"
    if not phys_path.exists():
        return {}
    data = json.loads(phys_path.read_text(encoding="utf-8"))
    if isinstance(data, list):
        return {int(item["frame"]): item for item in data if "frame" in item}
    return {}


def load_batch_metadata(batch_dir: Path) -> dict[str, Any]:
    for name in ("batch_meta.json", "smoke_meta.json", "metadata.json"):
        p = batch_dir / name
        if p.exists():
            return json.loads(p.read_text(encoding="utf-8"))
    return {}


def normalize_resnames(atoms: Any) -> Any:
    arr = atoms.copy()
    rnames = np.asarray(arr.res_name, dtype=str)
    for old_name, new_name in NONSTANDARD_RESNAME_MAP.items():
        mask = rnames == old_name
        if np.any(mask):
            arr.res_name[mask] = new_name
    return arr


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Convert BioEmu2 .xtc + topology.cif outputs into clean single-frame PDBs."
    )
    parser.add_argument(
        "batch_dirs",
        nargs="+",
        type=Path,
        help="One or more BioEmu2 output directories containing samples.xtc and topology.cif/pdb.",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        required=True,
        help="Output directory for sequential single-frame PDB files.",
    )
    parser.add_argument(
        "--prefix",
        type=str,
        default="bioemu2_frame_",
        help="Sequential filename prefix (default: bioemu2_frame_).",
    )
    parser.add_argument(
        "--start-index",
        type=int,
        default=1,
        help="Starting 1-based frame index (default: 1).",
    )
    parser.add_argument(
        "--digits",
        type=int,
        default=4,
        help="Zero-padding width for frame index (default: 4).",
    )
    parser.add_argument(
        "--chain-id",
        type=str,
        default="A",
        help="Chain ID to assign in output PDBs (default: A).",
    )
    parser.add_argument(
        "--filter-physicality",
        action="store_true",
        help="Skip frames marked non-'passed' in physicality.json.",
    )
    parser.add_argument(
        "--max-frames",
        type=int,
        default=None,
        help="Optional cap on total written frames.",
    )
    parser.add_argument(
        "--preserve-bfactor",
        action="store_true",
        help="Keep template B-factors instead of zeroing to 0.00 (BioEmu2 has no pLDDT).",
    )
    parser.add_argument(
        "--clean-existing",
        action="store_true",
        help="Remove existing <prefix>*.pdb files in --output-dir before writing.",
    )
    parser.add_argument(
        "--manifest",
        type=Path,
        default=None,
        help="Optional path to write standard 7-column source_manifest.csv.",
    )
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.clean_existing:
        for old_pdb in args.output_dir.glob(f"{args.prefix}*.pdb"):
            old_pdb.unlink()

    chain_id = args.chain_id if args.chain_id != "" else None
    manifest_rows: list[dict[str, Any]] = []
    raw_total = 0
    filtered_phys = 0
    written = 0

    for batch_dir in args.batch_dirs:
        if not batch_dir.is_dir():
            raise FileNotFoundError(f"Batch directory not found: {batch_dir}")
        xtc_path = batch_dir / "samples.xtc"
        if not xtc_path.exists():
            raise FileNotFoundError(f"Missing samples.xtc in {batch_dir}")

        topo_path = find_topology_file(batch_dir)
        template = normalize_resnames(load_topology(topo_path))
        xtc_file = xtc.XTCFile.read(str(xtc_path))
        stack = xtc_file.get_structure(template=template)

        phys_map = load_physicality_map(batch_dir)
        meta = load_batch_metadata(batch_dir)
        seed_label = f"seed_{meta['seed']}" if meta.get("seed") is not None else batch_dir.name
        sampler_name = str(meta.get("sampler", "edm"))
        batch_label = batch_dir.name

        for local_idx in range(stack.stack_depth()):
            raw_total += 1
            phys_entry = phys_map.get(local_idx, {})
            phys_status = str(phys_entry.get("status", "unknown"))
            phys_reason = phys_entry.get("reason")

            if args.filter_physicality and phys_status not in ("passed", "unknown"):
                filtered_phys += 1
                continue

            if args.max_frames is not None and written >= args.max_frames:
                break

            frame = filter_protein_heavy(stack[local_idx], chain_id=chain_id, canonical_sort=False)
            if not args.preserve_bfactor:
                frame.set_annotation("b_factor", np.zeros(len(frame), dtype=np.float32))
            frame.set_annotation("occupancy", np.ones(len(frame), dtype=np.float32))

            frame_num = args.start_index + written
            out_name = f"{args.prefix}{frame_num:0{args.digits}d}.pdb"
            out_path = args.output_dir / out_name
            write_clean_pdb(frame, out_path)
            written += 1

            note_parts = [f"batch={batch_label}", f"sampler={sampler_name}", f"physicality={phys_status}"]
            if phys_reason:
                note_parts.append(f"reason={phys_reason}")
            manifest_rows.append(
                {
                    "frame_id": out_path.stem,
                    "output_pdb": out_name,
                    "source_file": f"{batch_label}/samples.xtc#frame_{local_idx:04d}",
                    "seed_or_cluster": seed_label,
                    "model_index": str(meta.get("checkpoint", "bioemu2-preview")),
                    "mean_ca_plddt": "",
                    "notes": ";".join(note_parts),
                }
            )

        if args.max_frames is not None and written >= args.max_frames:
            break

    if args.manifest is not None and manifest_rows:
        args.manifest.parent.mkdir(parents=True, exist_ok=True)
        fieldnames = [
            "frame_id",
            "output_pdb",
            "source_file",
            "seed_or_cluster",
            "model_index",
            "mean_ca_plddt",
            "notes",
        ]
        with args.manifest.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(manifest_rows)
        print(f"[ok] Wrote source manifest ({len(manifest_rows)} rows) -> {args.manifest}")

    print(
        f"[ok] Converted BioEmu2 frames: written={written}, raw_seen={raw_total}, "
        f"filtered_physicality={filtered_phys} -> {args.output_dir}"
    )


if __name__ == "__main__":
    main()
