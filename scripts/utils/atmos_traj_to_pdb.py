#!/usr/bin/env python3
"""Batch-convert ATMOS `.xtc` + `topology.pdb` trajectories into standard single-frame PDBs.

Delegates structure loading, canonical protein heavy-atom filtering, and PDB writing to
`utils_structure.py`, and reads `.xtc` trajectories natively via Biotite `XTCFile`.

Examples:
  # Convert 10 smoke-test frames (skipping frame 0 = input starting structure)
  python scripts/utils/atmos_traj_to_pdb.py data/ensembles/_colab_work/atmos/smoke_af3_seed_42 \
      --output-dir data/ensembles/atmos --prefix atmos_frame_ \
      --skip-first --frames-per-seed 10 --clean-existing \
      --manifest data/ensembles/_colab_work/atmos/smoke_manifest.csv

  # Merge 5 independent seeds x 100 frames = 500 frames
  python scripts/utils/atmos_traj_to_pdb.py \
      data/ensembles/_colab_work/atmos/af3_main_seed_101 \
      data/ensembles/_colab_work/atmos/af3_main_seed_102 \
      data/ensembles/_colab_work/atmos/af3_main_seed_103 \
      data/ensembles/_colab_work/atmos/af3_main_seed_104 \
      data/ensembles/_colab_work/atmos/af3_main_seed_105 \
      --output-dir data/ensembles/atmos --prefix atmos_frame_ \
      --skip-first --frames-per-seed 100 --clean-existing \
      --manifest data/ensembles/atmos/source_manifest.csv
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Any

import biotite.structure.io.xtc as xtc
import numpy as np

try:
    from .utils_structure import filter_protein_heavy, load_structure_pdb, write_clean_pdb
except ImportError:
    from utils_structure import filter_protein_heavy, load_structure_pdb, write_clean_pdb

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


def normalize_resnames(atoms: Any) -> Any:
    arr = atoms.copy()
    rnames = np.asarray(arr.res_name, dtype=str)
    for old_name, new_name in NONSTANDARD_RESNAME_MAP.items():
        mask = rnames == old_name
        if np.any(mask):
            arr.res_name[mask] = new_name
    return arr


def load_traj_meta(seed_dir: Path) -> dict[str, Any]:
    p = seed_dir / "traj_meta.json"
    if p.exists():
        return json.loads(p.read_text(encoding="utf-8"))
    return {}


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Convert ATMOS .xtc + topology.pdb trajectories to standard single-frame PDBs."
    )
    parser.add_argument(
        "seed_dirs",
        nargs="+",
        type=Path,
        help="Ordered ATMOS seed directories containing topology.pdb and samples.xtc.",
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--prefix", type=str, default="atmos_frame_")
    parser.add_argument("--start-index", type=int, default=1)
    parser.add_argument("--digits", type=int, default=4)
    parser.add_argument("--chain-id", type=str, default="A")
    parser.add_argument(
        "--skip-first",
        action="store_true",
        help="Skip trajectory index 0 (input initial structure) and start from index 1.",
    )
    parser.add_argument(
        "--frames-per-seed",
        type=int,
        default=None,
        help="Number of frames to take per seed directory after optional --skip-first.",
    )
    parser.add_argument("--clean-existing", action="store_true")
    parser.add_argument("--manifest", type=Path, default=None)
    args = parser.parse_args()

    args.output_dir.mkdir(parents=True, exist_ok=True)
    if args.clean_existing:
        for old_pdb in args.output_dir.glob(f"{args.prefix}*.pdb"):
            old_pdb.unlink()

    chain_id = args.chain_id if args.chain_id != "" else None
    manifest_rows: list[dict[str, Any]] = []
    written = 0

    for seed_dir in args.seed_dirs:
        if not seed_dir.is_dir():
            raise FileNotFoundError(f"Seed directory not found: {seed_dir}")
        topo_path = seed_dir / "topology.pdb"
        xtc_path = seed_dir / "samples.xtc"
        if not topo_path.exists() or not xtc_path.exists():
            raise FileNotFoundError(f"Missing topology.pdb or samples.xtc in {seed_dir}")

        template = normalize_resnames(load_structure_pdb(topo_path, altloc="occupancy"))
        stack = xtc.XTCFile.read(str(xtc_path)).get_structure(template=template)
        meta = load_traj_meta(seed_dir)

        start_t = 1 if args.skip_first else 0
        total_t = stack.stack_depth()
        end_t = min(total_t, start_t + args.frames_per_seed) if args.frames_per_seed is not None else total_t
        if args.frames_per_seed is not None and (end_t - start_t) < args.frames_per_seed:
            raise ValueError(
                f"{seed_dir}: requested {args.frames_per_seed} frames from start_t={start_t}, "
                f"but trajectory only has {total_t} frames."
            )

        seed_label = f"seed_{meta['seed']}" if meta.get("seed") is not None else seed_dir.name
        init_pid = str(meta.get("pdb_id", ""))
        schedule = str(meta.get("schedule", ""))

        for t_idx in range(start_t, end_t):
            frame = filter_protein_heavy(stack[t_idx], chain_id=chain_id, canonical_sort=False)
            frame.set_annotation("b_factor", np.zeros(len(frame), dtype=np.float32))
            frame.set_annotation("occupancy", np.ones(len(frame), dtype=np.float32))

            frame_num = args.start_index + written
            out_name = f"{args.prefix}{frame_num:0{args.digits}d}.pdb"
            out_path = args.output_dir / out_name
            write_clean_pdb(frame, out_path)
            written += 1

            note_parts = [f"init={init_pid}", f"traj_frame={t_idx}", f"time_ns={t_idx}"]
            if schedule:
                note_parts.append(f"schedule={schedule}")
            manifest_rows.append(
                {
                    "frame_id": out_path.stem,
                    "output_pdb": out_name,
                    "source_file": f"{seed_dir.name}/samples.xtc#frame_{t_idx:04d}",
                    "seed_or_cluster": seed_label,
                    "model_index": "mdCATH_i20+mdCATH_i1",
                    "mean_ca_plddt": "",
                    "notes": ";".join(note_parts),
                }
            )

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

    print(f"[ok] Converted ATMOS frames: written={written} -> {args.output_dir}")


if __name__ == "__main__":
    main()
