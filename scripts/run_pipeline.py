#!/usr/bin/env python3
"""Unified Stage 3 CLI: run validation -> RMSD -> clustering/PCA -> pocket geometry -> summary & Top 10 export.

Example usage:
  # Run the full pipeline for all primary models listed in project_config.yaml
  python scripts/run_pipeline.py

  # Smoke test only specific models without touching data/selected_for_docking/
  python scripts/run_pipeline.py --models bioemu2_static --skip-fpocket --no-export

  # Run on a custom directory using the configured model IDs
  python scripts/run_pipeline.py --ensembles-dir /tmp/test_ens --output-dir /tmp/test_res --selected-dir /tmp/test_sel
"""

from __future__ import annotations

import argparse
import importlib
from pathlib import Path

from utils.utils_structure import list_model_pdbs, load_config, resolve_path


def main() -> None:
    parser = argparse.ArgumentParser(description="Run full Stage 3 HPPK ensemble analysis & selection pipeline.")
    parser.add_argument("--config", type=str, default=None, help="Path to project_config.yaml")
    parser.add_argument("--models", nargs="+", default=None, help="Preview a subset of model IDs under results/preview")
    parser.add_argument("--ensembles-dir", type=str, default=None, help="Override data/ensembles directory")
    parser.add_argument("--output-dir", type=str, default=None, help="Override results/ root directory")
    parser.add_argument("--selected-dir", type=str, default=None, help="Override data/selected_for_docking directory")
    parser.add_argument("--skip-fpocket", action="store_true", help="Skip external fpocket execution")
    parser.add_argument("--no-export", action="store_true", help="Do not export aligned Top 10 PDBs or overwrite manifest.csv")
    args = parser.parse_args()

    cfg = load_config(args.config)
    ens_dir = Path(args.ensembles_dir) if args.ensembles_dir else resolve_path(cfg, cfg["paths"]["ensembles_dir"])
    paths = cfg["paths"]
    res_root = resolve_path(cfg, paths["results_dir"])
    sel_dir = Path(args.selected_dir) if args.selected_dir else resolve_path(cfg, paths["selected_dir"])

    # Clones have the two controls and shared tables, but no local raw frames.
    missing = [m["id"] for m in cfg["models"] if not list_model_pdbs(ens_dir / m["id"])]
    preview = bool(args.models or args.no_export or args.ensembles_dir or args.output_dir or missing)
    export = not args.no_export and (not preview or args.selected_dir is not None)
    if preview:
        res_root = Path(args.output_dir) if args.output_dir else res_root / "preview"
        tables_dir = res_root / "tables"
        clustering_dir = res_root / "clustering"
        fpocket_dir = res_root / "fpocket"
        print(f"[preview] Results: {res_root}. Export: {sel_dir if export else 'disabled'}.")
    else:
        tables_dir = resolve_path(cfg, paths["tables_dir"])
        clustering_dir = resolve_path(cfg, paths["clustering_dir"])
        fpocket_dir = resolve_path(cfg, paths["fpocket_dir"])

    mod_val = importlib.import_module("01_validate_ensembles")
    mod_rmsd = importlib.import_module("02_compute_rmsd")
    mod_clu = importlib.import_module("03_cluster_and_pca")
    mod_pkt = importlib.import_module("04_detect_pockets")
    mod_sum = importlib.import_module("05_summarize_and_select")

    print("=== [1/5] Validating model ensemble PDBs ===")
    val_csv = tables_dir / "validation_report.csv"
    mod_val.run_validation(cfg=cfg, models=args.models, ensembles_dir=ens_dir, output_csv=val_csv)

    print("=== [2/5] Computing dual-reference Global & Pocket Motif RMSDs ===")
    rmsd_csv = tables_dir / "rmsd_metrics.csv"
    mod_rmsd.run_rmsd_analysis(cfg=cfg, validation_csv=val_csv, output_csv=rmsd_csv)

    print("=== [3/5] Running pocket PCA and per-model clustering ===")
    mod_clu.run_clustering_and_pca(
        cfg=cfg,
        validation_csv=val_csv,
        rmsd_csv=rmsd_csv,
        output_dir=clustering_dir,
    )

    print("=== [4/5] Evaluating HHS-site pocket geometry & fpocket ===")
    mod_pkt.run_pocket_detection(
        cfg=cfg,
        validation_csv=val_csv,
        output_dir=fpocket_dir,
        skip_fpocket=args.skip_fpocket,
    )

    print("=== [5/5] Computing cross-sample-size statistics & selecting Top 10 conformations ===")
    mod_sum.run_summary_and_selection(
        cfg=cfg,
        ensembles_dir=ens_dir,
        tables_dir=tables_dir,
        clustering_dir=clustering_dir,
        fpocket_dir=fpocket_dir,
        selected_dir=sel_dir,
        export_selected=export,
    )
    print("=== Pipeline finished successfully ===")


if __name__ == "__main__":
    main()
