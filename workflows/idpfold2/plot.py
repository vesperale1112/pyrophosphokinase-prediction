"""Render an overview of the single-model preview without hard-coded results."""
import argparse
from pathlib import Path

from common import require
from finish import read


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("preview", type=Path)
    args = parser.parse_args()
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = [r for r in read(args.preview / "tables/per_frame_metrics.csv")
            if r["model_id"] == "idpfold2"]
    clusters = [r for r in read(args.preview / "clustering/cluster_summary.csv")
                if r["model_id"] == "idpfold2"]
    require(len(rows) == 500 and clusters, "Expected a completed IDPFold2 preview")
    fig, (ax, bars) = plt.subplots(1, 2, figsize=(10, 4.6), layout="constrained")
    for axis in (ax, bars):
        axis.spines[["top", "right"]].set_visible(False)
        axis.grid(axis="y", alpha=.17)
        axis.set_axisbelow(True)
    for field, label, color, size in [
        (None, "All frames", "#8da9bb", 13),
        ("is_open_relaxed", "Relaxed", "#008278", 32),
        ("is_open_strict", "Strict", "#d05a21", 70),
    ]:
        subset = [r for r in rows if field is None or r[field].lower() == "true"]
        ax.scatter([float(r["pocket_heavy_rmsd_1hka"]) for r in subset],
                   [float(r["pocket_heavy_rmsd_3ip0"]) for r in subset],
                   label=f"{label} ({len(subset)})", color=color, s=size, alpha=.8,
                   marker="*" if field == "is_open_strict" else "o", linewidth=0)
    ax.set(xlabel="Pocket RMSD vs 1HKA (Å)", ylabel="Pocket RMSD vs 3IP0 (Å)")
    ax.set_title("A    HPPK pocket geometry", loc="left")
    ax.legend(frameon=False)
    rects = bars.bar([r["cluster_rank"] for r in clusters],
                     [100 * float(r["cluster_fraction"]) for r in clusters], color="#14796f")
    bars.bar_label(rects, fmt="%.1f%%", padding=3)
    bars.margins(y=.15)
    bars.set(xlabel="Cluster rank", ylabel="Share of frames (%)")
    bars.set_title("B    Cluster occupancy", loc="left")
    fig.savefig(args.preview / "idpfold2.png", dpi=220)


if __name__ == "__main__":
    main()
