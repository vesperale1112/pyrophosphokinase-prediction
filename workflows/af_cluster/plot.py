"""Plot the local AF-Cluster preview. Requires matplotlib."""
import argparse
from pathlib import Path

from common import check, read_csv


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("preview", type=Path)
    path = parser.parse_args().preview
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    rows = [r for r in read_csv((path/"tables/per_frame_metrics.csv").read_bytes())
            if r["model_id"] == "af_cluster"]
    check(len(rows) == 100, "Expected a completed production preview")
    fig, (ax, bars) = plt.subplots(1, 2, figsize=(10, 4.5), layout="constrained")
    for key, label, color, size in [(None, "All frames", "#759db1", 22),
                                    ("is_open_relaxed", "Relaxed", "#007865", 42),
                                    ("is_open_strict", "Strict", "#be4d14", 75)]:
        group = [r for r in rows if key is None or r[key].lower() == "true"]
        ax.scatter([float(r["pocket_heavy_rmsd_1hka"]) for r in group],
                   [float(r["pocket_heavy_rmsd_3ip0"]) for r in group],
                   color=color, marker="*" if key == "is_open_strict" else "o",
                   s=size, label=f"{label} ({len(group)})", linewidth=0)
    ax.set(xlabel="Pocket RMSD vs 1HKA (Å)", ylabel="Pocket RMSD vs 3IP0 (Å)")
    ax.legend(frameon=False)
    ax.set_title("A    HPPK pocket geometry", loc="left")
    bars.hist([float(r["mean_plddt"]) for r in rows], bins=range(50, 106, 5),
              color="#187c72", edgecolor="white")
    bars.set(xlabel="Mean Cα pLDDT", ylabel="Frames")
    bars.set_title("B    AF-Cluster confidence", loc="left")
    fig.savefig(path/"af_cluster.png", dpi=220)


if __name__ == "__main__":
    main()
