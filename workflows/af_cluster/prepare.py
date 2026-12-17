"""Prepare pilot and production A3M bundles without looking at AF2 structures."""
import argparse
import csv
import json
import subprocess
import sys
import zipfile
from pathlib import Path

import numpy as np

from common import (AF_REV, FIELDS, PILOT_SEED, SEED, check, digest, inputs,
                    query_path, sequence, write_csv)


def cluster(args, work):
    repo = args.repo.resolve()
    rev = subprocess.check_output(["git", "-C", repo, "rev-parse", "HEAD"], text=True)
    check(rev.strip() == AF_REV, "Unexpected AF_Cluster revision")
    if args.search:
        fasta = work / "HPPK.fasta"
        fasta.write_text(">HPPK\n" + sequence() + "\n")
        subprocess.run([sys.executable, "-m", "colabfold.batch", fasta, work / "msa",
                        "--msa-only"], check=True)
        msa = work / "msa/HPPK.a3m"
    else:
        msa = args.msa.resolve()
    query = msa.read_text().split(">", 2)[1].splitlines()[1:]
    check("".join(query) == sequence(), "MSA query differs from HPPK")
    dest = work / "clusters"
    # Use the selected epsilon. Omit --min_samples so upstream uses the integer 3.
    subprocess.run([sys.executable, repo / "scripts/ClusterMSA.py", "HPPK",
                    "-i", msa, "-o", dest, "--eps_val", "11", "--n_controls", "0"],
                   cwd=work, check=True)
    return dest


def choose(rows, n, seed, excluded=()):
    pool = [r for r in rows if int(r["cluster_ind"]) not in excluded]
    weights = np.array([int(r["size"]) - 1 for r in pool], dtype=float)
    check(len(pool) >= n and (weights > 0).all(), "Insufficient eligible clusters")
    picks = np.random.default_rng(seed).choice(len(pool), size=n, replace=False,
                                               p=weights / weights.sum())
    return [pool[i] for i in picks]


def bundle(work, src, mode, selected, pilot_ids, count):
    pilot = mode == "pilot"
    seed, size = (PILOT_SEED, 10) if pilot else (SEED, 20)
    rows = []
    for rank, item in enumerate(selected, 1):
        ind = int(item["cluster_ind"])
        rows.append(dict(candidate_rank=rank, batch=f"batch_{(rank-1)//size+1:02d}",
                         job=f"HPPK_{ind:03d}", cluster_ind=ind, homologs=int(item["size"])-1,
                         seed=seed, smoke_overlap="yes" if pilot else "no"))
    protocol = dict(mode=mode, num_clusters_found=count, pilot_clusters=sorted(pilot_ids),
                    af_cluster_commit=AF_REV, dbscan_eps=11.0, dbscan_min_samples=3)
    path = work / f"{mode}.zip"
    selection = work / f"{mode}_selection.csv"
    write_csv(selection, rows, FIELDS)
    with zipfile.ZipFile(path, "x", zipfile.ZIP_DEFLATED) as z:
        z.write(selection, "selection.csv")
        z.writestr("protocol.json", json.dumps(protocol, indent=2))
        for row in rows:
            z.write(src / (row["job"] + ".a3m"), query_path(row))
    inputs(path)
    print(digest(path), path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="New directory outside the checkout")
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--search", action="store_true", help="Send the public HPPK sequence to MMseqs2")
    group.add_argument("--msa", type=Path, help="Existing HPPK.a3m")
    group.add_argument("--clusters", type=Path, help="Reuse the same AF-Cluster protocol and outputs")
    parser.add_argument("--repo", type=Path, help="Pinned AF_Cluster checkout for DBSCAN")
    args = parser.parse_args()
    check(args.clusters or args.repo, "--repo is needed for clustering")
    work = args.work.resolve()
    work.mkdir(parents=True)
    src = args.clusters or cluster(args, work)
    with (src / "HPPK_cluster_metadata.tsv").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    check(len({int(r["cluster_ind"]) for r in rows}) == len(rows), "Duplicate cluster IDs")
    pilot = choose(rows, 10, PILOT_SEED)
    ids = {int(r["cluster_ind"]) for r in pilot}
    production = choose(rows, 200, SEED, ids)
    bundle(work, src, "pilot", pilot, ids, len(rows))
    bundle(work, src, "production", production, ids, len(rows))


if __name__ == "__main__":
    main()
