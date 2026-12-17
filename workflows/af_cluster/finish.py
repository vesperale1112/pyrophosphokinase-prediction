"""Check raw predictions, replace failures in rank order and verify the handoff."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tarfile
import zipfile

from common import (AF_REV, CF_VERSION, CUTOFF, ROOT, SEED, check, confidence, digest,
                    inputs, pdb_name, read_csv, write_csv)

MODEL = "af_cluster"
FIELDS = "frame_id output_pdb source_file seed_or_cluster model_index mean_ca_plddt notes".split()


def frame(i):
    return f"af_cluster_frame_{i:04d}.pdb"


def team(script, ensembles, *options):
    subprocess.run([sys.executable, ROOT / "scripts" / script, "--models", MODEL,
                    "--ensembles-dir", ensembles, *options], cwd=ROOT, check=True)


def qc(report, n):
    rows = read_csv(report.read_bytes())
    by_id = {r["frame_id"]: r for r in rows if r["model_id"] == MODEL}
    check(len(rows) == len(by_id) == n, "Missing or duplicate QC rows")
    valid = set()
    for i in range(1, n+1):
        r = by_id[Path(frame(i)).stem]
        if r["is_valid"].lower() == "true" and not r["issues"].strip():
            valid.add(i)
    return valid


def stage(plan, raw, rows, pilot, out, legacy):
    folder = out / "candidates" / MODEL
    folder.mkdir(parents=True)
    size = 10 if pilot else 20
    eligible = []
    with zipfile.ZipFile(raw) as z:
        names = z.namelist()
        check(len(names) == len(set(names)), "Duplicate ZIP member")
        if "plan.sha256" in names:
            check(z.read("plan.sha256").decode().strip() == digest(plan), "Wrong plan")
        else:
            check(legacy, "Legacy ZIP requires explicit --legacy and matching original plan")
        logs = read_csv(z.read("timings.csv"))
        n = size * len(logs)
        check(0 < n <= len(rows), "Invalid batch count")
        for i, log in enumerate(logs, 1):
            check((int(log["batch"]), int(log["queries"]), int(log["seed"])) ==
                  (i, size, int(rows[0]["seed"])), f"Batch {i} mismatch")
            for key in ("wall_seconds", "peak_vram_mb"):
                check(0 < float(log[key]) < math.inf, f"Invalid {key}")
            check(log["gpu"].strip(), "Missing GPU name")
        predictions = {name for name in names if name.lower().endswith(".pdb")}
        check(predictions == {"pred/" + pdb_name(r) for r in rows[:n]},
              "Missing or unexpected predictions for logged batches")
        for i, row in enumerate(rows):
            row.update(status="not_run", mean_ca_plddt="", qc_frame="", output_pdb="")
            if i >= n:
                continue
            name = "pred/" + pdb_name(row)
            check(z.getinfo(name).file_size < 2_000_000, "Oversized PDB")
            avg, pdb = confidence(z.read(name))
            row["mean_ca_plddt"] = f"{avg:.2f}"
            if avg < CUTOFF:
                row["status"] = "low_plddt"
                continue
            eligible.append(row)
            row["qc_frame"] = frame(len(eligible))
            (folder / row["qc_frame"]).write_bytes(pdb)
    check(eligible, "No predictions passed the confidence cutoff")
    return eligible, logs, n


def select(eligible, valid, limit):
    selected = []
    for i, row in enumerate(eligible, 1):
        if i not in valid:
            row["status"] = "qc_failure"
        elif len(selected) == limit:
            row["status"] = "reserve"
        else:
            row.update(status="selected", output_pdb=frame(len(selected)+1))
            selected.append(row)
    return selected


def manifest(row):
    return dict(frame_id=Path(row["output_pdb"]).stem, output_pdb=row["output_pdb"],
                source_file=pdb_name(row), model_index="model_1",
                seed_or_cluster=f"cluster_{int(row['cluster_ind']):03d};seed_{row['seed']}",
                mean_ca_plddt=row["mean_ca_plddt"],
                notes=f"candidate_rank={row['candidate_rank']};batch={row['batch']};"
                      f"homologs={row['homologs']}")


def metadata(protocol, logs, rows, n):
    info = json.loads((ROOT / "data/ensembles/af_cluster/run_metadata.json").read_text())
    seconds = round(sum(float(r["wall_seconds"]) for r in logs), 2)
    peak = max(float(r["peak_vram_mb"]) for r in logs)
    counts = Counter(r["status"] for r in rows)
    params = dict(dbscan_eps=protocol["dbscan_eps"], dbscan_min_samples=protocol["dbscan_min_samples"],
                  num_clusters_found=protocol["num_clusters_found"], plddt_cutoff=CUTOFF,
                  pre_registered_candidates=len(rows), candidate_batches=len(rows)//20,
                  batches_completed=len(logs), generated_predictions=n,
                  selection_seed=SEED, af2_random_seed=SEED, af2_model_type="alphafold2_ptm",
                  af2_num_models=1, af2_num_recycles=3, af2_max_msa="128:256",
                  af2_compile_mode="fast", smoke_clusters_excluded=protocol["pilot_clusters"],
                  official_qc_excluded_jobs=[r["job"] for r in rows if r["status"] == "qc_failure"])
    info.update(status="completed", target_frames=100, raw_generated_frames=n, valid_frames=100,
                filtered_out_frames=n-100, key_parameters=params,
                filter_criterion="First 100 in candidate order with mean CA pLDDT >= 50 and clean team QC.",
                gpu_model=", ".join(sorted({r["gpu"] for r in logs})), peak_vram_gb=round(peak/1024, 2),
                total_runtime_seconds=seconds, avg_seconds_per_frame=round(seconds/100, 2),
                random_seeds=[SEED], model_version_or_weights=f"AF-Cluster {AF_REV[:7]}, "
                f"ColabFold {CF_VERSION}, alphafold2_ptm model 1",
                notes=f"Low confidence {counts['low_plddt']}, failed QC {counts['qc_failure']}, "
                      f"valid reserves {counts['reserve']}, not run {counts['not_run']}. "
                      "Time sums AF2 batch wall times only. Whole-GPU memory sampled by nvidia-smi. "
                      "No templates or relaxation. B-factor stores pLDDT (0–100).")
    return info


def pack(dest, out):
    names = [frame(i) for i in range(1, 101)] + ["run_metadata.json", "source_manifest.csv"]
    hashes = {name: digest(dest/name) for name in names}
    sums = dest / "sha256sums.txt"
    sums.write_text("".join(f"{h}  {name}\n" for name, h in hashes.items()))
    hashes[sums.name] = digest(sums)
    tmp = out / "af_cluster.partial"
    with tarfile.open(tmp, "x:gz") as z:
        for name in hashes:
            entry = tarfile.TarInfo(f"{MODEL}/{name}")
            entry.size = (dest/name).stat().st_size
            with (dest/name).open("rb") as data:
                z.addfile(entry, data)
    with tarfile.open(tmp, "r:gz") as z:
        for item in z:
            name = Path(item.name).name
            check(item.isfile() and item.name == f"{MODEL}/{name}", "Unexpected package path")
            check(hashlib.sha256(z.extractfile(item).read()).hexdigest() == hashes.pop(name),
                  f"Corrupt member {name}")
    check(not hashes, "Incomplete archive")
    path = tmp.rename(out / "af_cluster.tar.gz")
    print(digest(path), path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path)
    parser.add_argument("predictions", type=Path)
    parser.add_argument("out", type=Path, help="New directory")
    parser.add_argument("--legacy", action="store_true", help="Allow original ZIP without plan digest")
    args = parser.parse_args()
    protocol, rows = inputs(args.plan)
    pilot = protocol["mode"] == "pilot"
    limit = 10 if pilot else 100
    out = args.out.resolve()
    out.mkdir(parents=True)
    eligible, logs, n = stage(args.plan, args.predictions, rows, pilot, out, args.legacy)
    report = out / "candidate_validation.csv"
    team("01_validate_ensembles.py", out / "candidates", "--output", report)
    selected = select(eligible, qc(report, len(eligible)), limit)
    write_csv(out / "audit.csv", rows, list(rows[0]))
    print(dict(Counter(r["status"] for r in rows)), flush=True)
    check(len(selected) == limit, "Insufficient valid frames. Inspect audit.csv and candidate_validation.csv.")
    if pilot:
        print("Pilot passed 10/10. No handoff generated.")
        return
    dest = out / "ensembles" / MODEL
    dest.mkdir(parents=True)
    for row in selected:
        source = out / "candidates" / MODEL / row["qc_frame"]
        (dest / row["output_pdb"]).write_bytes(source.read_bytes())
    write_csv(dest / "source_manifest.csv", [manifest(r) for r in selected], FIELDS)
    info = metadata(protocol, logs, rows, n)
    (dest / "run_metadata.json").write_text(json.dumps(info, ensure_ascii=False, indent=2) + "\n")
    preview = out / "preview"
    team("run_pipeline.py", dest.parent, "--output-dir", preview, "--skip-fpocket", "--no-export")
    tables = preview / "tables"
    check(len(qc(tables / "validation_report.csv", 100)) == 100, "Final QC failed")
    summary, = [r for r in read_csv((tables/"model_summary.csv").read_bytes()) if r["model_id"] == MODEL]
    check(summary["status"] == "completed" and
          int(summary["found_frames"]) == int(summary["valid_frames"]) == 100, "Incomplete preview")
    pack(dest, out)


if __name__ == "__main__":
    main()
