"""Run team QC, preserve source order, preview and verify the IDPFold2 package."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
import sys
import tarfile
from pathlib import Path

from common import ROOT, SOURCE, IDP, CG, IDP_REV, digest, require, timing_rows

FIELDS = ("frame_id", "output_pdb", "source_file", "seed_or_cluster",
          "model_index", "mean_ca_plddt", "notes")


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def name(i):
    return f"idpfold2_frame_{i:04d}.pdb"


def valid_indices(report, n):
    rows = read(report)
    by_id = {row["frame_id"]: row for row in rows if row["model_id"] == "idpfold2"}
    require(len(rows) == len(by_id) == n, "Wrong QC size or duplicate IDs")
    result = []
    for i in range(1, n + 1):
        row = by_id[Path(name(i)).stem]
        if row["is_valid"].lower() == "true" and not row["issues"].strip():
            result.append(i)
    return result


def select(run, dest, valid, timings):
    require(len(valid) >= 500, "Fewer than 500 valid frames. Sample more chunks.")
    dest.mkdir(parents=True)
    with (dest / "source_manifest.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(FIELDS)
        for j, original in enumerate(valid[:500], 1):
            src = run / "frames/idpfold2" / name(original)
            lines = src.read_text().splitlines(keepends=True)
            with (dest / name(j)).open("x", newline="\n") as target:
                for line in lines:
                    if line.startswith(("ATOM  ", "HETATM")):
                        line = line[:21] + "A" + line[22:]
                    target.write(line)
            chunk = (original - 1) // 50
            writer.writerow([Path(name(j)).stem, name(j), SOURCE.as_posix(),
                             "seed_" + timings[chunk]["seed"], f"model_{original}", "",
                             f"IDPFold2 chunk_{chunk+1:02d};CG2ALL;source_frame={src.name};chain_A"])


def metadata(rows, seconds, n, passed):
    require(math.isfinite(seconds) and seconds > 0, "Invalid reconstruction time")
    gpu_s = round(sum(float(row["wall_seconds"]) for row in rows), 2)
    total = round(gpu_s + seconds, 2)
    template = ROOT / "data/ensembles/idpfold2/run_metadata.json"
    info = json.loads(template.read_text())
    info.update(status="completed", raw_generated_frames=n, valid_frames=500,
                filtered_out_frames=n - 500, target_frames=500,
                filter_criterion="First 500 passing team QC, in source model order.",
                gpu_model=", ".join(sorted({r["gpu"] for r in rows})),
                peak_vram_gb=round(max(float(r["peak_vram_mb"]) for r in rows) / 1024, 2),
                total_runtime_seconds=total, avg_seconds_per_frame=round(total / 500, 2),
                random_seeds=[int(r["seed"]) for r in rows],
                model_version_or_weights=f"{IDP} ({IDP_REV[:7]}) + {CG} (a00b881)",
                key_parameters=dict(cg2all_conversion_type="CalphaBasedModel",
                                    colab_chunks=len(rows), frames_per_chunk=50,
                                    idpfold2_nsamples_per_chunk=50,
                                    idpfold2_max_batch_length=316, idpfold2_dt=0.005,
                                    cg2all_device="cpu", cg2all_batch=1, cg2all_proc=1),
                notes=f"QC passed {passed}/{n}. Excluded {n-passed} failures and "
                      f"{passed-500} valid reserves. Sampling {gpu_s} s, CG2ALL {seconds} s. "
                      "Peak is whole GPU memory (MiB / 1024). No pLDDT.")
    return info


def pack(dest, archive):
    files = [dest / name(i) for i in range(1, 501)]
    files.extend([dest / "source_manifest.csv", dest / "run_metadata.json"])
    checks = {f.name: digest(f) for f in files}
    sums = dest / "sha256sums.txt"
    sums.write_text("".join(f"{value}  {key}\n" for key, value in checks.items()))
    checks[sums.name] = digest(sums)
    tmp = archive.with_suffix(".partial")
    with tarfile.open(tmp, "x:gz") as out:
        for key in checks:
            member = tarfile.TarInfo("idpfold2/" + key)
            member.size = (dest / key).stat().st_size
            with (dest / key).open("rb") as data:
                out.addfile(member, data)
    with tarfile.open(tmp, "r:gz") as saved:
        for entry in saved:
            key = Path(entry.name).name
            require(entry.isfile() and entry.name == "idpfold2/" + key, "Unsafe member")
            require(hashlib.sha256(saved.extractfile(entry).read()).hexdigest() ==
                    checks.pop(key), f"Checksum mismatch: {key}")
        require(not checks, "Incomplete archive")
    tmp.rename(archive)
    print(digest(archive), archive)


def team(script, ensembles, *options):
    subprocess.run([sys.executable, ROOT / "scripts" / script, "--models", "idpfold2",
                    "--ensembles-dir", ensembles, *options], cwd=ROOT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("output", type=Path, help="New QC and delivery directory")
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--timings", type=Path, help="Archived run timing CSV")
    parser.add_argument("--rebuild-seconds", type=float, help="Recorded time for legacy runs")
    args = parser.parse_args()
    run, out = args.run.resolve(), args.output.resolve()
    rows = timing_rows((args.timings or run / "colab_timings.csv").read_bytes(),
                       10 if args.smoke else 50)
    n = sum(int(row["frames"]) for row in rows)
    require(n == 10 if args.smoke else n >= 500, "Unexpected sample count")
    seconds = args.rebuild_seconds
    if seconds is None:
        log = json.loads((run / "rebuild.json").read_text())
        require(log["frames"] == n and log["sha256"] == digest(run / SOURCE),
                "Rebuild log does not match trajectory")
        seconds = log["seconds"]
    sources = read(run / "sources.csv")
    require(len(sources) == n and all(
        (row["frame"], row["source"], int(row["model_1based"])) ==
        (name(i), SOURCE.as_posix(), i) for i, row in enumerate(sources, 1)),
        "Invalid source mapping")
    out.mkdir(parents=True)
    report = out / "raw_validation.csv"
    team("01_validate_ensembles.py", run / "frames", "--output", report)
    valid = valid_indices(report, n)
    print(f"Raw QC: {len(valid)}/{n}", flush=True)
    if args.smoke:
        require(len(valid) == n, "Inspect failed smoke frames before continuing")
        return
    dest = out / "ensembles/idpfold2"
    select(run, dest, valid, rows)
    info = metadata(rows, seconds, n, len(valid))
    (dest / "run_metadata.json").write_text(json.dumps(info, indent=2, ensure_ascii=False) + "\n")
    preview = out / "preview"
    team("run_pipeline.py", dest.parent, "--output-dir", preview, "--skip-fpocket", "--no-export")
    tables = preview / "tables"
    require(len(valid_indices(tables / "validation_report.csv", 500)) == 500, "Final QC failed")
    summary, = [r for r in read(tables / "model_summary.csv") if r["model_id"] == "idpfold2"]
    require(summary["status"] == "completed" and
            int(summary["found_frames"]) == int(summary["valid_frames"]) == 500,
            "Incomplete preview")
    pack(dest, out / "idpfold2.tar.gz")


if __name__ == "__main__":
    main()
