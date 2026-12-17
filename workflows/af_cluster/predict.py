"""Run one ColabFold job per A3M, with resumable batches and a portable result ZIP."""
import argparse
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import zipfile

from common import CF_VERSION, CUTOFF, check, confidence, digest, inputs, pdb_name, write_csv


def command(queries, pred, seed, data):
    cmd = [sys.executable, "-m", "colabfold.batch", str(queries), str(pred),
           "--model-type", "alphafold2_ptm", "--num-models", "1", "--model-order", "1",
           "--num-seeds", "1", "--random-seed", str(seed), "--num-recycle", "3",
           "--compile-mode", "fast", "--max-msa", "128:256"]
    return cmd + (["--data", str(data.resolve())] if data else [])


def run_batch(work, queries, rows, number, data):
    batch = rows[0]["batch"]
    seed = int(rows[0]["seed"])
    dest = work / batch
    if not dest.exists():
        gpu, = subprocess.check_output(["nvidia-smi", "--query-gpu=name", "--format=csv,noheader"],
                                       text=True).strip().splitlines()
        with tempfile.TemporaryDirectory(dir=work) as tmp:
            pred = Path(tmp) / "pred"
            cmd = command(queries / batch, pred, seed, data)
            with (work / f"{batch}_memory.txt").open("w") as log:
                monitor = subprocess.Popen(["nvidia-smi", "--query-gpu=memory.used",
                                            "--format=csv,noheader,nounits", "-l", "1"], stdout=log)
                try:
                    start = time.perf_counter()
                    subprocess.run(cmd, check=True, env=dict(os.environ,
                                   XLA_PYTHON_CLIENT_PREALLOCATE="false"))
                    elapsed = time.perf_counter() - start
                finally:
                    monitor.terminate()
                    monitor.wait()
            peak = max(float(v) for v in (work / f"{batch}_memory.txt").read_text().splitlines())
            check(peak > 0, "No GPU usage reported")
            timing = dict(batch=number, queries=len(rows), seed=seed,
                          wall_seconds=round(elapsed, 2), peak_vram_mb=peak, gpu=gpu)
            complete = Path(tmp) / "complete"
            complete.mkdir()
            hashes = {}
            for row in rows:
                name = pdb_name(row)
                source = pred / name
                confidence(source.read_bytes())
                hashes[name] = digest(source)
                source.rename(complete / name)
            (complete / "record.json").write_text(json.dumps(dict(timing=timing, hashes=hashes)))
            complete.rename(dest)
    record = json.loads((dest / "record.json").read_text())
    files = [dest / pdb_name(r) for r in rows]
    check(all(digest(p) == record["hashes"][p.name] for p in files), f"Changed output in {batch}")
    return record["timing"], files


def export(work, timings, files, plan_hash):
    log = work / "timings.csv"
    write_csv(log, timings, list(timings[0]))
    tmp = work / "predictions.part"
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("plan.sha256", plan_hash + "\n")
        z.write(log, "timings.csv")
        for path in files:
            z.write(path, "pred/" + path.name)
    tmp.replace(work / "predictions.zip")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path, help="pilot.zip or production.zip")
    parser.add_argument("work", type=Path)
    parser.add_argument("--data", type=Path, help="Existing ColabFold parameter directory")
    parser.add_argument("--min-batches", type=int, default=1, help="Force extra reserve batches")
    args = parser.parse_args()
    check(version("colabfold") == CF_VERSION, f"Use ColabFold {CF_VERSION}")
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    plan_hash = digest(args.plan)
    lock = work / "plan.sha256"
    if lock.exists():
        check(lock.read_text().strip() == plan_hash, "Different input ZIP. Use a new directory.")
    else:
        check(not any(work.iterdir()), "Use an empty directory")
        lock.write_text(plan_hash + "\n")
    timings, files = [], []
    passed = 0
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        protocol, rows = inputs(args.plan, Path(tmp))
        pilot = protocol["mode"] == "pilot"
        target, size = (10, 10) if pilot else (100, 20)
        check(1 <= args.min_batches <= len(rows)//size, "Bad --min-batches")
        for b, start in enumerate(range(0, len(rows), size), 1):
            batch = rows[start:start+size]
            if passed >= target and b > args.min_batches and not (work / batch[0]["batch"]).exists():
                break
            timing, group = run_batch(work, Path(tmp)/"queries", batch, b, args.data)
            timings.append(timing)
            files.extend(group)
            passed += sum(confidence(p.read_bytes())[0] >= CUTOFF for p in group)
            print(f"Batch {b}: {passed} of {len(files)} pass the confidence filter", flush=True)
            export(work, timings, files, plan_hash)
    print(work / "predictions.zip")
    check(passed >= target, "Insufficient confidence-qualified frames. Review before proceeding.")


if __name__ == "__main__":
    main()
