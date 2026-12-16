"""Prepare HPPK inputs, run seeded IDPFold2 chunks and export a portable ZIP."""
import argparse
import csv
import json
import os
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

from common import HERE, IDP, IDP_REV, SEED, check_pdb, digest, require, sequence, timing_rows, weight


def prepare(repo, work, frames, start_seed):
    rev = subprocess.check_output(["git", "-C", repo, "rev-parse", "HEAD"], text=True)
    require(rev.strip() == IDP_REV, f"Expected IDPFold2 revision {IDP_REV}")
    work.mkdir(exist_ok=True, parents=True)
    config = work / "sampling.json"
    expected = {"sequence": sequence(), "frames": frames, "revision": IDP_REV, "seed": start_seed}
    if config.exists():
        require(json.loads(config.read_text()) == expected, "Use a fresh sampling directory")
    else:
        require(not any(work.iterdir()), "Use an empty sampling directory")
        config.write_text(json.dumps(expected))
    csv_path = work / "HPPK.csv"
    csv_path.write_text("test_case,sequence\nHPPK," + expected["sequence"] + "\n")
    return csv_path


def sample_chunk(work, index, frames, ckpt, csv_path, env, start_seed):
    folder = work / f"chunk_{index:02d}"
    folder.mkdir(exist_ok=True)
    pdb = folder / "HPPK.pdb"
    record = folder / "timing.json"
    seed = start_seed + index - 1
    if record.exists():
        row = json.loads(record.read_text())
        require(row.pop("sha256") == digest(pdb), f"Changed file: {pdb}")
        check_pdb(pdb.read_bytes(), frames)
        return row
    gpu, = subprocess.check_output(["nvidia-smi", "--query-gpu=name",
                                    "--format=csv,noheader"], text=True).strip().splitlines()
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        args = [sys.executable, HERE / "run_chunk.py", "prefix=HPPK",
                f'ckpt_dir="{ckpt}"', f'csv_dir="{csv_path}"',
                f'plm_emb_dir="{work / "embedding"}"', f'logging_dir="{tmp}"',
                f"nsamples={frames}", "max_batch_length=316", "num_workers=0", f"seed={seed}"]
        log = folder / "memory_mib.txt"
        with log.open("w") as stream:
            monitor = subprocess.Popen(["nvidia-smi", "--query-gpu=memory.used",
                                        "--format=csv,noheader,nounits", "-l", "1"], stdout=stream)
            try:
                start = time.perf_counter()
                subprocess.run(args, env=dict(env, HPPK_SEED=str(seed), PYTHONHASHSEED=str(seed)),
                               check=True)
                elapsed = time.perf_counter() - start
            finally:
                monitor.terminate()
                monitor.wait()
        source, = Path(tmp).glob("HPPK_INF_*/samples/HPPK.pdb")
        check_pdb(source.read_bytes(), frames)
        peak = max(float(line) for line in log.read_text().splitlines() if line.strip())
        source.replace(pdb)
    row = dict(chunk=index, frames=frames, seed=seed, wall_seconds=round(elapsed, 2),
               peak_vram_mb=peak, gpu=gpu)
    temp = record.with_suffix(".tmp")
    temp.write_text(json.dumps(dict(row, sha256=digest(pdb))))
    temp.replace(record)
    return row


def export(work, rows, frames):
    log = work / "colab_timings.csv"
    with log.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    timing_rows(log.read_bytes(), frames)
    archive = work / "chunks.zip"
    tmp = archive.with_suffix(".part")
    with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
        z.write(log, log.name)
        for i in range(1, len(rows) + 1):
            rel = f"chunk_{i:02d}/HPPK.pdb"
            z.write(work / rel, rel)
    tmp.replace(archive)
    print(digest(archive), archive)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path, help="Pinned IDPFold2 checkout")
    parser.add_argument("work", type=Path)
    parser.add_argument("--ckpt", type=Path)
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--smoke-seed", type=int, default=SEED - 1)
    parser.add_argument("--chunks", type=int, default=11)
    args = parser.parse_args()
    work = args.work.resolve()
    frames, chunks = (10, 1) if args.smoke else (50, args.chunks)
    require(args.smoke or 10 <= chunks <= 199, "Use 10 to 199 chunks")
    start_seed = args.smoke_seed if args.smoke else SEED
    require(0 <= start_seed < 2**32, "Invalid seed")
    csv_path = prepare(args.repo, work, frames, start_seed)
    ckpt = weight(IDP, args.ckpt, work)
    env = dict(os.environ, IDP_REPO=str(args.repo.resolve()), OMP_NUM_THREADS="2")
    embedding = work / "embedding"
    if not (embedding / "HPPK.pt").exists():
        with tempfile.TemporaryDirectory(dir=work) as tmp:
            subprocess.run([sys.executable, HERE / "run_chunk.py", "--embed", csv_path, tmp],
                           env=env, check=True)
            embedding.mkdir(exist_ok=True)
            (Path(tmp) / "HPPK.pt").replace(embedding / "HPPK.pt")
    rows = [sample_chunk(work, i, frames, ckpt, csv_path, env, start_seed)
            for i in range(1, chunks + 1)]
    export(work, rows, frames)


if __name__ == "__main__":
    main()
