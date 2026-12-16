"""Merge a sampling ZIP, reconstruct with CG2ALL and export the raw ensemble."""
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

from common import CG, SOURCE, check_pdb, digest, require, timing_rows, weight


def merge(archive, timings, run, smoke=False):
    size = 10 if smoke else 50
    with zipfile.ZipFile(archive) as z:
        data = timings.read_bytes() if timings else z.read("colab_timings.csv")
        rows = timing_rows(data, size)
        require(len(rows) == 1 if smoke else len(rows) >= 10, "Unexpected chunk count")
        paths = [f"chunk_{i:02d}/HPPK.pdb" for i in range(1, len(rows) + 1)]
        names = [n for n in z.namelist() if not n.endswith("/")]
        require(len(names) == len(set(names)) and set(names) - {"colab_timings.csv"} ==
                set(paths), "Missing, duplicate or unexpected ZIP members")
        if timings and "colab_timings.csv" in names:
            require(timing_rows(z.read("colab_timings.csv"), size) == rows, "Conflicting logs")
        target = run / SOURCE
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("x", newline="\n") as stream:
            for index, path in enumerate(paths):
                require(z.getinfo(path).file_size < 4_000_000, f"Oversized member {path}")
                stream.write(check_pdb(z.read(path), size, index * size))
            stream.write("END\n")
    (run / "colab_timings.csv").write_bytes(data)
    return size * len(rows)


def reconstruct(run, n, ckpt):
    import mdtraj as md

    work = run / "cg"
    work.mkdir()
    ca = md.load(str(run / SOURCE))
    require((ca.n_frames, ca.n_atoms) == (n, 158), "Unexpected input dimensions")
    ca[0].save_pdb(str(work / "ca.pdb"))
    ca.save_dcd(str(work / "ca.dcd"))
    converter = Path(sys.executable).with_name("convert_cg2all")
    # Linux multiprocessing socket names must be short, even in deep WSL paths.
    with tempfile.TemporaryDirectory(dir="/dev/shm") as ipc:
        subprocess.run([converter, "-p", "ca.pdb", "-d", "ca.dcd", "-o", "aa.dcd",
                        "-opdb", "aa.pdb", "--ckpt", ckpt, "--standard-name",
                        "--batch", "1", "--proc", "1", "--device", "cpu"],
                       cwd=work, check=True, env=dict(os.environ, OMP_NUM_THREADS="2",
                                                     TMPDIR=ipc, TEMP=ipc, TMP=ipc))
    aa = md.load(str(work / "aa.dcd"), top=str(work / "aa.pdb"))
    require(aa.n_frames == n, "Truncated CG2ALL output")
    dest = run / "frames/idpfold2"
    dest.mkdir(parents=True)
    with (run / "sources.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["frame", "source", "model_1based"])
        for i, frame in enumerate(aa, 1):
            name = f"idpfold2_frame_{i:04d}.pdb"
            frame.save_pdb(str(dest / name))
            writer.writerow([name, SOURCE.as_posix(), i])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("run", type=Path, help="New output directory")
    parser.add_argument("--timings", type=Path, help="Separate CSV for older ZIPs")
    parser.add_argument("--ckpt", type=Path)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    run = args.run.resolve()
    run.mkdir(parents=True)
    n = merge(args.archive, args.timings, run, args.smoke)
    ckpt = weight(CG, args.ckpt, run)
    start = time.perf_counter()
    # The pinned MDTraj DCD extension requires ASCII filenames.
    os.chdir(run)
    reconstruct(Path("."), n, ckpt)
    report = {"seconds": round(time.perf_counter() - start, 2),
              "frames": n, "sha256": digest(run / SOURCE)}
    (run / "rebuild.json").write_text(json.dumps(report, indent=2) + "\n")
    print(report)


if __name__ == "__main__":
    main()
