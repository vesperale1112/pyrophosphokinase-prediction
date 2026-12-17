"""Shared AF-Cluster protocol and file checks. Python 3.11+."""
import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FASTA = ROOT / "data/raw/HPPK.fasta"
AF_REV = "6b22451c5a9def576f43824bb5573a9c1faf6c55"
CF_VERSION = "1.6.3"
CUTOFF = 50.0
SEED = 20261217
PILOT_SEED = 42
FIELDS = "candidate_rank batch job cluster_ind homologs seed smoke_overlap".split()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def sequence():
    lines = FASTA.read_text().splitlines()
    seq = "".join(lines[1:])
    check(len(seq) == 158 and lines[0].startswith(">") and
          set(seq) <= set("ACDEFGHIKLMNPQRSTVWY"), "Expected mature HPPK FASTA")
    return seq


def read_csv(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def query_path(row):
    return f"queries/{row['batch']}/{row['job']}.a3m"


def pdb_name(row):
    return (f"{row['job']}_unrelaxed_rank_001_alphafold2_ptm_model_1_"
            f"seed_{int(row['seed']):03d}.pdb")


def inputs(path, dest=None):
    """Read only whitelisted members. Never extract arbitrary archive paths."""
    with zipfile.ZipFile(path) as z:
        protocol = json.loads(z.read("protocol.json"))
        rows = read_csv(z.read("selection.csv"))
        pilot = protocol["mode"] == "pilot"
        n, batch_size, seed = (10, 10, PILOT_SEED) if pilot else (200, 20, SEED)
        check(protocol["mode"] in {"pilot", "production"} and len(rows) == n,
              "Wrong sampling plan")
        smoke = set(protocol["pilot_clusters"])
        check(len(smoke) == 10 and len({r["job"] for r in rows}) == n, "Duplicate jobs")
        expected = {"selection.csv", "protocol.json"}
        seq = sequence()
        for rank, row in enumerate(rows, 1):
            cluster = int(row["cluster_ind"])
            check(cluster >= 0 and row["job"] == f"HPPK_{cluster:03d}" and
                  int(row["candidate_rank"]) == rank and int(row["seed"]) == seed and
                  row["batch"] == f"batch_{(rank-1)//batch_size+1:02d}" and
                  (cluster in smoke) == pilot, f"Invalid plan at rank {rank}")
            name = query_path(row)
            expected.add(name)
            check(z.getinfo(name).file_size < 32_000_000, f"Oversized {name}")
            data = z.read(name)
            lines = data.decode().splitlines()
            check(lines[0].startswith(">") and lines[1] == seq and
                  sum(s.startswith(">") for s in lines) == int(row["homologs"]) + 1,
                  f"Alignment mismatch: {name}")
            if dest:
                p = dest / name
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_bytes(data)
        check(len(z.namelist()) == len(expected) and set(z.namelist()) == expected,
              "Unexpected or duplicate input ZIP members")
    return protocol, rows


def confidence(data):
    """Keep the AF2 0–100 B-factor convention, converting normalized inputs once."""
    lines = data.decode("ascii").splitlines()
    atoms = [i for i, s in enumerate(lines) if s.startswith(("ATOM  ", "HETATM"))]
    ca = [i for i in atoms if lines[i][12:16].strip() == "CA"]
    check(len(ca) == 158, "Expected 158 C-alpha atoms")
    values = {i: float(lines[i][60:66]) for i in atoms}
    check(all(0 <= v <= 100 for v in values.values()), "Invalid B-factor")
    scale = 100 if max(values.values()) <= 1 else 1
    for i in atoms:
        s = lines[i]
        if scale == 100:
            s = s[:60] + f"{values[i]*scale:6.2f}" + s[66:]
        lines[i] = s[:21] + "A" + s[22:]
    avg = sum(values[i] * scale for i in ca) / len(ca)
    return avg, ("\n".join(lines) + "\n").encode("ascii")
