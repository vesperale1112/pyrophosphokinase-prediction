"""Shared input checks for the HPPK IDPFold2 handoff (Python 3.11)."""
import csv
import hashlib
import io
import math
import shutil
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = Path("HPPK_INF_colab/samples/HPPK.pdb")
SEED = 20261216
IDP_REV = "be66d6ea280e140c87eeac61d6c7d4b33230c310"
IDP = "IDPFold2_ema_0.999_260114.pth"
CG = "CalphaBasedModel.ckpt"
WEIGHTS = {
    IDP: (f"https://zenodo.org/records/18239596/files/{IDP}?download=1",
          "md5", "2b17b791758aa71e434a5d5f71bb6ce1"),
    CG: (f"https://huggingface.co/spaces/huhlim/cg2all/resolve/main/model/{CG}",
         "sha256", "c00cc1cc002c9db1aeb2a62558edd9948b783568f54cb1fa12584b2bed22e00c"),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def weight(name, supplied, work):
    url, algorithm, expected = WEIGHTS[name]
    target = supplied.resolve() if supplied else work / name
    if not supplied and not target.exists():
        tmp = target.with_suffix(".part")
        with urlopen(url, timeout=120) as response, tmp.open("wb") as stream:
            shutil.copyfileobj(response, stream)
        require(digest(tmp, algorithm) == expected, f"Download failed checksum: {name}")
        tmp.replace(target)
    else:
        require(digest(target, algorithm) == expected, f"Incorrect weight: {target}")
    return target


def sequence():
    lines = (ROOT / "data/raw/HPPK.fasta").read_text().splitlines()
    seq = "".join(lines[1:]).strip()
    require(lines[0].startswith(">") and len(seq) == 158 and
            set(seq) <= set("ACDEFGHIKLMNPQRSTVWY"), "Expected one mature HPPK sequence")
    return seq


def check_pdb(data, count, offset=0):
    """Validate MODEL boundaries and C-alpha counts before renumbering."""
    out = []
    models, atoms = 0, None
    for line in data.decode("ascii").splitlines():
        if line.startswith("MODEL"):
            require(atoms is None, "Nested MODEL")
            models += 1
            atoms = 0
            line = f"MODEL {offset + models}"
        elif line.startswith("ENDMDL"):
            require(atoms == 158, f"Invalid C-alpha count in model {models}: {atoms}")
            atoms = None
        elif line.startswith(("ATOM", "HETATM")):
            require(atoms is not None and line[12:16].strip() == "CA", "Expected CA only")
            atoms += 1
        elif line.strip() == "END":
            continue
        out.append(line + "\n")
    require(models == count and atoms is None, f"Expected {count} complete models, saw {models}")
    return "".join(out)


def timing_rows(data, frames):
    rows = list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))
    require(rows and len(rows) * frames <= 9950, "Invalid chunk count")
    first = int(rows[0]["seed"]) if frames == 10 else SEED
    require(0 <= first < 2**32, "Invalid seed")
    for i, row in enumerate(rows, 1):
        require((int(row["chunk"]), int(row["frames"]), int(row["seed"])) ==
                (i, frames, first + i - 1), f"Timing mismatch at chunk {i}")
        for key in ("wall_seconds", "peak_vram_mb"):
            value = float(row[key])
            require(math.isfinite(value) and value > 0, f"Bad {key} at chunk {i}")
        require(row["gpu"].strip(), "Missing GPU name")
    return rows
