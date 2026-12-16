"""Offline checks, no weights, GPU or trajectory downloads required."""
import tempfile
import unittest
import zipfile
from pathlib import Path

from common import SEED, SOURCE, check_pdb, sequence, timing_rows
from finish import select
from rebuild import merge
from sample import export


def model():
    atom = "ATOM      1 CA   THR A   1      -8.965 -14.287  -4.730  1.00  0.00            C\n"
    return "MODEL 1\n" + atom * 158 + "ENDMDL\n"


class WorkflowTests(unittest.TestCase):
    def test_input(self):
        self.assertEqual(len(sequence()), 158)
        for bad in [model().replace("ENDMDL", ""), model().replace("CA ", "N  ", 1),
                    "MODEL 1\nENDMDL\n", "MODEL 1\n" + model()]:
            with self.assertRaises(ValueError):
                check_pdb(bad.encode(), 1)

    def test_timing(self):
        with self.assertRaises(ValueError):
            timing_rows(b"chunk,frames,seed,wall_seconds,peak_vram_mb,gpu\n1,50,1,2,3,test\n", 50)

    def test_zip(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            target = root / "chunk_01/HPPK.pdb"
            target.parent.mkdir()
            target.write_text(model() * 10 + "END\n")
            export(root, [dict(chunk=1, frames=10, seed=SEED - 1, wall_seconds=1,
                               peak_vram_mb=1, gpu="fixture")], 10)
            archive = root / "chunks.zip"
            self.assertEqual(merge(archive, None, root / "out", smoke=True), 10)
            self.assertIn("MODEL 10\n", (root / "out" / SOURCE).read_text())
            with zipfile.ZipFile(archive, "a") as z:
                z.writestr("../unexpected", "x")
            with self.assertRaises(ValueError):
                merge(archive, None, root / "new", smoke=True)

    def test_shortfall(self):
        with self.assertRaises(ValueError):
            select(None, None, list(range(1, 500)), [])


if __name__ == "__main__":
    unittest.main()
