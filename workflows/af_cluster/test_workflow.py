"""Offline unit tests. Run with the AF-Cluster preparation environment."""
import unittest

from common import confidence, pdb_name
from finish import select
from predict import command
from prepare import choose


def pdb(value):
    line = "ATOM      1  CA  THR B   1       0.000   0.000   0.000  1.00"
    return ((line + f"{value:6.2f}           C\n") * 158).encode()


class WorkflowTests(unittest.TestCase):
    def test_disjoint_selection(self):
        rows = [dict(cluster_ind=i, size=i+3) for i in range(220)]
        pilot = {r["cluster_ind"] for r in choose(rows, 10, 42)}
        prod = choose(rows, 200, 123, pilot)
        self.assertEqual(prod, choose(rows, 200, 123, pilot))
        self.assertFalse(pilot.intersection(r["cluster_ind"] for r in prod))
        self.assertEqual(len({r["cluster_ind"] for r in prod}), 200)

    def test_scale_and_chain(self):
        for value in (0.5, 50):
            mean, data = confidence(pdb(value))
            self.assertEqual(mean, 50)
            self.assertEqual(data[21:22], b"A")
            self.assertEqual(float(data[60:66]), 50)
        for invalid in (pdb(110), pdb(-1), pdb(float("nan")), b"END\n"):
            with self.assertRaises(ValueError):
                confidence(invalid)

    def test_qc_replacement_preserves_order(self):
        rows = [dict(job=i) for i in range(5)]
        chosen = select(rows, {1, 3, 4, 5}, 3)
        self.assertEqual([r["job"] for r in chosen], [0, 2, 3])
        self.assertEqual(rows[1]["status"], "qc_failure")
        self.assertEqual(rows[-1]["status"], "reserve")

    def test_model(self):
        cmd = command("queries", "pred", 42, None)
        self.assertIn("alphafold2_ptm", cmd)
        self.assertNotIn("--templates", cmd)
        self.assertTrue(pdb_name(dict(job="HPPK_001", seed=42)).endswith("_seed_042.pdb"))


if __name__ == "__main__":
    unittest.main()
