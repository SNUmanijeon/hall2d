"""Exercise the saved solver fields and two independent budget checks."""
import csv
from pathlib import Path
import subprocess
import tempfile
import unittest
import numpy as np

from analyze import read_state
from verify import poisson_residual


class CLITests(unittest.TestCase):
    def test_snapshot_and_budget(self):
        with tempfile.TemporaryDirectory() as tmp:
            cmd = ["build/hall2d", "--end-us", "0.003", "--every-us", "0.002",
                   "--out", tmp, "--seed", "0.0001"]
            subprocess.run(cmd, capture_output=True, check=True)
            paths = sorted(Path(tmp).glob("state_*.csv"))
            self.assertEqual(len(paths), 3)
            for path, time in zip(paths, (0., .002, .003)):
                t, b, length, a = read_state(path)
                self.assertEqual(t, time)
                self.assertEqual(b, -100.)
                self.assertAlmostEqual(length, .008)
                self.assertAlmostEqual(a["ni"].mean()*1e-15, 2.8)
                self.assertLess(poisson_residual(a), 1e-8)
                if t == 0:
                    np.testing.assert_allclose(a["ne"], a["ni"]*1e-15)
                    self.assertAlmostEqual(np.ptp(a["ne"]), .00056, delta=1e-6)
                else:
                    self.assertGreater(a["phi"].max(), 0.)
            check = subprocess.run(["build/work", *paths], check=True,
                                   capture_output=True, text=True)
            rows = list(csv.DictReader(check.stdout.splitlines()))
            self.assertEqual(len(rows), 3)
            self.assertEqual(float(rows[0]["difference"]), 0.)
            for row in rows:
                self.assertAlmostEqual(float(row["rate"]),
                                       3 + float(row["cell_work"]) - float(row["wall_loss"]),
                                       delta=1e-5)
            self.assertNotEqual(subprocess.run(cmd, capture_output=True).returncode, 0)

    def test_reject_invalid_settings(self):
        for option in [["--n", "2"], ["--seed", "-1"], ["--n0", "nan"], ["--cfl", ".9"]]:
            rc = subprocess.run(["build/hall2d", *option], capture_output=True).returncode
            self.assertNotEqual(rc, 0)
