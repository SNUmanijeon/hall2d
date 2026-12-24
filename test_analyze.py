"""Analytic checks for the metrics used in Figs. 2–4 comparisons."""
import unittest

import numpy as np

from analyze import center, compare, diagnostics, modes


class AnalysisTests(unittest.TestCase):
    def test_center(self):
        for n in (4, 5):
            y, x = np.indices((n, n)) - (n-1)/2
            self.assertEqual(center(x + 2*y + 6), 6.)

    def test_modes(self):
        y, x = np.indices((100, 100)) - 49.5
        # Along the sampled circle the dipole is 0.3 cos(theta).
        dipole = modes(1 + .01*x)
        self.assertAlmostEqual(dipole["m1"], .15)
        self.assertAlmostEqual(dipole["m4"], 0.)
        self.assertIsNone(dipole["m4_angle_deg"])
        self.assertGreater(dipole["c4"], .1)
        clover = modes(1 + .2*np.cos(4*(np.arctan2(y, x) + np.deg2rad(17))))
        self.assertAlmostEqual(clover["m1"], 0.)
        self.assertAlmostEqual(clover["m4"], .1, delta=.0002)
        self.assertAlmostEqual(clover["m4_angle_deg"], -17., delta=.01)
        self.assertAlmostEqual(clover["c4"], 0.)

    def test_clockwise(self):
        y, x = np.indices((5, 5)) - 2.
        r = np.hypot(x, y)
        r[2, 2] = 1.
        a = dict(ne=1 + .1*x, phi=r, Te=r, x_m=x, y_m=y, ue=y/r, ve=-x/r)
        result = diagnostics("energy", 1, -100, 5, a)
        self.assertAlmostEqual(result["utheta_m_s"], -1.)
        self.assertAlmostEqual(result["centroid_x_m"], .2)
        self.assertAlmostEqual(result["centroid_y_m"], 0.)

    def test_saturated_panel(self):
        sim = np.full((3, 3), 6.)
        paper = np.full((64, 64), 4.5)
        diag = dict(case="energy", t_us=3, ne_center=6., ne_mean=6., ne_peak=6.)
        ref = dict(lo=0., hi=4.5, step=.5, center=4.5, mean=4.5, peak=4.5)
        result = compare(diag, "ne", sim, ref, paper)
        self.assertAlmostEqual(result["display_rmse"], 0.)
        self.assertAlmostEqual(result["raw_rmse"], 1.5)


if __name__ == "__main__":
    unittest.main()
