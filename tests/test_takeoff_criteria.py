"""Unit tests for postProcess/takeoff_criteria.py on a synthetic log.

    python3 -m unittest discover -s tests -p 'test_takeoff_criteria.py'
"""

import math
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "postProcess"))
import takeoff_criteria as tc  # noqa: E402

HEADER = ("Level 10 tmax 3 We 1 Oh 1.5 Ec 0 Ohg 1e-05 hstar 0.004 Ldomain 4 "
          "fErr 0.001 VelErr 0.01 KErr 0.01 AErr 0.001")
COLUMNS = "i dt t ke Vcm Xcm hmin rfoot cells wall state mgp mgpf mgu rfoot3"


def synthetic(t):
    """Contact from t = 0.1 to t = 1.1 with a half-sine force.

    V_cm rises from -1 to +0.5 while in contact; the gap closes to 2 Delta
    and reopens linearly after t = 1.1."""
    delta = 4/2**10
    if t < 0.1:
        vcm, h = -1., 0.02 - (0.02 - 2*delta)*t/0.1
    elif t < 1.1:
        vcm, h = -1. + 1.5*(1 - math.cos(math.pi*(t - 0.1)))/2, 2*delta
    else:
        vcm, h = 0.5, 2*delta + 0.5*(t - 1.1)
    rfoot3 = 0.3 if h < 3*delta else 0.
    return vcm, h, rfoot3


class CriteriaTests(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        run = Path(self.tmp.name)
        lines = [HEADER, COLUMNS]
        for k in range(3001):
            t = k*1e-3
            vcm, h, r3 = synthetic(t)
            lines.append(f"{k} 0.001 {t:.6f} 1 {vcm:.9g} 1 {h:.9g} 0 100 0 0 "
                         f"1 0 10 {r3:g}")
        (run / "log").write_text("\n".join(lines) + "\n")
        self.result = tc.analyse(run, 0.02)

    def tearDown(self):
        self.tmp.cleanup()

    def test_grid_threshold_and_fixed_threshold(self):
        delta = self.result["delta"]
        self.assertAlmostEqual(delta, 4/1024)
        # The gap never falls below 0.004 < 2 Delta: hstar never fires.
        self.assertEqual(self.result["hstar"], (-1., -1.))
        touch, off = self.result["3*Delta"]
        self.assertGreater(touch, 0.05)
        self.assertLess(touch, 0.1)
        # Gap exceeds 3 Delta when 0.5 (t - 1.1) > Delta.
        self.assertAlmostEqual(off, 1.1 + delta/0.5, delta=2e-3)

    def test_force_criterion_brackets_contact(self):
        touch, off = self.result["force"]
        self.assertGreater(touch, 0.1)
        self.assertLess(touch, 0.15)
        # The smoothed force decays over the 17-sample window after t = 1.1.
        self.assertGreater(off, 1.08)
        self.assertLess(off, 1.13)
        self.assertAlmostEqual(self.result["force_peak"],
                               4*math.pi/3*1.5*math.pi/2, delta=0.05)

    def test_footprint_criterion(self):
        _, off = self.result["vcm+foot3"]
        delta = self.result["delta"]
        self.assertAlmostEqual(off, 1.1 + delta/0.5, delta=2e-3)


if __name__ == "__main__":
    unittest.main()
