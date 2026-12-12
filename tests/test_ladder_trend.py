"""Unit tests for postProcess/ladder_trend.py on synthetic runs.

    python3 -m unittest discover -s tests -p 'test_ladder_trend.py'
"""

import contextlib
import io
import math
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "postProcess"))
import ladder_trend as lt  # noqa: E402
import takeoff_criteria as tc  # noqa: E402

COLS = "i dt t ke Vcm Xcm hmin rfoot cells wall state mgp mgpf mgu rfoot3"


def make_run(root, name, oh, ec, outcome=None, state=1, vcm_end=-0.2,
             level=10, open_flag=1):
    d = Path(root) / name
    d.mkdir()
    header = (f"Level {level} tmax 10 We 1 Oh {oh} Ec {ec} Ohg 1e-05 "
              f"hstar 0.0117188 Ldomain 4 fErr 0.001 VelErr 0.01 KErr 0.01 "
              f"AErr 0.001 open {open_flag}")
    lines = [header, COLS]
    delta = 4/2**level
    for k in range(3001):
        t = k*1e-3
        if outcome == "bounce":
            if t < 0.1:
                v, h = -1., 0.02
            elif t < 1.1:
                v, h = -1. + 1.5*(1 - math.cos(math.pi*(t - 0.1)))/2, 2*delta
            else:
                v, h = 0.5, 2*delta + 0.5*(t - 1.1)
            st = 2 if t > 1.1 + 2*delta else 1
        else:
            v, h, st = vcm_end, 2*delta, state
        r3 = 0.3 if h < 3*delta else 0.
        lines.append(f"{k} 0.001 {t:.6f} 1 {v:.9g} 1 {h:.9g} 0 100 0 {st} 1 0 "
                     f"10 {r3:g}")
    (d / "log").write_text("\n".join(lines) + "\n")
    if outcome is not None:
        (d / "takeoff-summary.dat").write_text(
            "Oh Ec level hstar t_touch t_off t_c vcm_off vcm_end hmin_min "
            "hmin_off_cells t_end outcome\n"
            f"{oh} {ec} {level} 0.0117 0.1 1.1 1.0 "
            f"{0.5 if outcome == 'bounce' else 0} 0.5 0.007 3 3 {outcome}\n")
    return str(d)


class LadderTests(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def run_main(self, dirs, *extra):
        out = io.StringIO()
        with contextlib.redirect_stdout(out), \
                contextlib.redirect_stderr(io.StringIO()):
            code = lt.main(dirs + ["--out", self.root + "/out", "--no-plot",
                                   *extra])
        return code, out.getvalue()

    def test_provisional_outcomes(self):
        r1 = lt.read_run(make_run(self.root, "a", 1.5, 0, state=1, vcm_end=0.1), 0.002)
        r2 = lt.read_run(make_run(self.root, "b", 2.0, 0, state=1, vcm_end=-0.1), 0.002)
        r3 = lt.read_run(make_run(self.root, "c", 1.2, 0, state=2, vcm_end=0.2), 0.002)
        self.assertEqual(r1["outcome"], "rising-in-contact")
        self.assertEqual(r2["outcome"], "undetermined")
        self.assertEqual(r3["outcome"], "takeoff-detected")
        self.assertFalse(r1["final"])

    def test_final_bounce_has_takeoff_times(self):
        r = lt.read_run(make_run(self.root, "a", 1.5, 0, outcome="bounce"), 0.002)
        self.assertTrue(r["final"])
        self.assertGreater(r["T_foot"], 0.9)
        self.assertLess(r["T_foot"], 1.1)

    def test_provisional_never_closes_final_bracket(self):
        dirs = [make_run(self.root, "a", 1.5, 0, state=1, vcm_end=0.1),
                make_run(self.root, "b", 2.0, 0, outcome="no-bounce-arrested")]
        runs = [lt.read_run(d, 0.002) for d in dirs]
        self.assertFalse(lt.closed(lt.bracket(runs)))
        self.assertTrue(lt.closed(lt.bracket(runs, provisional=True)))

    def test_ratio_and_alpha(self):
        alpha = 0.5
        oh0 = (1.5, 2.0)
        dirs = [make_run(self.root, "a", oh0[0], 0, outcome="bounce"),
                make_run(self.root, "b", oh0[1], 0, outcome="no-bounce-arrested")]
        s = math.sqrt(1 + alpha*2)
        dirs += [make_run(self.root, "c", oh0[0]*s, 2, outcome="bounce"),
                 make_run(self.root, "d", oh0[1]*s, 2, outcome="no-takeoff-by-tmax")]
        runs = [lt.read_run(d, 0.002) for d in dirs]
        by = {}
        for r in runs:
            by.setdefault(r["Ec"], []).append(r)
        b = {ec: lt.bracket(rs) for ec, rs in by.items()}
        self.assertTrue(b[2.][2])  # tmax-limited
        ratios = lt.ratio_table(b)
        self.assertAlmostEqual(ratios[1][1], s)
        self.assertAlmostEqual(lt.fit_alpha(ratios), alpha)

    def test_alpha_needs_two_closed_brackets(self):
        dirs = [make_run(self.root, "a", 1.5, 0, outcome="bounce"),
                make_run(self.root, "b", 2.0, 0, outcome="no-bounce-arrested"),
                make_run(self.root, "c", 2.0, 1, state=1, vcm_end=-0.1)]
        code, out = self.run_main(dirs)
        self.assertEqual(code, 0)
        self.assertIn("alpha - (needs", out)

    def test_mixed_levels_or_boundaries_refused(self):
        dirs = [make_run(self.root, "a", 1.5, 0, level=10),
                make_run(self.root, "b", 1.5, 0, level=9)]
        code, _ = self.run_main(dirs)
        self.assertEqual(code, 2)
        d3 = make_run(self.root, "c", 1.7, 0, level=10, open_flag=0)
        code, _ = self.run_main([dirs[0], d3])
        self.assertEqual(code, 2)
        code, _ = self.run_main(dirs, "--level", "10")
        self.assertEqual(code, 0)


if __name__ == "__main__":
    unittest.main()
