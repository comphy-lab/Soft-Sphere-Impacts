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
        # Absolute take-off time: gap exceeds 3 cells at t = 1.1 + 2 Delta.
        self.assertAlmostEqual(r["T_foot"], 1.1 + 2*4/1024, delta=2e-3)
        self.assertGreater(r["T_force"], 1.0)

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
        # Asymmetric endpoint bounds; Ec = 0 is exactly 1.
        self.assertEqual(ratios[0][1:], (1., 1., 1.))
        self.assertAlmostEqual(ratios[1][2], oh0[0]*s/oh0[1])
        self.assertAlmostEqual(ratios[1][3], oh0[1]*s/oh0[0])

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


class ReviewFixTests(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def test_stale_summary_after_restart_is_not_final(self):
        d = Path(make_run(self.root, "a", 1.5, 0, outcome="no-takeoff-by-tmax"))
        # A restart extends the run past the summary's t_end = 3.
        with open(d / "log", "a") as fh:
            for k in range(2990, 3500):
                fh.write(f"{k} 0.001 {k*1e-3:.6f} 1 0.05 1 0.007 0 100 0 1 1 0 10 0.3\n")
        r = lt.read_run(d, 0.002)
        self.assertFalse(r["final"])
        self.assertEqual(r["outcome"], "rising-in-contact")

    def test_restart_records_replace_old_tail(self):
        d = Path(make_run(self.root, "a", 1.5, 0, state=1, vcm_end=-0.2))
        with open(d / "log", "a") as fh:
            for k in range(2000, 2100):
                fh.write(f"{k} 0.001 {k*1e-3:.6f} 1 0.3 1 0.007 0 100 0 1 1 0 10 0.3\n")
        _, cols = tc.read_log(d)
        self.assertAlmostEqual(cols["t"][-1], 2.099)
        self.assertTrue(all(b > a for a, b in zip(cols["t"], cols["t"][1:])))
        self.assertAlmostEqual(cols["Vcm"][-1], 0.3)

    def test_manifest_disagreement_skips_run(self):
        d = Path(make_run(self.root, "a", 1.5, 0))
        (d / "manifest.json").write_text(
            '{"compile_command": "qcc -DOPEN_BOUNDARIES x.c", "arguments": ["1.5"]}')
        (d / "manifest-restart-1.json").write_text(
            '{"compile_command": "qcc x.c", "arguments": ["1.5"]}')
        with self.assertRaises(ValueError):
            lt.read_run(d, 0.002)

    def test_other_conventions_refused(self):
        a = make_run(self.root, "a", 1.5, 0)
        b = Path(make_run(self.root, "b", 1.7, 0))
        log = (b / "log").read_text().replace("Ldomain 4", "Ldomain 2", 1)
        (b / "log").write_text(log)
        out = io.StringIO()
        with contextlib.redirect_stdout(out), contextlib.redirect_stderr(io.StringIO()):
            code = lt.main([a, str(b), "--out", self.root + "/o", "--no-plot"])
        self.assertEqual(code, 2)

    def test_tie_prefers_arrest_over_tmax(self):
        runs = [lt.read_run(make_run(self.root, n, 2.0, 0, outcome=o), 0.002)
                for n, o in (("a", "no-takeoff-by-tmax"), ("b", "no-bounce-arrested"))]
        for order in (runs, runs[::-1]):
            self.assertFalse(lt.bracket(order)[2])

    def test_summary_lagging_by_one_step_is_stale(self):
        d = Path(make_run(self.root, "a", 1.5, 0, outcome="bounce"))
        with open(d / "log", "a") as fh:
            fh.write("3001 0.001 3.001 1 0.5 1 0.5 0 100 0 2 1 0 10 0\n")
        self.assertFalse(lt.read_run(d, 0.002)["final"])

    def test_newer_restart_manifest_makes_summary_stale(self):
        import os, time
        d = Path(make_run(self.root, "a", 1.5, 0, outcome="bounce"))
        m = d / "manifest-restart-x.json"
        m.write_text('{"compile_command": "", "arguments": []}')
        later = time.time() + 10
        os.utime(m, (later, later))
        self.assertFalse(lt.read_run(d, 0.002)["final"])

    def test_fallback_summary_one_step_late_is_final(self):
        d = Path(make_run(self.root, "a", 1.5, 0, outcome="no-takeoff-by-tmax"))
        text = (d / "takeoff-summary.dat").read_text().replace(" 3 3 no-", " 3 3.0005 no-")
        (d / "takeoff-summary.dat").write_text(text)
        self.assertTrue(lt.read_run(d, 0.002)["final"])

    def test_log_newer_than_summary_is_stale(self):
        import os, time
        d = Path(make_run(self.root, "a", 1.5, 0, outcome="bounce"))
        later = time.time() + 10
        os.utime(d / "log", (later, later))
        self.assertFalse(lt.read_run(d, 0.002)["final"])

    def test_flag_order_change_is_detected(self):
        d = Path(make_run(self.root, "a", 1.5, 0))
        (d / "manifest.json").write_text(
            '{"compile_command": "qcc -DLDOMAIN=4 -DLDOMAIN=2 x.c", "arguments": []}')
        (d / "manifest-restart-1.json").write_text(
            '{"compile_command": "qcc -DLDOMAIN=2 -DLDOMAIN=4 x.c", "arguments": []}')
        with self.assertRaises(ValueError):
            lt.read_run(d, 0.002)

    def test_zero_baseline_gives_infinite_upper_bound(self):
        b = {0.: (0., 1., False, True), 1.: (1., 2., False, True)}
        ratios = lt.ratio_table(b)
        self.assertTrue(math.isinf(ratios[1][3]))

    @unittest.skipUnless(__import__("importlib").util.find_spec("matplotlib"),
                         "matplotlib not installed")
    def test_infinite_bound_plots(self):
        ratios = [(0., 1., 1., 1.), (1., 3., 1., math.inf)]
        made = lt.plot(Path(self.root), ratios, None, [])
        self.assertIn("ladder_ratio.png", made)
        self.assertGreater((Path(self.root) / "ladder_ratio.png").stat().st_size, 1000)

    @unittest.skipUnless(__import__("importlib").util.find_spec("matplotlib"),
                         "matplotlib not installed")
    def test_negative_alpha_domain_does_not_crash(self):
        dirs = [make_run(self.root, "a", 2.0, 0, outcome="bounce"),
                make_run(self.root, "b", 2.2, 0, outcome="no-bounce-arrested"),
                make_run(self.root, "c", 1.0, 1, outcome="bounce"),
                make_run(self.root, "d", 1.1, 1, outcome="no-bounce-arrested"),
                make_run(self.root, "e", 1.0, 2, outcome="bounce")]
        err = io.StringIO()
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(err):
            code = lt.main(dirs + ["--out", self.root + "/o"])
        self.assertEqual(code, 0)
        self.assertIn("outside the model", err.getvalue())


if __name__ == "__main__":
    unittest.main()
