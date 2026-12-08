"""Unit tests for postProcess/takeoff.py on synthetic summaries.

    python3 -m unittest discover -s tests -p 'test_takeoff_py.py'
"""

import contextlib
import io
import math
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "postProcess"))
import takeoff  # noqa: E402


def write_run(root, name, oh, ec, level, outcome, t_touch=0.0165,
              t_off=3.0, vcm_off=0.1, film_cells=5.):
    run = Path(root) / name
    run.mkdir()
    t_c = t_off - t_touch if outcome == "bounce" else -1.
    if outcome != "bounce":
        t_off, vcm_off = -1., 0.
    if outcome == "no-contact":
        t_touch = -1.
    row = (f"{oh:g} {ec:g} {level} 0.004 {t_touch:.6g} {t_off:.6g} {t_c:.6g} "
           f"{vcm_off:.6g} {vcm_off:.6g} {'inf' if outcome == 'no-contact' else 0.001} "
           f"{film_cells:.4g} 3.5 {outcome}")
    (run / "takeoff-summary.dat").write_text(
        " ".join(takeoff.COLUMNS) + "\n" + row + "\n")
    return str(run)


def run_main(args):
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        code = takeoff.main(args)
    return code, out.getvalue(), err.getvalue()


class TakeoffTests(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = self.tmp.name

    def tearDown(self):
        self.tmp.cleanup()

    def test_read_summary_parses_inf_and_types(self):
        run = write_run(self.root, "a", 1.75, 0, 12, "no-contact")
        row = takeoff.read_summary(run)
        self.assertEqual(row["level"], 12)
        self.assertTrue(math.isinf(row["hmin_min"]))
        self.assertEqual(row["outcome"], "no-contact")

    def test_read_summary_rejects_bad_header(self):
        run = Path(self.root) / "bad"
        run.mkdir()
        (run / "takeoff-summary.dat").write_text("Oh Ec\n1 2\n")
        with self.assertRaises(ValueError):
            takeoff.read_summary(run)

    def test_bracket_and_provisional(self):
        rows = [takeoff.read_summary(write_run(self.root, n, oh, 0, 12, o))
                for n, oh, o in [("a", 1.5, "bounce"), ("b", 1.65, "bounce"),
                                 ("c", 1.85, "no-takeoff-by-tmax"),
                                 ("d", 2.0, "no-bounce-arrested")]]
        low, high, provisional, monotone = takeoff.brackets(rows)[(0., 12)]
        self.assertEqual((low, high), (1.65, 1.85))
        self.assertTrue(provisional)
        self.assertTrue(monotone)

    def test_no_contact_is_skipped(self):
        rows = [takeoff.read_summary(write_run(self.root, "a", 1.5, 0, 12,
                                               "no-contact"))]
        with contextlib.redirect_stderr(io.StringIO()) as err:
            self.assertEqual(takeoff.brackets(rows), {})
        self.assertIn("never fell below", err.getvalue())

    def test_non_monotone_is_flagged(self):
        rows = [takeoff.read_summary(write_run(self.root, n, oh, 0, 12, o))
                for n, oh, o in [("a", 1.5, "no-bounce-arrested"),
                                 ("b", 1.8, "bounce")]]
        with contextlib.redirect_stderr(io.StringIO()):
            *_, monotone = takeoff.brackets(rows)[(0., 12)]
        self.assertFalse(monotone)

    def test_compare_levels_relative_to_finest(self):
        rows = [takeoff.read_summary(write_run(self.root, f"l{lv}", 1.65, 0,
                                               lv, "bounce", t_off=t))
                for lv, t in [(11, 3.1), (12, 3.03), (13, 3.0)]]
        table = {r[2]: r for r in takeoff.compare_levels(rows)}
        self.assertAlmostEqual(table[13][6], 0.)
        self.assertAlmostEqual(table[12][6], 0.01)
        self.assertAlmostEqual(table[11][6], 3.1/3.0 - 1.)

    def test_alpha_fit_recovers_alpha(self):
        alpha, oh_c0 = 0.3, 1.75
        points = [(0., oh_c0)] + [(ec, oh_c0*math.sqrt(1 + alpha*ec))
                                  for ec in (1., 3., 10.)]
        self.assertAlmostEqual(takeoff.fit_alpha(points, oh_c0), alpha)
        self.assertIsNone(takeoff.fit_alpha([(0., 1.75)], oh_c0))

    def test_main_flags_thin_film_and_requires_one_level(self):
        runs = [write_run(self.root, "a", 1.65, 0, 12, "bounce",
                          film_cells=2.),
                write_run(self.root, "b", 1.85, 0, 12, "no-bounce-arrested"),
                write_run(self.root, "c", 1.65, 0, 13, "bounce"),
                write_run(self.root, "d", 1.85, 0, 13, "no-bounce-arrested")]
        code, out, _ = run_main(runs + ["--alpha-fit"])
        self.assertEqual(code, 1)
        self.assertIn("thin-film", out)
        self.assertIn("pass --level", out)
        code, out, _ = run_main(runs + ["--alpha-fit", "--level", "12"])
        self.assertEqual(code, 0)
        self.assertIn("needs at least one bracketed Ec > 0", out)


if __name__ == "__main__":
    unittest.main()
