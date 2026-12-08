"""Collect take-off summaries, bracket the bouncing threshold and fit it.

Usage: python3 takeoff.py RUN_DIR [RUN_DIR ...] [--alpha-fit] [--oh-c0 1.75]

Each RUN_DIR holds one `takeoff-summary.dat` written by takeoff-kv.c.
The script prints every run, then for each (Ec, level) the bracket
Oh_bounce < Oh_c <= Oh_stick, where Oh_bounce is the largest bouncing Oh and
Oh_stick the smallest non-bouncing Oh. With --alpha-fit it fits the bracket
midpoints to Oh_c = Oh_c0 * sqrt(1 + alpha * Ec).
"""

import argparse
import math
import sys
from pathlib import Path

import numpy as np

COLUMNS = ("Oh Ec level hstar t_touch t_off t_c vcm_off vcm_end hmin_min "
           "hmin_off_cells t_end outcome").split()


def read_summary(run_dir):
    path = Path(run_dir) / "takeoff-summary.dat"
    lines = path.read_text().split("\n")
    if lines[0].split() != COLUMNS:
        raise ValueError(f"{path}: unexpected header")
    values = lines[1].split()
    row = dict(zip(COLUMNS, values))
    for key in COLUMNS[:-1]:
        row[key] = int(row[key]) if key == "level" else float(row[key])
    row["run"] = str(run_dir)
    return row


def brackets(rows):
    groups = {}
    for row in rows:
        groups.setdefault((row["Ec"], row["level"]), []).append(row)
    result = {}
    for key, group in sorted(groups.items()):
        bounce = [r["Oh"] for r in group if r["outcome"] == "bounce"]
        stick = [r["Oh"] for r in group if r["outcome"] != "bounce"]
        low = max(bounce) if bounce else None
        high = min(stick) if stick else None
        if low is not None and high is not None and low >= high:
            print(f"warning: Ec={key[0]} level={key[1]}: non-monotone outcomes",
                  file=sys.stderr)
        result[key] = (low, high)
    return result


def fit_alpha(points, oh_c0):
    """Least squares for (Oh_c/Oh_c0)^2 - 1 = alpha * Ec through the origin."""
    ec = np.array([p[0] for p in points])
    y = np.array([(p[1]/oh_c0)**2 - 1. for p in points])
    if not np.any(ec > 0):
        return None
    return float(np.dot(ec, y)/np.dot(ec, ec))


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("runs", nargs="+")
    parser.add_argument("--alpha-fit", action="store_true")
    parser.add_argument("--oh-c0", type=float, default=1.75)
    args = parser.parse_args()

    rows = [read_summary(r) for r in args.runs]
    rows.sort(key=lambda r: (r["Ec"], r["level"], r["Oh"]))
    print("Ec level Oh outcome t_touch t_off t_c vcm_off hmin_off_cells run")
    for r in rows:
        print(f"{r['Ec']:g} {r['level']} {r['Oh']:g} {r['outcome']} "
              f"{r['t_touch']:.4f} {r['t_off']:.4f} {r['t_c']:.4f} "
              f"{r['vcm_off']:.4g} {r['hmin_off_cells']:.3g} {r['run']}")

    print("\nEc level Oh_bounce Oh_stick")
    found = brackets(rows)
    points = []
    for (ec, level), (low, high) in found.items():
        print(f"{ec:g} {level} {low} {high}")
        if low is not None and high is not None and low < high:
            points.append((ec, 0.5*(low + high)))

    if args.alpha_fit:
        alpha = fit_alpha(points, args.oh_c0)
        if alpha is None:
            print("\nalpha: needs at least one bracketed Ec > 0")
        else:
            print(f"\nalpha = {alpha:.4g} (Oh_c0 = {args.oh_c0:g}, "
                  f"{len(points)} bracket midpoints)")
            for ec, oh in points:
                model = args.oh_c0*math.sqrt(max(1. + alpha*ec, 0.))
                print(f"  Ec={ec:g}: midpoint {oh:.4g}, model {model:.4g}")


if __name__ == "__main__":
    main()
