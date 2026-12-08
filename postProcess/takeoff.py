"""Collect take-off summaries, bracket the bouncing threshold and fit it.

Usage:
    python3 takeoff.py RUN_DIR [RUN_DIR ...] [--compare-levels]
                       [--alpha-fit] [--level L] [--oh-c0 1.75]
                       [--min-film-cells 4]

Each RUN_DIR holds one `takeoff-summary.dat` written by takeoff-kv.c.

The script prints every run. For each (Ec, level) it then brackets the
threshold, Oh_bounce < Oh_c <= Oh_stick, where Oh_bounce is the largest
bouncing Oh and Oh_stick the smallest non-bouncing Oh. Runs that end at
tmax still in contact count as non-bouncing, and the bracket is marked
provisional. Runs whose gap never fell below h* are left out with a warning.

--compare-levels compares the contact and take-off times of the same
(Ec, Oh) across levels, relative to the finest level.

--alpha-fit fits the bracket midpoints to Oh_c = Oh_c0 sqrt(1 + alpha Ec).
It needs brackets from a single level; --level selects one.
"""

import argparse
import math
import sys
from pathlib import Path

COLUMNS = ("Oh Ec level hstar t_touch t_off t_c vcm_off vcm_end hmin_min "
           "hmin_off_cells t_end outcome").split()
OUTCOMES = {"bounce", "no-bounce-arrested", "no-takeoff-by-tmax", "no-contact"}


def read_summary(run_dir):
    """Return one summary row as a dict with numeric fields converted."""
    path = Path(run_dir) / "takeoff-summary.dat"
    lines = path.read_text().splitlines()
    if len(lines) < 2 or lines[0].split() != COLUMNS:
        raise ValueError(f"{path}: unexpected format")
    values = lines[1].split()
    if len(values) != len(COLUMNS):
        raise ValueError(f"{path}: expected {len(COLUMNS)} fields")
    row = dict(zip(COLUMNS, values))
    for key in COLUMNS[:-1]:
        row[key] = int(row[key]) if key == "level" else float(row[key])
    if row["outcome"] not in OUTCOMES:
        raise ValueError(f"{path}: unknown outcome {row['outcome']}")
    row["run"] = str(run_dir)
    return row


def brackets(rows):
    """Map (Ec, level) to (Oh_bounce, Oh_stick, provisional, monotone)."""
    groups = {}
    for row in rows:
        if row["outcome"] == "no-contact":
            print(f"warning: {row['run']}: gap never fell below h*; skipped",
                  file=sys.stderr)
            continue
        groups.setdefault((row["Ec"], row["level"]), []).append(row)
    result = {}
    for key, group in sorted(groups.items()):
        bounce = [r["Oh"] for r in group if r["outcome"] == "bounce"]
        stick = [r for r in group if r["outcome"] != "bounce"]
        low = max(bounce) if bounce else None
        high_row = min(stick, key=lambda r: r["Oh"]) if stick else None
        high = high_row["Oh"] if high_row else None
        provisional = bool(high_row and
                           high_row["outcome"] == "no-takeoff-by-tmax")
        monotone = low is None or high is None or low < high
        if not monotone:
            print(f"warning: Ec={key[0]:g} level={key[1]}: a bouncing Oh "
                  f"exceeds a non-bouncing Oh", file=sys.stderr)
        result[key] = (low, high, provisional, monotone)
    return result


def compare_levels(rows):
    """Yield (Ec, Oh, level, t_touch, t_off, t_c, rel_off, rel_c) per run.

    The relative differences are against the finest level with a bounce for
    that (Ec, Oh)."""
    groups = {}
    for row in rows:
        if row["outcome"] == "bounce":
            groups.setdefault((row["Ec"], row["Oh"]), []).append(row)
    for (ec, oh), group in sorted(groups.items()):
        if len(group) < 2:
            continue
        group.sort(key=lambda r: r["level"])
        ref = group[-1]
        for r in group:
            yield (ec, oh, r["level"], r["t_touch"], r["t_off"], r["t_c"],
                   r["t_off"]/ref["t_off"] - 1., r["t_c"]/ref["t_c"] - 1.)


def fit_alpha(points, oh_c0):
    """Least squares for (Oh_c/Oh_c0)^2 - 1 = alpha Ec through the origin."""
    pairs = [(ec, (oh/oh_c0)**2 - 1.) for ec, oh in points if ec > 0]
    if not pairs:
        return None
    return (sum(ec*y for ec, y in pairs) /
            sum(ec*ec for ec, _ in pairs))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("runs", nargs="+")
    parser.add_argument("--compare-levels", action="store_true")
    parser.add_argument("--alpha-fit", action="store_true")
    parser.add_argument("--oh-c0", type=float, default=1.75)
    parser.add_argument("--level", type=int,
                        help="use only this level for brackets and the fit")
    parser.add_argument("--min-film-cells", type=float, default=4.,
                        help="flag take-off with fewer cells across the film")
    args = parser.parse_args(argv)

    rows = sorted((read_summary(r) for r in args.runs),
                  key=lambda r: (r["Ec"], r["level"], r["Oh"]))

    print("Ec level Oh outcome t_touch t_off t_c vcm_off film_cells flag run")
    for r in rows:
        flag = ""
        if r["outcome"] == "bounce" and r["hmin_off_cells"] < args.min_film_cells:
            flag = "thin-film"
        print(f"{r['Ec']:g} {r['level']} {r['Oh']:g} {r['outcome']} "
              f"{r['t_touch']:.4f} {r['t_off']:.4f} {r['t_c']:.4f} "
              f"{r['vcm_off']:.4g} {r['hmin_off_cells']:.3g} {flag or '-'} "
              f"{r['run']}")

    print("\nEc level Oh_bounce Oh_stick note")
    points = []
    chosen = [r for r in rows if args.level is None or r["level"] == args.level]
    for (ec, level), (low, high, provisional, monotone) in brackets(chosen).items():
        note = []
        if provisional:
            note.append("provisional (tmax)")
        if not monotone:
            note.append("non-monotone")
        print(f"{ec:g} {level} {low} {high} {', '.join(note) or '-'}")
        if low is not None and high is not None and monotone:
            points.append((ec, level, 0.5*(low + high)))

    if args.compare_levels:
        print("\nEc Oh level t_touch t_off t_c dt_off/t_off dt_c/t_c")
        for ec, oh, level, tt, to, tc, rel_off, rel_c in compare_levels(rows):
            print(f"{ec:g} {oh:g} {level} {tt:.4f} {to:.4f} {tc:.4f} "
                  f"{rel_off:+.3%} {rel_c:+.3%}")

    if args.alpha_fit:
        levels = {level for _, level, _ in points}
        if len(levels) > 1:
            print("\nalpha: brackets span several levels; pass --level")
            return 1
        alpha = fit_alpha([(ec, oh) for ec, _, oh in points], args.oh_c0)
        if alpha is None:
            print("\nalpha: needs at least one bracketed Ec > 0")
        else:
            print(f"\nalpha = {alpha:.4g} (Oh_c0 = {args.oh_c0:g})")
            for ec, _, oh in points:
                model = args.oh_c0*math.sqrt(max(1. + alpha*ec, 0.))
                print(f"  Ec={ec:g}: midpoint {oh:.4g}, model {model:.4g}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
