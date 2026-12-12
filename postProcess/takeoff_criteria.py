"""Compare take-off criteria on takeoff-kv logs.

Usage: python3 takeoff_criteria.py RUN_DIR [RUN_DIR ...] [--force-frac 0.002]

For each run the script reads `log` and reports contact and take-off times
under several criteria, so that their convergence between levels can be
compared:

- `hstar`: gap below 0.004R for contact; gap above it with V_cm > 0 for
  take-off (the in-run detector).
- `n*Delta` for n = 2.5, 3, 4: the same rule with a threshold tied to the
  smallest cell Delta = L0/2^level.
- `force`: the force on the sphere, F = (4 pi/3) dV_cm/dt with a centred
  difference and a moving average after dropping the first 15 start-up
  samples. Contact starts when F first exceeds `force-frac` of its peak;
  take-off follows the last sample at which |F| exceeds that level, so a
  suction phase during peeling still counts as contact.
- `vcm+foot3`: take-off at the first time with V_cm > 0 and no interface
  within 3 Delta of the wall (the `rfoot3` column).

Each criterion reports -1 when it never fires. The sphere density is one, so
F is the dimensionless force F/(rho V^2 R^2).
"""

import argparse
import math
import sys
from pathlib import Path

HSTAR = 0.004
MULTIPLES = (2.5, 3., 4.)
SMOOTH = 17
SKIP = 15  # start-up samples dropped, as in f_vcm_kv.py


def read_log(run_dir):
    """Return (header dict, column dict of lists)."""
    lines = (Path(run_dir) / "log").read_text().splitlines()
    tokens = lines[0].split()
    header = {tokens[k]: tokens[k + 1] for k in range(0, len(tokens) - 1, 2)}
    names = lines[1].split()
    rows = []
    for line in lines[2:]:
        values = line.split()
        if len(values) != len(names) or not values[0].lstrip("-").isdigit():
            continue
        row = dict(zip(names, (float(v) for v in values)))
        # Within one attempt the logged time increases strictly (tlog steps),
        # so a non-increasing time can only come from a restart from an
        # earlier dump. The restarted attempt supersedes the old one: drop
        # every earlier record at or after the restart time.
        while rows and rows[-1]["t"] >= row["t"]:
            rows.pop()
        rows.append(row)
    cols = {n: [r[n] for r in rows] for n in names}
    return header, cols


def gap_times(t, hmin, vcm, threshold):
    """Contact and take-off times for a gap threshold."""
    touch = off = -1.
    for k, tk in enumerate(t):
        if touch < 0. and hmin[k] < threshold:
            touch = tk
        elif touch >= 0. and hmin[k] > threshold and vcm[k] > 0.:
            off = tk
            break
    return touch, off


def force_series(t, vcm):
    """Centred-difference force with a trailing moving average."""
    n = len(t)
    force = [0.]*n
    for k in range(max(1, SKIP), n - 1):
        force[k] = 4.*math.pi/3.*(vcm[k + 1] - vcm[k - 1])/(t[k + 1] - t[k - 1])
    smooth = [0.]*n
    for k in range(n):
        lo = max(0, k - SMOOTH + 1)
        smooth[k] = sum(force[lo:k + 1])/(k + 1 - lo)
    return smooth


def force_times(t, force, frac):
    """Contact from the first time F exceeds frac of its peak until the last
    time |F| does, so that a late suction phase (F < 0) counts as contact.
    Take-off is -1 when |F| is still above the level near the end of the
    record."""
    peak = max(force) if force else 0.
    if peak <= 0.:
        return -1., -1., peak
    level = frac*peak
    above = [k for k, f in enumerate(force) if abs(f) > level]
    first = next((k for k, f in enumerate(force) if f > level), None)
    if first is None:
        return -1., -1., peak
    last = above[-1]
    off = t[last + 1] if last + SMOOTH < len(t) else -1.
    return t[first], off, peak


def foot_times(t, vcm, rfoot3):
    off = -1.
    contact = False
    for k, tk in enumerate(t):
        if rfoot3[k] > 0.:
            contact = True
        elif contact and vcm[k] > 0.:
            off = tk
            break
    return off


def analyse(run_dir, frac):
    header, cols = read_log(run_dir)
    level = int(header["Level"])
    delta = float(header["Ldomain"])/2**level
    t, h, v = cols["t"], cols["hmin"], cols["Vcm"]
    out = {"run": str(run_dir), "level": level, "delta": delta,
           "t_end": t[-1] if t else -1.,
           "hmin_last_over_delta": h[-1]/delta if h else -1.}
    out["hstar"] = gap_times(t, h, v, HSTAR)
    for n in MULTIPLES:
        out[f"{n:g}*Delta"] = gap_times(t, h, v, n*delta)
    touch, off, peak = force_times(t, force_series(t, v), frac)
    out["force"] = (touch, off)
    out["force_peak"] = peak
    out["vcm+foot3"] = ((-1., foot_times(t, v, cols["rfoot3"]))
                        if "rfoot3" in cols else None)
    return out


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("runs", nargs="+")
    parser.add_argument("--force-frac", type=float, default=0.002)
    args = parser.parse_args(argv)
    keys = ["hstar"] + [f"{n:g}*Delta" for n in MULTIPLES] + ["force", "vcm+foot3"]
    print("run level Delta t_end hmin/Delta F_peak " +
          " ".join(f"{k}:touch,off" for k in keys))
    for run in args.runs:
        r = analyse(run, args.force_frac)
        cells = []
        for k in keys:
            pair = r[k]
            cells.append("n/a" if pair is None else f"{pair[0]:.4f},{pair[1]:.4f}")
        print(f"{r['run']} {r['level']} {r['delta']:.5g} {r['t_end']:.4f} "
              f"{r['hmin_last_over_delta']:.3f} {r['force_peak']:.4g} " +
              " ".join(cells))
    return 0


if __name__ == "__main__":
    sys.exit(main())
