"""Bouncing threshold against Ec from a fixed-level ladder of takeoff-kv runs.

Usage:
    python3 ladder_trend.py RUN_DIR [RUN_DIR ...] [--out DIR] [--level L]
                            [--force-frac 0.002]

Each RUN_DIR holds the `log` of one takeoff-kv or takeoff-newtonian run and,
once the run has ended, its `takeoff-summary.dat`. All runs must share one
maximum level (or pass --level to select one) and one set of conventions;
the script refuses to mix levels or boundary conditions.

Outcome of each run:

- final: from `takeoff-summary.dat` ("bounce", "no-bounce-arrested",
  "no-takeoff-by-tmax" or "no-contact");
- provisional, while the run continues: "takeoff-detected" when the in-run
  detector has fired (state 2), "rising-in-contact" when V_cm > 0 but the
  sphere has not left the wall, and "undetermined" otherwise. Provisional
  outcomes never enter the final bracket, the ratio or the fit.

For each Ec the bracket is Oh_bounce < Oh_c <= Oh_stick, from the largest
bouncing and the smallest non-bouncing Oh. A run ending at tmax still in
contact counts as non-bouncing and marks the bracket "tmax-limited". A
second, provisional bracket also counts "takeoff-detected" as bouncing and
"rising-in-contact" as likely bouncing.

The ratio Oh_c(Ec)/Oh_c(0) uses bracket midpoints with the bracket half-width
as its uncertainty. alpha in Oh_c(Ec)/Oh_c(0) = sqrt(1 + alpha Ec) is fitted
by least squares on r^2 - 1 = alpha Ec, only when the Ec = 0 bracket and at
least one Ec > 0 bracket are closed.

Take-off times use takeoff_criteria.py: the force criterion at --force-frac
of the peak, and V_cm > 0 with no interface within three cells. At We = 1
the solver time unit is the capillary time sqrt(rho R^3/gamma), so
T_off/t_* is the logged time difference. zeta = Oh/sqrt(1 + alpha Ec).

Outputs in --out: ladder_runs.csv, ladder_brackets.csv and, when there is
something to plot, ladder_ratio.png and ladder_toff.png.
"""

import argparse
import csv
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import takeoff_criteria as tc  # noqa: E402

FINAL_BOUNCE = {"bounce"}
FINAL_STICK = {"no-bounce-arrested", "no-takeoff-by-tmax"}


def read_run(run_dir, frac):
    """Return one run record from its log and, if present, its summary."""
    run_dir = Path(run_dir)
    header, cols = tc.read_log(run_dir)
    if not cols.get("t"):
        raise ValueError(f"{run_dir}: empty log")
    rec = {
        "run": str(run_dir),
        "level": int(header["Level"]),
        "Oh": float(header["Oh"]),
        "Ec": float(header["Ec"]),
        "open": header.get("open", "0"),
        "t": cols["t"][-1],
        "Vcm": cols["Vcm"][-1],
        "state": int(cols["state"][-1]),
        "final": False,
        "outcome": None,
        "t_touch": None, "T_force": None, "T_foot": None, "V_off": None,
    }
    summary = run_dir / "takeoff-summary.dat"
    if summary.exists():
        lines = summary.read_text().split("\n")
        row = dict(zip(lines[0].split(), lines[1].split()))
        rec["outcome"] = row["outcome"]
        rec["final"] = True
        rec["V_off"] = float(row["vcm_off"])
    elif rec["state"] == 2:
        rec["outcome"] = "takeoff-detected"
    elif rec["state"] == 1 and rec["Vcm"] > 0:
        rec["outcome"] = "rising-in-contact"
    else:
        rec["outcome"] = "undetermined"
    if rec["final"] and rec["outcome"] == "bounce":
        crit = tc.analyse(run_dir, frac)
        touch, off = crit["force"]
        rec["t_touch"] = touch if touch >= 0 else None
        if off >= 0 and touch >= 0:
            rec["T_force"] = off - touch
        foot = crit["vcm+foot3"]
        if foot is not None and foot[1] >= 0 and touch >= 0:
            rec["T_foot"] = foot[1] - touch
    return rec


def bracket(runs, provisional=False):
    """(Oh_bounce, Oh_stick, tmax_limited, monotone) for one Ec."""
    bounce, stick = [], []
    for r in runs:
        o = r["outcome"]
        if o in FINAL_BOUNCE or (provisional and o in
                                 ("takeoff-detected", "rising-in-contact")):
            bounce.append(r)
        elif o in FINAL_STICK:
            stick.append(r)
    low = max((r["Oh"] for r in bounce), default=None)
    high_run = min(stick, key=lambda r: r["Oh"]) if stick else None
    high = high_run["Oh"] if high_run else None
    tmax_limited = bool(high_run and high_run["outcome"] == "no-takeoff-by-tmax")
    monotone = low is None or high is None or low < high
    return low, high, tmax_limited, monotone


def closed(b):
    low, high, _, monotone = b
    return low is not None and high is not None and monotone


def fit_alpha(ratios):
    """Least squares through the origin for r^2 - 1 = alpha Ec."""
    pts = [(ec, r) for ec, r, _ in ratios if ec > 0]
    if not pts:
        return None
    return sum(ec*(r*r - 1.) for ec, r in pts)/sum(ec*ec for ec, _ in pts)


def ratio_table(brackets):
    """[(Ec, ratio, ratio_err)] from closed brackets; needs a closed Ec = 0."""
    b0 = brackets.get(0.)
    if not b0 or not closed(b0):
        return []
    m0 = 0.5*(b0[0] + b0[1])
    e0 = 0.5*(b0[1] - b0[0])
    out = []
    for ec, b in sorted(brackets.items()):
        if not closed(b):
            continue
        m = 0.5*(b[0] + b[1])
        e = 0.5*(b[1] - b[0])
        r = m/m0
        out.append((ec, r, r*math.hypot(e/m, e0/m0)))
    return out


def plot(out_dir, ratios, alpha, runs):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    matplotlib.rcParams.update({"font.family": "serif", "text.usetex": False,
                                "mathtext.fontset": "cm"})
    made = []
    if ratios:
        fig, ax = plt.subplots(figsize=(7, 6))
        ax.errorbar([r[0] for r in ratios], [r[1] for r in ratios],
                    yerr=[r[2] for r in ratios], fmt="o", ms=9, capsize=5,
                    color="k")
        if alpha is not None:
            emax = max(r[0] for r in ratios)
            xs = [emax*k/100 for k in range(101)]
            ax.plot(xs, [math.sqrt(max(1 + alpha*x, 0.)) for x in xs], "C3-",
                    lw=2.5, label=rf"$\sqrt{{1+\alpha Ec}}$, $\alpha={alpha:.3g}$")
            ax.legend(fontsize=14, frameon=False)
        ax.set_xlabel(r"$Ec$", fontsize=20)
        ax.set_ylabel(r"$Oh_c(Ec)/Oh_c(0)$", fontsize=20)
        ax.tick_params(labelsize=14)
        fig.tight_layout()
        fig.savefig(out_dir/"ladder_ratio.png", dpi=150)
        plt.close(fig)
        made.append("ladder_ratio.png")
    done = [r for r in runs if r["T_force"] is not None or r["T_foot"] is not None]
    if done:
        fig, ax = plt.subplots(figsize=(7, 6))
        a = alpha if alpha is not None else 0.
        for key, mk, lab in (("T_force", "o", "force"), ("T_foot", "s", r"$V_{cm}$+foot")):
            pts = [(r["Oh"]/math.sqrt(1 + a*r["Ec"]), r[key], r["Ec"])
                   for r in done if r[key] is not None]
            if pts:
                sc = ax.scatter([p[0] for p in pts], [p[1] for p in pts],
                                c=[p[2] for p in pts], marker=mk, s=80,
                                cmap="viridis", edgecolors="k", label=lab)
        fig.colorbar(sc, ax=ax).set_label(r"$Ec$", fontsize=16)
        ax.set_xlabel(r"$\zeta = Oh/\sqrt{1+\alpha Ec}$" if alpha is not None
                      else r"$Oh$ ($\alpha$ not yet fitted)", fontsize=18)
        ax.set_ylabel(r"$T_{\mathrm{off}}/t_*$", fontsize=18)
        ax.legend(fontsize=13, frameon=False)
        ax.tick_params(labelsize=14)
        fig.tight_layout()
        fig.savefig(out_dir/"ladder_toff.png", dpi=150)
        plt.close(fig)
        made.append("ladder_toff.png")
    return made


def fmt(x, f="{:.4g}"):
    return "-" if x is None else f.format(x)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("runs", nargs="+")
    p.add_argument("--out", default=".")
    p.add_argument("--level", type=int)
    p.add_argument("--force-frac", type=float, default=0.002)
    p.add_argument("--no-plot", action="store_true")
    a = p.parse_args(argv)

    runs = []
    for d in a.runs:
        try:
            runs.append(read_run(d, a.force_frac))
        except (OSError, ValueError, KeyError, IndexError) as exc:
            print(f"warning: skipped {d}: {exc}", file=sys.stderr)
    if a.level is not None:
        runs = [r for r in runs if r["level"] == a.level]
    levels = {r["level"] for r in runs}
    opens = {r["open"] for r in runs}
    if len(levels) > 1 or len(opens) > 1:
        print(f"error: mixed levels {sorted(levels)} or boundary flags "
              f"{sorted(opens)}; select with --level", file=sys.stderr)
        return 2
    if not runs:
        print("error: no runs", file=sys.stderr)
        return 2
    runs.sort(key=lambda r: (r["Ec"], r["Oh"]))

    print("Ec Oh t Vcm state outcome final T_force T_foot V_off")
    for r in runs:
        print(f"{r['Ec']:g} {r['Oh']:g} {r['t']:.3f} {r['Vcm']:+.3f} {r['state']} "
              f"{r['outcome']} {'yes' if r['final'] else 'no'} {fmt(r['T_force'])} "
              f"{fmt(r['T_foot'])} {fmt(r['V_off'])}")

    by_ec = {}
    for r in runs:
        by_ec.setdefault(r["Ec"], []).append(r)
    final_b = {ec: bracket(rs) for ec, rs in by_ec.items()}
    prov_b = {ec: bracket(rs, provisional=True) for ec, rs in by_ec.items()}
    print("\nEc final:Oh_bounce,Oh_stick provisional:Oh_bounce,Oh_stick note")
    for ec in sorted(by_ec):
        f, pr = final_b[ec], prov_b[ec]
        note = []
        if f[2]:
            note.append("tmax-limited")
        if not f[3] or not pr[3]:
            note.append("non-monotone")
        print(f"{ec:g} {fmt(f[0])},{fmt(f[1])} {fmt(pr[0])},{fmt(pr[1])} "
              f"{' '.join(note) or '-'}")

    ratios = ratio_table(final_b)
    alpha = fit_alpha(ratios) if len(ratios) >= 2 else None
    print("\nEc ratio ratio_err")
    for ec, r, e in ratios:
        print(f"{ec:g} {r:.4f} {e:.4f}")
    print(f"alpha {fmt(alpha)}" + ("" if alpha is not None else
          " (needs closed Ec=0 and at least one closed Ec>0 bracket)"))

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    keys = ["Ec", "Oh", "level", "t", "Vcm", "state", "outcome", "final",
            "t_touch", "T_force", "T_foot", "V_off", "run"]
    with open(out/"ladder_runs.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(runs)
    with open(out/"ladder_brackets.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Ec", "Oh_bounce", "Oh_stick", "tmax_limited", "monotone",
                    "prov_Oh_bounce", "prov_Oh_stick"])
        for ec in sorted(by_ec):
            f, pr = final_b[ec], prov_b[ec]
            w.writerow([ec, f[0], f[1], f[2], f[3], pr[0], pr[1]])
    if not a.no_plot:
        made = plot(out, ratios, alpha, runs)
        if made:
            print("plots: " + ", ".join(made))
    return 0


if __name__ == "__main__":
    sys.exit(main())
