"""Bouncing threshold against Ec from a fixed-level ladder of takeoff-kv runs.

Usage:
    python3 ladder_trend.py RUN_DIR [RUN_DIR ...] [--out DIR] [--level L]
                            [--force-frac 0.002]

Each RUN_DIR holds the `log` of one takeoff-kv or takeoff-newtonian run and,
once the run has ended, its `takeoff-summary.dat`. All runs must share one
set of conventions: level, domain size, gap threshold hstar, boundary flag,
gas Oh, We and adaptation tolerances (pass --level to select one level). The
script refuses to mix them. Within a run, every manifest*.json (original and
restarts) must carry the same compile command and arguments; a run whose
restart changed them is skipped.

A summary counts only if it belongs to the latest attempt: its t_end must
equal the last logged time within half a log step, and no restart manifest
may be newer than it. A summary left behind by an attempt that a
restart has since extended is ignored, and the run is treated as running.
When a restart repeats logged times, the restarted records replace the old
ones (see takeoff_criteria.read_log).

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

The ratio Oh_c(Ec)/Oh_c(0) uses bracket midpoints, with bounds from the
bracket endpoints: Oh_bounce(Ec)/Oh_stick(0) to Oh_stick(Ec)/Oh_bounce(0).
The Ec = 0 point is 1 by definition. alpha in Oh_c(Ec)/Oh_c(0) =
sqrt(1 + alpha Ec) is fitted by least squares on r^2 - 1 = alpha Ec, only
when the Ec = 0 bracket and at least one Ec > 0 bracket are closed. Points
with 1 + alpha Ec <= 0 lie outside the model and are flagged, not plotted.

Take-off times use takeoff_criteria.py and are reported independently as
absolute times from the start of the run (the sphere starts 0.02R from the
wall at unit speed, so the origin is common to every run): t_off_force, the
end of the force signal at --force-frac of its peak, and t_off_foot, the
first time with V_cm > 0 and no interface within three cells. Each is blank
when its criterion does not fire. At We = 1 the solver time unit is the
capillary time sqrt(rho R^3/gamma), so T_off/t_* is the logged time.
zeta = Oh/sqrt(1 + alpha Ec).

Outputs in --out: ladder_runs.csv, ladder_brackets.csv and, when there is
something to plot, ladder_ratio.png and ladder_toff.png.
"""

import argparse
import csv
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import takeoff_criteria as tc  # noqa: E402

FINAL_BOUNCE = {"bounce"}
FINAL_STICK = {"no-bounce-arrested", "no-takeoff-by-tmax"}
LOG_STEP = 5e-4  # tlog in takeoff-kv.c
MTIME_SLACK = 1.  # seconds between the last log row and the summary write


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
        "T_force": None, "T_foot": None, "V_off": None,
        "config": config_key(header),
    }
    check_manifests(run_dir)
    summary = run_dir / "takeoff-summary.dat"
    row = None
    if summary.exists():
        lines = summary.read_text().split("\n")
        row = dict(zip(lines[0].split(), lines[1].split()))
        # The summary is written after the last log row of the attempt that
        # ended: at that row's time on a normal stop, or up to one log step
        # later from the end-of-run fallback. It belongs to the latest
        # attempt only if (a) its t_end is within that window of the last
        # logged time, (b) the log has not been written after it (a restart
        # appends to the log), and (c) no restart manifest is newer than it.
        # (b) survives rsync -a copies of log and summary alone.
        restarts = list(run_dir.glob("manifest-restart-*.json"))
        newest = max((m.stat().st_mtime for m in restarts), default=0.)
        smtime = summary.stat().st_mtime
        dt_end = float(row["t_end"]) - rec["t"]
        if (not -0.5*LOG_STEP <= dt_end <= 1.5*LOG_STEP
                or (run_dir / "log").stat().st_mtime > smtime + MTIME_SLACK
                or newest > smtime):
            row = None
    if row is not None:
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
        off = crit["force"][1]
        rec["T_force"] = off if off >= 0 else None
        foot = crit["vcm+foot3"]
        if foot is not None and foot[1] >= 0:
            rec["T_foot"] = foot[1]
    return rec


CONFIG_KEYS = ("Level", "Ldomain", "hstar", "open", "We", "Ohg", "tmax",
               "fErr", "VelErr", "KErr", "AErr")


def config_key(header):
    """Settings that must agree across a ladder (Oh and Ec vary)."""
    return tuple((k, header.get(k, "0" if k == "open" else None))
                 for k in CONFIG_KEYS)


def check_manifests(run_dir):
    """Refuse a run whose restarts changed its build or arguments."""
    seen = set()
    for path in sorted(Path(run_dir).glob("manifest*.json")):
        m = json.loads(path.read_text())
        # Token order matters: a later -D overrides an earlier one.
        seen.add((m.get("compile_command", ""), tuple(m.get("arguments", []))))
    if len(seen) > 1:
        raise ValueError("manifests disagree on build or arguments")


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
    high = min((r["Oh"] for r in stick), default=None)
    # tmax-limited only if no run at that Oh shows a genuine arrest.
    at_high = [r for r in stick if r["Oh"] == high]
    tmax_limited = bool(at_high) and all(
        r["outcome"] == "no-takeoff-by-tmax" for r in at_high)
    monotone = low is None or high is None or low < high
    return low, high, tmax_limited, monotone


def closed(b):
    low, high, _, monotone = b
    return low is not None and high is not None and monotone


def fit_alpha(ratios):
    """Least squares through the origin for r^2 - 1 = alpha Ec."""
    pts = [(ec, r) for ec, r, _, _ in ratios if ec > 0]
    if not pts:
        return None
    return sum(ec*(r*r - 1.) for ec, r in pts)/sum(ec*ec for ec, _ in pts)


def ratio_table(brackets):
    """[(Ec, ratio, low, high)] from closed brackets; needs a closed Ec = 0.

    The ratio uses midpoints; low and high are the extreme endpoint ratios.
    Ec = 0 is 1 by definition."""
    b0 = brackets.get(0.)
    if not b0 or not closed(b0):
        return []
    m0 = 0.5*(b0[0] + b0[1])
    out = []
    for ec, b in sorted(brackets.items()):
        if not closed(b):
            continue
        if ec == 0.:
            out.append((ec, 1., 1., 1.))
            continue
        hi = b[1]/b0[0] if b0[0] > 0 else math.inf
        out.append((ec, 0.5*(b[0] + b[1])/m0, b[0]/b0[1], hi))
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
        finite = [r[3] for r in ratios if math.isfinite(r[3])]
        cap = 1.5*max(finite + [r[1] for r in ratios])
        unbounded = [not math.isfinite(r[3]) for r in ratios]
        ax.errorbar([r[0] for r in ratios], [r[1] for r in ratios],
                    yerr=[[r[1] - r[2] for r in ratios],
                          [(cap if u else r[3]) - r[1]
                           for r, u in zip(ratios, unbounded)]],
                    uplims=unbounded, fmt="o", ms=9, capsize=5, color="k")
        if alpha is not None:
            emax = max(r[0] for r in ratios)
            if alpha < 0:
                emax = min(emax, -1./alpha)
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
        sc = None
        for key, mk, lab in (("T_force", "o", "force"), ("T_foot", "s", r"$V_{cm}$+foot")):
            pts = [(r["Oh"]/math.sqrt(1 + a*r["Ec"]), r[key], r["Ec"])
                   for r in done if r[key] is not None and 1 + a*r["Ec"] > 0]
            if pts:
                sc = ax.scatter([p[0] for p in pts], [p[1] for p in pts],
                                c=[p[2] for p in pts], marker=mk, s=80,
                                cmap="viridis", edgecolors="k", label=lab)
        if sc is not None:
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
    configs = {r["config"] for r in runs}
    if len(configs) > 1:
        print("error: runs use different conventions; select with --level "
              "or pass one ladder:", file=sys.stderr)
        for c in sorted(configs, key=str):
            print("  " + " ".join(f"{k}={v}" for k, v in c), file=sys.stderr)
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
        if not f[3]:
            note.append("final-non-monotone")
        if not pr[3]:
            note.append("provisional-non-monotone")
        print(f"{ec:g} {fmt(f[0])},{fmt(f[1])} {fmt(pr[0])},{fmt(pr[1])} "
              f"{' '.join(note) or '-'}")

    ratios = ratio_table(final_b)
    alpha = fit_alpha(ratios) if len(ratios) >= 2 else None
    print("\nEc ratio low high")
    for ec, r, lo, hi in ratios:
        print(f"{ec:g} {r:.4f} {lo:.4f} {hi:.4f}")
    print(f"alpha {fmt(alpha)}" + ("" if alpha is not None else
          " (needs closed Ec=0 and at least one closed Ec>0 bracket)"))

    if alpha is not None:
        bad = sorted({r["Ec"] for r in runs if 1 + alpha*r["Ec"] <= 0})
        if bad:
            print(f"warning: 1 + alpha Ec <= 0 for Ec {bad}; outside the "
                  "model, left out of the zeta plot", file=sys.stderr)

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    keys = ["Ec", "Oh", "level", "t", "Vcm", "state", "outcome", "final",
            "T_force", "T_foot", "V_off", "run"]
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
