#!/usr/bin/env python3
"""
validate.py: the EAST shock-tunnel nozzle (two-temperature nitrogen) against exact shock relations and the
vibrational temperatures that Sharma et al. (1993) measured along the nozzle.

  tube       p2 and T2 behind the incident shock and its speed, p5 and T5 behind the reflected one, read on
             the line y = 0.04 m (off the nozzle), against equilibrium normal-shock relations (shocked.py)
  Tv/T0      vibrational temperature on the axis over the reservoir temperature, at the measured stations:
             mean and rms difference from the measurements, and how many lie inside their error bars. T0 is
             the theory's T5 (--T0=run uses the reservoir temperature of the run itself)
  vs ref     L1 difference of Tv/T0 and of p/p5 along the axis from the reference run (default: the finest
             uniform run given), in %

Values are means over the last snapshots (--from=TIME in microseconds, default 160): the nozzle flow is nearly
steady by then. Usage: python3 validate.py [--from=T] [--T0=theory|run] [--ref=DIR] CASE_DIR [...]. Needs numpy.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
from lmrsnap import Snapshot, cost, snapshot_times  # noqa: E402
import shocked  # noqa: E402

S = shocked.solve()
TV = "T-vibroelectronic"
YT = 0.04
XEND = -0.025  # the tube's end wall


def line(s, y, x0, x1, n=3000):
    x = np.linspace(x0, x1, n)
    c = s.nearest(x, np.full_like(x, y))
    return c[np.concatenate(([True], np.diff(c) != 0))]


def front(x, p, level, falling):
    for k in range(len(x) - 1, 0, -1):
        if (p[k - 1] >= level > p[k]) if falling else (p[k - 1] < level <= p[k]):
            return x[k - 1] + (level - p[k - 1]) / (p[k] - p[k - 1]) * (x[k] - x[k - 1])
    return float("nan")


def measured():
    d = np.array([[float(w) for w in l.split()[:3]] for l in open(os.path.join(HERE, "sharma-tvib.dat"))
                  if l.strip() and not l.startswith("#")])
    return d[:, 0] * 0.01, d[:, 1], d[:, 2]


def measure(case, t_from):
    times = {k: 1e6 * t for k, t in snapshot_times(case).items()}
    out = {"p2": np.nan, "T2": np.nan, "Ws": np.nan}
    xs, ts = [], []
    for k in sorted(times):  # the incident shock, until it meets the end wall
        if times[k] <= 0:
            continue
        s = Snapshot(case, k)
        c = line(s, YT, -0.1499, XEND - 1e-4)
        x, p, T = s["pos.x"][c], s["p"][c], s["T"][c]
        xf = front(x, p, 0.5 * (S["p1"] + S["p2"]), True)
        if not np.isfinite(xf) or p.max() > 1.5 * S["p2"]:
            break
        xs.append(xf)
        ts.append(times[k] * 1e-6)
        m = (x > -0.145) & (x < xf - 0.01)
        if m.any():
            out["p2"], out["T2"] = p[m].mean(), T[m].mean()
    if len(xs) > 1:
        out["Ws"] = (xs[-1] - xs[0]) / (ts[-1] - ts[0])
    xe, f, e = measured()
    xa = np.linspace(-0.02, 0.08, 400)
    late = [k for k in times if times[k] >= t_from - 0.5]
    if not late:
        sys.exit(f"{case}: no snapshot at or after {t_from} us")
    tv, pa, ta, p5, T5 = [], [], [], [], []
    for k in late:
        s = Snapshot(case, k)
        c = line(s, YT, -0.06, XEND - 1e-4)
        p5.append(s["p"][c].mean())
        T5.append(s["T"][c].mean())
        c = s.nearest(np.concatenate((xe, xa)), np.full(len(xe) + len(xa), 1e-5))
        tv.append(s[TV][c])
        ta.append(s["T"][c])
        pa.append(s["p"][c])
    out["p5"], out["T5"] = float(np.mean(p5)), float(np.mean(T5))
    tv, n = np.mean(tv, axis=0), len(xe)
    out["drift"] = 100 * (max(p5) - min(p5)) / out["p5"]
    out["tv_exp"], out["tv_axis"] = tv[:n], tv[n:]
    out["p_axis"] = np.mean(pa, axis=0)[n:]
    out["T_axis"] = np.mean(ta, axis=0)[n:]
    out["xe"], out["exp"], out["err"] = xe, f, e
    out.update(cost(case))
    return out


if __name__ == "__main__":
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    cases = [c.rstrip("/") for c in sys.argv[1:]
             if not c.startswith("--") and os.path.exists(os.path.join(c, "summary.txt"))]
    if not cases:
        sys.exit(__doc__)
    res = {c: measure(c, float(opts.get("from", "160"))) for c in cases}
    uni = [c for c in cases if os.path.basename(c).startswith("uniform")]
    ref = opts["ref"].rstrip("/") if "ref" in opts else (max(uni, key=lambda c: res[c]["cells"]) if uni else None)
    if ref and ref not in res:
        res[ref] = measure(ref, float(opts.get("from", "160")))
    print(f"theory: Ws {S['Ws']:.0f} m/s, p2 {S['p2']:.4e} Pa, T2 {S['T2']:.0f} K, p5 {S['p5']:.3e} Pa, T5 {S['T5']:.0f} K;"
          f" reference: {os.path.basename(ref) if ref else 'none'}")
    print(f"{'run':16s} {'Ws':>6s} {'p2':>9s} {'T2':>6s} {'p5':>9s} {'T5':>6s} {'drift%':>6s} | {'mean':>7s} {'rms':>6s} {'inside':>6s} | "
          f"{'Tv %':>6s} {'p %':>6s} | {'cells':>7s} {'peak':>7s} {'steps':>6s} {'cellsteps':>9s} {'wall s':>7s}")
    for c in cases:
        r = res[c]
        T0 = r["T5"] if opts.get("T0") == "run" else S["T5"]
        d = r["tv_exp"] / T0 - r["exp"]
        dt = dp = float("nan")
        if ref:
            q = res[ref]
            dt = 100 * np.mean(np.abs(r["tv_axis"] - q["tv_axis"])) / np.mean(q["tv_axis"])
            dp = 100 * np.mean(np.abs(r["p_axis"] - q["p_axis"])) / np.mean(q["p_axis"])
        print(f"{os.path.basename(c):16s} {r['Ws']:6.0f} {r['p2']:9.3e} {r['T2']:6.0f} {r['p5']:9.3e} {r['T5']:6.0f} {r['drift']:6.1f} | "
              f"{d.mean():+7.4f} {np.sqrt(np.mean(d * d)):6.4f} {int(np.sum(np.abs(d) <= r['err'])):3d}/{len(d):<2d} | {dt:6.3f} {dp:6.3f} | "
              f"{r['cells']:7d} {r['peak']:7d} {r['steps']:6d} {r['cellsteps']:9.2e} {r['wall'] or 0:7.1f}")
    if "profile" in opts:
        r = res[cases[-1]]
        print("\n  x cm   measured        " + os.path.basename(cases[-1]))
        for x, f, e, t in zip(r["xe"], r["exp"], r["err"], r["tv_exp"]):
            print(f"{100 * x:6.3f}   {f:.3f} +- {e:.3f}   {t / S['T5']:.3f}")
