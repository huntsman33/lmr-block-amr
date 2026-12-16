#!/usr/bin/env python3
"""
validate.py: the ideal-gas reflected shock tunnel against exact one-dimensional theory (theory.py).

  before reflection (t = 1)     incident shock: its speed from t = 0.5 to 1, p2 and rho2 behind it, and the
                                L1 density error along the whole tube against the exact Riemann solution, in %.
                                (Later the expansion from the starting nozzle meets the shock and speeds it up.)
  reservoir (t = 4 .. 5)         p5 on the tube's axis line between the reflected shock and the nozzle entry,
                                against theory with the nozzle flowing; the reflected shock's speed
  nozzle (t = 5)                mass flow through the throat against the choked flow of that reservoir (1.0: no
                                boundary or contraction losses; a planar throat this round passes about 0.997);
                                total pressure along the centreline over the reservoir's (exact: 1), as the mean
                                and the largest departure downstream of the throat; Mach number on the
                                centreline at the exit against quasi-one-dimensional flow there (only a guide:
                                the flow in a 15-degree wedge is not one-dimensional)

Usage: python3 validate.py CASE_DIR [CASE_DIR ...]. Needs numpy.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
from lmrsnap import Snapshot, cost, snapshot_times  # noqa: E402
import theory  # noqa: E402

G = 1.4
S = theory.tunnel()


def riemann(x, t):
    """Exact density (over rho1) in the tube before reflection: driver, expansion, shocked gas, driven gas."""
    a4, a3 = math.sqrt(S["T4"]), math.sqrt(S["T2"])
    xi = x / t
    a = np.clip((a4 - 0.5 * (G - 1) * xi) * 2 / (G + 1), a3, a4)  # in the fan u - a = xi
    rho4 = S["p4"] / S["T4"]
    rho = rho4 * (a / a4) ** (2 / (G - 1))
    return np.where(xi > S["Ms"], 1.0, np.where(xi > S["u2"] - a3, S["rho2"], rho))


def line(s, y, x0, x1, n=6000):
    x = np.linspace(x0, x1, n)
    c = s.nearest(x, np.full_like(x, y))
    return c[np.concatenate(([True], np.diff(c) != 0))]


def crossing(x, p, level, falling=True):
    """The last x where p crosses level."""
    for k in range(len(x) - 1, 0, -1):
        if (p[k - 1] >= level > p[k]) if falling else (p[k - 1] < level <= p[k]):
            return x[k - 1] + (level - p[k - 1]) / (p[k] - p[k - 1]) * (x[k] - x[k - 1])
    return float("nan")


def measure(case):
    s0 = Snapshot(case, 0)
    i = int(np.argmin(np.abs(s0["pos.x"] - 2.5)))
    p1, r1, a1 = s0["p"][i], s0["rho"][i], s0["a"][i]
    times = {k: t * a1 for k, t in snapshot_times(case).items()}
    at = lambda t: min(times, key=lambda k: abs(times[k] - t))
    out = {}
    # Before reflection.
    k0, k = at(0.5), at(1.0)
    s, t = Snapshot(case, k0), times[k0]
    c = line(s, 0.75, -4.99, 4.99)
    x0, t0 = crossing(s["pos.x"][c], s["p"][c] / p1, 0.5 * (1 + S["p2"])), t
    s, t = Snapshot(case, k), times[k]
    c = line(s, 0.75, -4.99, 4.99)
    x, p, r = s["pos.x"][c], s["p"][c] / p1, s["rho"][c] / r1
    out["Ms"] = crossing(x, p, 0.5 * (1 + S["p2"]))
    out["Ms"] = (out["Ms"] - x0) / (t - t0)
    m = (x > 2.4) & (x < 2.8)  # between the contact (2.22) and the shock
    out["p2"], out["rho2"] = p[m].mean(), r[m].mean()
    w = np.gradient(x)
    ex = riemann(x, t)
    out["L1"] = 100 * np.sum(w * np.abs(r - ex)) / np.sum(w * ex)
    # Reservoir.
    ks = [k for k in times if 3.9 <= times[k] <= 5.01]
    p5, xr, tr = [], [], []
    for k in ks:
        s = Snapshot(case, k)
        c = line(s, 0.75, -4.9, 4.99)
        x, p = s["pos.x"][c], s["p"][c] / p1
        xs = crossing(x, p, 0.5 * (S["p2"] + S["p5"]), falling=False)
        xr.append(xs)
        tr.append(times[k])
        m = (x > xs + 0.3) & (x < 4.5)
        p5.append(p[m].mean())
    out["p5"], out["p5_drift"] = float(np.mean(p5)), 100 * (max(p5) - min(p5)) / np.mean(p5)
    out["Wr"] = -np.polyfit(tr, xr, 1)[0]
    # Nozzle, last snapshot: exact invariants from the theory's reservoir.
    u, v, M = s["vel.x"], s["vel.y"], np.hypot(s["vel.x"], s["vel.y"]) / s["a"]
    c = line(s, 1e-4, 5.9, 8.6)
    x, pc, Mc = s["pos.x"][c], s["p"][c] / p1, M[c]
    p0 = pc * (1 + 0.5 * (G - 1) * Mc ** 2) ** (G / (G - 1)) / S["p0"]
    out["p0mean"], out["p0max"] = float(p0.mean()), 100 * float(np.max(np.abs(p0 - 1)))
    c = line(s, 1e-4, 8.0, 9.0)
    out["Mexit"], xe = float(M[c][-1]), float(s["pos.x"][c][-1])
    # Mass flow: through the column of cells nearest the throat.
    xt = 5.8 + 0.004
    yy = np.linspace(5e-4, 0.2499, 2000)
    c = s.nearest(np.full_like(yy, xt), yy)
    out["mdot"] = float(np.mean(s["rho"][c] / r1 * G * u[c] / a1) * 0.25 / S["mdot"])
    # Quasi-1D Mach number at the last cell's station.
    th, Rc = math.radians(15), 0.5
    ya = 0.25 + Rc * (1 - math.cos(th)) + (xe - 5.8 - Rc * math.sin(th)) * math.tan(th)
    out["Mq1d"] = theory.mach_of_area(ya / 0.25, True)
    out.update(cost(case))
    return out


if __name__ == "__main__":
    cases = [c.rstrip("/") for c in sys.argv[1:] if os.path.exists(os.path.join(c, "summary.txt"))]
    if not cases:
        sys.exit(__doc__)
    print(f"exact: Ms {S['Ms']:.3f}, p2 {S['p2']:.3f}, rho2 {S['rho2']:.4f}, p5 {S['p5']:.3f}, Wr {S['Wr']:.4f}, "
          f"p0 {S['p0']:.3f}")
    print(f"{'run':16s} {'Ms':>6s} {'p2':>7s} {'rho2':>6s} {'L1 %':>6s} {'p5':>7s} {'drift%':>6s} {'Wr':>6s} {'mdot':>6s} "
          f"{'p0/p0ex':>7s} {'max%':>5s} {'Mexit':>6s} {'q1D':>6s} {'cells':>7s} {'peak':>7s} {'steps':>6s} {'cellsteps':>9s} {'wall s':>7s}")
    for c in cases:
        r = measure(c)
        print(f"{os.path.basename(c):16s} {r['Ms']:6.3f} {r['p2']:7.3f} {r['rho2']:6.4f} {r['L1']:6.3f} {r['p5']:7.3f} "
              f"{r['p5_drift']:6.2f} {r['Wr']:6.4f} {r['mdot']:6.4f} {r['p0mean']:7.4f} {r['p0max']:5.2f} {r['Mexit']:6.3f} "
              f"{r['Mq1d']:6.3f} {r['cells']:7d} {r['peak']:7d} {r['steps']:6d} {r['cellsteps']:9.2e} {r['wall'] or 0:7.1f}")
