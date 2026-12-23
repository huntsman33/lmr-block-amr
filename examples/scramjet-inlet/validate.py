#!/usr/bin/env python3
"""
validate.py: the two-ramp scramjet inlet against oblique-shock theory (theory.py), region by region.

  region means   p/p_inf and Mach number, volume-averaged over each region's cells that are at least 0.04
                 capture heights from its shocks and corners; the error in % of the exact value
  L1 p           volume-weighted mean |p - exact| over the whole inlet, in % of the mean exact p
                 (shocks included: it falls in proportion to the cell size)
  p0 isolator    mass-averaged total pressure recovery at the exit, against the exact 0.6250
  mass           exit mass flow over captured mass flow (exact: 1)
  residual       relative residual at the end (steady runs)

Usage: python3 validate.py CASE_DIR [CASE_DIR ...]. Needs numpy.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
from lmrsnap import Snapshot, cost, steady_cost  # noqa: E402
import theory  # noqa: E402

G = 1.4
SOL = theory.inlet()


def classify(x, y):
    """Region of each point (theory.region_of, vectorised) and its distance to the nearest shock or corner."""
    (xl, yl), (xk, yk), (xs, ys) = SOL["lip"], SOL["kink"], SOL["shoulder"]
    lines = [((0.0, 0.0), (xl, yl)), ((xk, yk), (xl, yl)), ((xl, yl), (xs, ys))]
    below = lambda a, b: y < a[1] + (b[1] - a[1]) / (b[0] - a[0]) * (x - a[0])
    reg = np.zeros(len(x), dtype=int)
    reg[(x < xl) & (x > 0) & below(*lines[0])] = 1
    reg[(x < xl) & (x > xk) & below(*lines[1])] = 2
    reg[(x >= xl) & ((x >= xs) | ~below(*lines[2]))] = 3
    reg[(x >= xl) & (x < xs) & below(*lines[2])] = 2
    d = np.full(len(x), np.inf)
    for (ax, ay), (bx, by) in lines:
        t = np.clip(((x - ax) * (bx - ax) + (y - ay) * (by - ay)) / ((bx - ax) ** 2 + (by - ay) ** 2), 0, 1)
        d = np.minimum(d, np.hypot(x - ax - t * (bx - ax), y - ay - t * (by - ay)))
    return reg, d


def measure(case):
    s = Snapshot(case)
    x, y, vol, p, rho, a = (s[n] for n in ("pos.x", "pos.y", "vol", "p", "rho", "a"))
    u, v = s["vel.x"], s["vel.y"]
    s0 = Snapshot(case, 0)
    i0 = int(np.argmin(s0["pos.x"]))
    pi, ri, ai = s0["p"][i0], s0["rho"][i0], s0["a"][i0]
    M = np.hypot(u, v) / a
    reg, d = classify(x, y)
    ex = np.array([r["p"] for r in SOL["regions"]])[reg]
    out = dict(regions=[])
    for k in (1, 2, 3):
        m = (reg == k) & (d > 0.04)
        w = vol[m] / vol[m].sum()
        r = SOL["regions"][k]
        out["regions"].append((100 * (np.sum(w * p[m]) / pi / r["p"] - 1), 100 * (np.sum(w * M[m]) / r["M"] - 1)))
    out["L1"] = 100 * np.sum(vol * np.abs(p / pi - ex)) / np.sum(vol * ex)
    # Exit plane: a line through the outermost cell centres, from the shoulder to the cowl, each sample
    # taking the cell nearest to it (exit cells can be on several levels).
    ye = np.linspace(SOL["shoulder"][1], 1.0, 4001)
    ye = 0.5 * (ye[1:] + ye[:-1])
    c = s.nearest(np.full_like(ye, x.max()), ye)
    h = np.full(len(ye), (1.0 - SOL["shoulder"][1]) / len(ye))
    flux = (rho * u)[c] * h
    p0 = (p * (1 + 0.5 * (G - 1) * M * M) ** (G / (G - 1)))[c]
    p0i = pi * (1 + 0.5 * (G - 1) * 36.0) ** (G / (G - 1))
    out["p0"] = np.sum(flux * p0) / np.sum(flux) / p0i
    out["mass"] = np.sum(flux) / (ri * 6.0 * ai)
    steady = os.path.exists(os.path.join(case, "lmrsim/diagnostics/nk-diagnostics"))
    c, out["res"] = steady_cost(case) if steady else (cost(case), float("nan"))
    out.update(c)
    return out


if __name__ == "__main__":
    cases = [c.rstrip("/") for c in sys.argv[1:] if os.path.exists(os.path.join(c, "summary.txt"))]
    if not cases:
        sys.exit(__doc__)
    r = SOL["regions"]
    print("exact: " + "; ".join(f"{q['name']} p {q['p']:.4f} M {q['M']:.4f}" for q in r[1:]) + f"; p0 {r[3]['p0']:.4f}")
    print(f"{'run':18s} " + " ".join(f"{n + ' p%':>9s} {'M%':>6s}" for n in ("ramp1", "ramp2", "isol."))
          + f" {'L1 p %':>7s} {'p0':>7s} {'mass':>7s} {'resid':>8s} {'cells':>7s} {'steps':>6s} {'cellsteps':>9s} {'wall s':>7s}")
    for c in cases:
        q = measure(c)
        print(f"{os.path.basename(c):18s} " + " ".join(f"{a:9.3f} {b:6.3f}" for a, b in q["regions"])
              + f" {q['L1']:7.2f} {q['p0']:7.4f} {q['mass']:7.4f} {q['res']:8.1e} {q['cells']:7d} {q['steps']:6d} "
              f"{q['cellsteps']:9.2e} {q['wall'] or 0:7.1f}")
