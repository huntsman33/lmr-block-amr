#!/usr/bin/env python3
"""
validate.py: the Powers-Aslam oblique detonation against its exact solution (AIAA J. 44(2), 2006).

With X the distance behind the straight 45-degree detonation, the reaction progress lambda(X) is known
in closed form (X as a function of lambda), and density, pressure and velocity follow from lambda.

  L1 rho, p, B   volume-weighted mean error over the gas behind the shock, in % of the mean there (B, the
                 product's mass fraction: in % of 1); cells within two base cells (6 cm) of the shock are
                 left out of the "smooth" figures and kept in the "all" ones
  angle          of the shock, from a straight-line fit (exact: 45 degrees)

Usage: python3 validate.py CASE_DIR [CASE_DIR ...]. Needs numpy.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from lmrsnap import Snapshot, cost  # noqa: E402

BETA, T1, M1, RHO1, R, ALPHA, G, Q = math.pi / 4, 300.0, 3.0, 1.0, 287.0, 1000.0, 1.2, 300000.0
SB, CB = math.sin(BETA), math.cos(BETA)
P1 = RHO1 * R * T1
U1 = M1 * math.sqrt(G * R * T1)
MS2 = (M1 * SB) ** 2


def x_of_lambda(lam):
    a1 = math.sqrt(G * R * T1) / ALPHA / ((G + 1) * M1 * SB)
    a2, a3 = 1 + G * MS2, MS2 - 1
    a4 = 2 * MS2 / (MS2 - 1) ** 2 * (G * G - 1) / G * Q / (R * T1)
    s = np.sqrt((1 - a4 * lam) / (1 - a4))
    s0 = math.sqrt(1 / (1 - a4))
    return a1 * (2 * a3 * (np.sqrt(1 - a4 * lam) - 1) - a2 * np.log(1 - lam)
                 + a3 * math.sqrt(1 - a4) * np.log((1 - s) * (1 + s0) / ((1 + s) * (1 - s0))))


LAM = 1 - np.logspace(0, -9, 20001)
XTAB = x_of_lambda(LAM)


def exact(X):
    lam = np.interp(X, XTAB, LAM)
    t2 = 1 + G * MS2
    rho = RHO1 * (G + 1) * MS2 / (t2 - np.sqrt(t2 ** 2 - (G + 1) * MS2 * (2 + (G - 1) / G * 2 * lam * Q / (R * T1)
                                                                       + (G - 1) * MS2)))
    p = P1 + (RHO1 * U1 * SB) ** 2 * (1 / RHO1 - 1 / rho)
    return lam, rho, p


def shock_angle(s):
    xs, ys = [], np.linspace(0.2, 1.6, 40)
    for y in ys:
        x = np.arange(-0.2, 1.74, 0.002)
        c = s.nearest(x, np.full_like(x, y))
        c = c[np.concatenate(([True], np.diff(c) != 0))]
        px, p = s["pos.x"][c], s["p"][c]
        trig = P1 + 0.5 * (p.max() - P1)
        k = int(np.argmax(p >= trig))
        xs.append(px[k - 1] + (trig - p[k - 1]) / (p[k] - p[k - 1]) * (px[k] - px[k - 1]))
    return math.degrees(math.atan2(1, np.polyfit(ys, xs, 1)[0]))


def measure(case):
    s = Snapshot(case)
    x, y, vol = s["pos.x"], s["pos.y"], s["vol"]
    X = x * SB - y * CB
    lam, rho, p = exact(np.maximum(X, 0))
    out = dict(angle=shock_angle(s), min_level=s.level[X > 0.1].min())
    for tag, d in (("smooth", 2 * 2.0 / 64), ("all", 0.0)):
        m = X > d
        w = vol[m] / vol[m].sum()
        out[tag] = [100 * np.sum(w * np.abs(s["rho"][m] - rho[m])) / np.sum(w * rho[m]),
                    100 * np.sum(w * np.abs(s["p"][m] - p[m])) / np.sum(w * p[m]),
                    100 * np.sum(w * np.abs(s["massf-B"][m] - lam[m]))]
    out["sum"] = float(np.max(np.abs(s["massf-A"] + s["massf-B"] - 1)))
    out.update(cost(case))
    return out


if __name__ == "__main__":
    cases = [c.rstrip("/") for c in sys.argv[1:] if os.path.exists(os.path.join(c, "summary.txt"))]
    if not cases:
        sys.exit(__doc__)
    print(f"{'run':16s} {'angle':>7s} | smooth: {'rho':>6s} {'p':>6s} {'B':>6s} | all: {'rho':>6s} {'p':>6s} {'B':>6s} | "
          f"{'cells':>7s} {'steps':>6s} {'cellsteps':>9s} {'wall s':>7s}")
    for c in cases:
        r = measure(c)
        f = lambda v: " ".join(f"{q:6.3f}" for q in v)
        print(f"{os.path.basename(c):16s} {r['angle']:7.3f} |         {f(r['smooth'])} |      {f(r['all'])} | "
              f"{r['cells']:7d} {r['steps']:6d} {r['cellsteps']:9.2e} {r['wall'] or 0:7.1f}")
