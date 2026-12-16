#!/usr/bin/env python3
"""
validate.py: Hakkinen et al.'s (1959) shock / laminar boundary-layer interaction (their Figure 6b).

  Cf before     skin friction ahead of the interaction, 17 .. 28 mm: mean difference from the measurements, in %
  sep, reatt    separation and reattachment points (Cf = 0), in mm; the experiment's skin friction reaches zero
                at 43.1 mm and leaves it between 55.8 and 58.3 mm
  p rms         wall pressure against the measurements, rms difference in % of the measured pressure
  p end         pressure well behind the interaction over the free stream's (experiment: 1.41; inviscid shock
                generation and reflection at 3.09 degrees gives the value printed first)

Usage: python3 validate.py CASE_DIR [CASE_DIR ...]. Needs numpy.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, ".."), os.path.join(HERE, "..", "scramjet-inlet")]
from lmrsnap import Snapshot, cost, flat_wall, steady_cost, sutherland_air  # noqa: E402
from theory import shock  # noqa: E402

PINF, UINF, TINF = 6205.0, 514.0, 164.4
Q = 0.5 * PINF / (287.1 * TINF) * UINF ** 2
MINF = UINF / np.sqrt(1.4 * 287.1 * TINF)
PST = PINF * (1 + 0.2 * MINF ** 2) ** 3.5
CF = np.loadtxt(os.path.join(HERE, "hakkinen-cf.dat"))
P = np.loadtxt(os.path.join(HERE, "hakkinen-p.dat"))


def zeros(x, f):
    k = np.where(f[:-1] * f[1:] < 0)[0]
    return x[k] - f[k] * (x[k + 1] - x[k]) / (f[k + 1] - f[k])


def measure(case):
    s = Snapshot(case)
    x, tau, _, p = flat_wall(s, sutherland_air)
    m = (x > 0.002) & (x < 0.088)
    x, cf, p = 1e3 * x[m], tau[m] / Q, p[m]
    z = zeros(x, cf)
    xe, ce = 25.4 * CF[:, 0], CF[:, 1]
    k = xe < 28.5
    out = dict(cf=100 * np.mean(np.interp(xe[k], x, cf) / ce[k] - 1), sep=z[0] if len(z) else np.nan,
               reatt=z[-1] if len(z) > 1 else np.nan)
    xp, pe = 25.4 * P[:, 0], P[:, 1] * PST
    out["prms"] = 100 * np.sqrt(np.mean((np.interp(xp, x, p) / pe - 1) ** 2))
    out["pend"] = np.interp(80.0, x, p) / PINF
    steady = os.path.exists(os.path.join(case, "lmrsim/diagnostics/nk-diagnostics"))
    c, out["res"] = steady_cost(case) if steady else (cost(case), float("nan"))
    out.update(c)
    out["curve"] = (x, cf, p / PINF)
    return out


if __name__ == "__main__":
    cases = [c.rstrip("/") for c in sys.argv[1:] if os.path.exists(os.path.join(c, "summary.txt"))]
    if not cases:
        sys.exit(__doc__)
    s1 = shock(MINF, np.radians(3.09))
    s2 = shock(s1[4], np.radians(3.09))
    print(f"M_inf {MINF:.3f}; inviscid reflection: p/p_inf {s1[1] * s2[1]:.3f}")
    print(f"{'run':18s} {'Cf bef.%':>8s} {'sep mm':>7s} {'reatt':>6s} {'p rms%':>6s} {'p end':>6s} {'resid':>8s} {'cells':>7s} "
          f"{'steps':>6s} {'cellsteps':>9s} {'wall s':>7s}")
    for c in cases:
        r = measure(c)
        print(f"{os.path.basename(c):18s} {r['cf']:8.2f} {r['sep']:7.2f} {r['reatt']:6.2f} {r['prms']:6.2f} {r['pend']:6.3f} "
              f"{r['res']:8.1e} {r['cells']:7d} {r['steps']:6d} {r['cellsteps']:9.2e} {r['wall'] or 0:7.1f}")
