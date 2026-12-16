#!/usr/bin/env python3
"""
validate.py: the laminar Mach 2.9 boundary layer at x = 0.28 m against the self-similar solution (similarity.dat).

  tau_w, q_w   wall shear and heat flux, from the first face above the wall (see flat_wall in lmrsnap.py)
               (similarity: 6.7514 Pa; 123.9 W/m^2 from the wall into the gas)
  u rms, T rms differences over the layer (y < 2.33 mm), in % of the free-stream speed and in K
  cf slope     d log(tau_w) / d log(x) over 0.1 < x < 0.28 (a self-similar layer: -0.5)
  jump         largest relative jump of tau_w between neighbouring columns there: any print-through of the
               coarse-fine joins on the wall would show here
  resid        steady runs: the last relative residual; runs marched in time: the relative change of tau_w
               between the last two snapshots (one plate length of free stream apart)

Usage: python3 validate.py CASE_DIR [CASE_DIR ...]. Needs numpy.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from lmrsnap import Snapshot, cost, flat_wall, indices, steady_cost, sutherland_air  # noqa: E402

SIM = np.loadtxt(os.path.join(HERE, "similarity.dat"))
TAU, QW, XP, UE = 6.75136, 123.9, 0.28, 604.5
PR, CP = 0.71, 3.5 * 287.1


def conductivity(T):
    return sutherland_air(T) * CP / PR


def measure(case):
    s = Snapshot(case)
    xs, tau, q, _ = flat_wall(s, sutherland_air, conductivity)
    on = xs > 0
    xs, tau, q = xs[on], tau[on], q[on]
    ti, qi = np.interp(XP, xs, tau), np.interp(XP, xs, q)
    x, y = s["pos.x"], s["pos.y"]
    # The profile, cell by cell up the column at x = XP, scaled to XP by the layer's growth.
    yy = np.linspace(1e-6, 2.33e-3, 4000)
    c = s.nearest(np.full_like(yy, XP), yy)
    c = c[np.concatenate(([True], np.diff(c) != 0))]
    ys = y[c] * np.sqrt(XP / x[c])
    k = ys < SIM[-1, 0]
    c, ys = c[k], ys[k]
    du = s["vel.x"][c] - np.interp(ys, SIM[:, 0], SIM[:, 1])
    dT = s["T"][c] - np.interp(ys, SIM[:, 0], SIM[:, 2])
    m = (xs > 0.1) & (xs < 0.28)
    out = dict(tau=ti, q=qi, urms=100 * np.sqrt(np.mean(du ** 2)) / UE, Trms=float(np.sqrt(np.mean(dT ** 2))), n=len(c),
               slope=np.polyfit(np.log(xs[m]), np.log(tau[m]), 1)[0],
               jump=100 * np.max(np.abs(np.diff(tau[m]) / tau[m][1:])))
    if os.path.exists(os.path.join(case, "lmrsim/diagnostics/nk-diagnostics")):
        cst, out["res"] = steady_cost(case)
    else:  # marched in time: the change of tau_w between the last two snapshots
        xp, tp, _, _ = flat_wall(Snapshot(case, indices(case)[-2]), sutherland_air)
        cst, out["res"] = cost(case), abs(np.interp(XP, xp, tp) / ti - 1)
    out.update(cst)
    return out


if __name__ == "__main__":
    cases = [c.rstrip("/") for c in sys.argv[1:] if os.path.exists(os.path.join(c, "summary.txt"))]
    if not cases:
        sys.exit(__doc__)
    print(f"similarity solution at x = {XP} m: tau_w {TAU:.4f} Pa, q_w {QW:.1f} W/m^2")
    print(f"{'run':18s} {'tau_w':>7s} {'err %':>6s} {'q_w':>7s} {'u rms%':>7s} {'T rms':>6s} {'cells in BL':>11s} {'slope':>6s} "
          f"{'jump %':>6s} {'resid':>8s} {'cells':>7s} {'steps':>6s} {'cellsteps':>9s} {'wall s':>7s}")
    for c in cases:
        r = measure(c)
        print(f"{os.path.basename(c):18s} {r['tau']:7.4f} {100 * (r['tau'] / TAU - 1):6.2f} {r['q']:7.1f} {r['urms']:7.3f} "
              f"{r['Trms']:6.3f} {r['n']:11d} {r['slope']:6.3f} {r['jump']:6.2f} {r['res']:8.1e} {r['cells']:7d} {r['steps']:6d} "
              f"{r['cellsteps']:9.2e} {r['wall'] or 0:7.1f}")
