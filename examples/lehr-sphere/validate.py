#!/usr/bin/env python3
"""
validate.py: Lehr's Mach 3.55 sphere in hydrogen-oxygen: the bow shock against the photographed one.

  standoff   distance of the shock from the nose on the axis, in nose radii (Lehr: 0.23 .. 0.25);
             spread: largest less smallest over the snapshots averaged (the second half of the run)
  shape      the shock's distance from the sphere's centre, computed against measured, at the photograph's
             points ahead of the shoulder (|angle from the axis| < 85 degrees): mean and rms difference, in % of
             the nose radius. The photograph's own upper and lower halves differ by the "expt" figure.
  H2O max    largest water mass fraction on the axis; sum: largest |1 - sum of the mass fractions|

Usage: python3 validate.py CASE_DIR [CASE_DIR ...]. Needs numpy.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from lmrsnap import Snapshot, cost, snapshot_times  # noqa: E402

R = 7.5e-3
EXPT = np.loadtxt(os.path.join(HERE, "lehr-shock-m355.dat"))


def shock_radius(s, angle):
    """Distance of the shock from the centre along a ray at this angle from the axis, in nose radii."""
    r = np.arange(1.0, 3.2, 0.002)
    x, y = -r * R * math.cos(angle), r * R * math.sin(angle)
    c = s.nearest(x, np.maximum(y, 1e-6))
    keep = np.concatenate(([True], np.diff(c) != 0))
    c = c[keep]
    rc = np.hypot(s["pos.x"][c], s["pos.y"][c]) / R
    p = s["p"][c]
    p_inf = 186.0 / 760.0 * 101325.0
    # From outside: the first cell past half of the jump on this ray.
    trig = p_inf + 0.5 * (p[rc < rc.max()].max() - p_inf) if angle < 0.2 else 2.0 * p_inf
    k = len(c) - 1
    while k > 0 and p[k] < trig:
        k -= 1
    if k == len(c) - 1:
        return float("nan")
    return rc[k] + (p[k] - trig) / (p[k] - p[k + 1]) * (rc[k + 1] - rc[k])


def measure(case):
    """Means over the snapshots of the second half of the run: the flame, and the shock with it, keeps moving."""
    times = snapshot_times(case)
    late = [k for k in sorted(times) if times[k] >= 0.49 * max(times.values())]
    each = [measure_one(case, k) for k in late]
    out = {k: float(np.mean([e[k] for e in each])) for k in each[0]}
    out["spread"] = max(e["standoff"] for e in each) - min(e["standoff"] for e in each)
    out.update(cost(case))
    return out


def measure_one(case, index):
    s = Snapshot(case, index)
    ang = np.arctan2(EXPT[:, 1], -EXPT[:, 0])
    rad = np.hypot(EXPT[:, 0], EXPT[:, 1])
    m = np.abs(ang) < math.radians(85)
    d = np.array([shock_radius(s, abs(a)) for a in ang[m]]) - rad[m]
    axis = s.nearest(-np.linspace(1.0, 1.3, 200) * R, np.full(200, 1e-6))
    Y = np.array([s[n] for n in s.names if n.startswith("massf-")])
    out = dict(standoff=shock_radius(s, 0.0) - 1, mean=100 * np.nanmean(d), rms=100 * math.sqrt(np.nanmean(d * d)),
               h2o=float(s["massf-H2O"][axis].max()), sum=float(np.abs(Y.sum(0) - 1).max()), T=float(s["T"].max()))
    return out


def expt_asymmetry():
    ang, rad = np.degrees(np.arctan2(EXPT[:, 1], -EXPT[:, 0])), np.hypot(EXPT[:, 0], EXPT[:, 1])
    up, lo = ang > 0, ang < 0
    a = np.linspace(5, 85, 33)
    f = lambda m, s: np.interp(a, np.sort(s * ang[m]), rad[m][np.argsort(s * ang[m])])
    return 100 * float(np.sqrt(np.mean((f(up, 1) - f(lo, -1)) ** 2)))


if __name__ == "__main__":
    cases = [c.rstrip("/") for c in sys.argv[1:] if os.path.exists(os.path.join(c, "summary.txt"))]
    if not cases:
        sys.exit(__doc__)
    print(f"Lehr's photograph: upper against lower half, rms {expt_asymmetry():.2f} % of the nose radius")
    print(f"{'run':20s} {'standoff':>8s} {'spread':>6s} {'mean %':>7s} {'rms %':>6s} {'H2O':>6s} {'T max':>6s} {'sum':>8s} {'cells':>7s} "
          f"{'steps':>6s} {'cellsteps':>9s} {'wall s':>7s}")
    for c in cases:
        r = measure(c)
        print(f"{os.path.basename(c):20s} {r['standoff']:8.4f} {r['spread']:6.4f} {r['mean']:7.2f} {r['rms']:6.2f} {r['h2o']:6.3f} {r['T']:6.0f} "
              f"{r['sum']:8.1e} {r['cells']:7d} {r['steps']:6d} {r['cellsteps']:9.2e} {r['wall'] or 0:7.1f}")
