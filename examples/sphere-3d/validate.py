#!/usr/bin/env python3
"""
validate.py: Mach 6 argon over a sphere in 3D, against exact relations and the axisymmetric solution.

  validate.py CASE...          one line per case, and the cost
  validate.py --make-reference CASE2D > axisymmetric.dat     from a run of ../sphere

Exact, for steady inviscid flow of an ideal gas over any blunt body:
  p0      wall pressure at the stagnation point: the Rayleigh pitot pressure
  s       entropy along the whole wall: the value behind a normal shock, since the streamline along the wall
          came through the shock on the axis (mean and largest error of (p/rho^g) up to 80 degrees)
  H       total enthalpy, in every cell (mean error by volume, shock cells included)
  sym     the flow is axisymmetric but the mesh is not: the rms variation of the wall pressure around the axis, over p0
Against the axisymmetric solution of ../sphere on its finest mesh (128 cells over the quarter circle, 96 outward):
  p(th)   rms difference of the wall pressure, over p0, up to 80 degrees from the axis
  shock   standoff on the axis, over the radius (0.2171 there). For comparison, Lighthill's closed solution for a
          spherical shock and constant density behind it gives 0.191, and Lobb's correlation 0.211.
"""

import os
import re
import sys

import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
from lmrsnap import Snapshot, cost, indices  # noqa: E402

G, M, R = 5.0 / 3.0, 6.0, 0.01
P1, T1 = 10.0e3, 300.0
P02 = P1 * ((G + 1) ** 2 * M**2 / (4 * G * M**2 - 2 * (G - 1))) ** (G / (G - 1)) * (1 - G + 2 * G * M**2) / (G + 1)
P2 = P1 * (1 + 2 * G / (G + 1) * (M**2 - 1))
RHO21 = (G + 1) * M**2 / ((G - 1) * M**2 + 2)


def wall_pressure(p, rho, speed2, r):
    """From the first cell's centre to the wall: dp/dr = rho u^2 / r there."""
    return p - (r - R) * rho * speed2 / r


def lighthill():
    """Standoff over body radius for a spherical shock and constant density behind it (Lighthill 1957): the stream
    function is (A r^4 + B r^2 + C/r) sin^2(theta), with mass, tangential velocity and vorticity matched at r = 1."""
    e = 1 / RHO21
    A = (1 - e) ** 2 / (10 * e)
    B = (1 + e / 2 - 5 * A) / 3
    C = e / 2 - A - B
    roots = np.roots([A, 0, B, 0, 0, C])
    body = max(x.real for x in roots if abs(x.imag) < 1e-12 and 0 < x.real < 1)
    return 1 / body - 1


def make_reference(case):
    """theta (degrees), wall pressure over the exact stagnation pressure."""
    s = Snapshot(case)
    x, y = s["pos.x"] - R, s["pos.y"]
    n = int(round(np.sqrt(len(x) / 12)))  # 3n x 4n cells, i towards the wall
    wall = np.arange(3 * n - 1, len(x), 3 * n)
    r = np.hypot(x, y)[wall]
    pw = wall_pressure(s["p"][wall], s["rho"][wall], (s["vel.x"] ** 2 + s["vel.y"] ** 2)[wall], r)
    print("# wall pressure over the exact stagnation pressure against degrees from the axis: axisymmetric, %d cells" % len(wall))
    for t, q in zip(np.degrees(np.arctan2(y[wall], -x[wall])), pw / P02):
        print("%.4f %.6f" % (t, q))


def measure(case, index=-1):
    s = Snapshot(case, index)
    ni, n = map(int, re.search(r"3 x (\d+) x (\d+)", open(os.path.join(case, "prep-grid.log")).read()).groups())
    x = np.array([s["pos.x"], s["pos.y"], s["pos.z"]])
    r = np.sqrt((x**2).sum(axis=0))
    e = (x / r).T
    speed2 = s["vel.x"] ** 2 + s["vel.y"] ** 2 + s["vel.z"] ** 2
    p, rho, T = s["p"], s["rho"], s["T"]
    Rgas = np.median(p / (rho * T))
    dr = R * (0.5 + 0.7 * (1 - e[:, 0]) ** 2) / (ni * 2.0**s.level)  # cell size outward
    da = np.pi / 4 / (n * 2.0**s.level)                               # and around
    theta = np.arccos(np.clip(e[:, 0], -1, 1))
    out = {"time": s.time}

    H = G / (G - 1) * Rgas * T + 0.5 * speed2
    H1 = G * Rgas * T1 * (1 / (G - 1) + 0.5 * M**2)
    out["H"] = np.average(np.abs(H / H1 - 1), weights=s["vol"])

    first = np.flatnonzero(r - R < dr)
    second = np.flatnonzero((r - R > dr) & (r - R < 2 * dr))
    pw = wall_pressure(p[first], rho[first], speed2[first], r[first]) / P02
    th = theta[first]
    near = th < np.radians(20)
    out["p0"] = np.polyfit(np.sin(th[near]) ** 2, pw[near], 2)[-1] - 1

    use = th < np.radians(80)
    ref = np.loadtxt(os.path.join(HERE, "axisymmetric.dat"))
    d = pw[use] - np.interp(np.degrees(th[use]), ref[:, 0], ref[:, 1])
    out["p(th)"] = np.sqrt(np.mean(d**2))
    # Around the axis: what a smooth function of theta leaves of that difference.
    c = np.polynomial.chebyshev.Chebyshev.fit(th[use], d, 8)
    out["sym"] = np.sqrt(np.mean((d - c(th[use])) ** 2))

    entropy = (p / rho**G) / (P2 / (P1 / (Rgas * T1) * RHO21) ** G)
    _, pair = cKDTree(e[second]).query(e[first])
    sw = (1.5 * entropy[first] - 0.5 * entropy[second][pair])[use] - 1
    out["s"], out["smax"] = np.mean(np.abs(sw)), sw[np.argmax(np.abs(sw))]

    # The shock on rays near the axis, through the finest cells, where p passes halfway to its normal-shock value.
    level = 0.5 * (P1 + P2)
    at = np.flatnonzero((theta < np.radians(15)) & (p > 2 * P1) & (p < 0.9 * P2) & (r > 1.1 * R))
    at = at[s.level[at] == s.level[at].max()]
    tree = cKDTree(e)
    rays, seen = [], set()
    for a in at:
        col = [q for q in tree.query_ball_point(e[a], 0.45 * da.max()) if np.linalg.norm(e[q] - e[a]) < 0.45 * da[q]]
        col = np.array(sorted(col, key=lambda q: r[q]))
        key = int(col[0])
        if key in seen:
            continue
        seen.add(key)
        for i, o in zip(col[:-1], col[1:]):
            if p[i] >= level > p[o]:
                rays.append((np.sin(theta[a]) ** 2, r[i] + (p[i] - level) / (p[i] - p[o]) * (r[o] - r[i])))
                break
    rays = np.array(rays)
    out["shock"] = np.polyfit(rays[:, 0], rays[:, 1], 1)[1] / R - 1
    return out


def main():
    if sys.argv[1] == "--make-reference":
        return make_reference(sys.argv[2])
    over_time = "--over-time" in sys.argv
    print("Exact: p0 = %.2f kPa. Standoff: axisymmetric 0.2171, Lighthill %.3f, Lobb %.3f" % (P02 / 1e3, lighthill(), 0.78 / RHO21))
    for case in [a.rstrip("/") for a in sys.argv[1:] if not a.startswith("--")]:
        if not os.path.exists(os.path.join(case, "summary.txt")):
            continue
        for k in (indices(case)[1:] if over_time else [-1]):
            m = measure(case, k)
            print("%-14s t %5.1f us | p0 %+.2f%%  s %.2f%% (worst %+.1f%%)  H %.3f%%  sym %.3f%% | p(th) %.2f%%  shock %.4f"
                  % (os.path.basename(case), 1e6 * m["time"], 100 * m["p0"], 100 * m["s"], 100 * m["smax"],
                     100 * m["H"], 100 * m["sym"], 100 * m["p(th)"], m["shock"]))
        c = cost(case)
        print("%-14s %s" % ("", "  ".join("%s %s" % (k, v) for k, v in c.items())))


if __name__ == "__main__":
    main()
