#!/usr/bin/env python3
"""
validate.py: double Mach reflection at t = 0.2, against exact shock relations, three-shock theory
(theory.py) and the finest uniform run given.

  chi       triple-point angle above the wedge, seen from its tip: where a line through the upper Mach
            stem meets the undisturbed incident shock. A closed theory needs the stem's shape: a straight stem
            normal to the wedge gives 7.73 deg, but this one bulges forward at the wall, pushed by the jet
  M foot    shock Mach number of the stem along the wedge (12.53 if it were straight)
  rho1, p1  behind the incident shock, over ahead (exact: 5.714, 116.5)
  rho2, p2, rho3   either side of the slipstream just behind the triple point: behind the reflected shock and
            behind the stem; the theory columns are the exact three-shock solution for a triple point that moves
            at the measured chi, which assumes nothing about the stem
  rho foot  behind the foot of the stem (normal shock at the measured M foot)
  L1        mean |rho - rho_ref| / mean rho_ref over the region behind the shocks, sampled at the
            cell centres of the 96-per-unit mesh, in %
  cost      cells at the end, steps, cell-steps, wall time

Usage: python3 validate.py CASE_DIR [CASE_DIR ...]. Needs numpy.
"""
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, "..")]
from lmrsnap import Snapshot, cost  # noqa: E402
from theory import at_triple_point, solve  # noqa: E402

G, MS, TIP = 1.4, 10.0, 1.0 / 6.0
P1 = 1 + 2 * G / (G + 1) * (MS * MS - 1)


def front(s, p0, ys):
    """x of the leading shock on each line y = const: where p first reaches half of P1, from the right."""
    xs = []
    for y in ys:
        x = np.arange(3.1, 1.0, -0.0005)
        c = s.nearest(x, np.full_like(x, y))
        c = c[np.concatenate(([True], np.diff(c) != 0))]
        px, pp = s["pos.x"][c], s["p"][c] / p0
        k = int(np.argmax(pp >= 0.5 * P1))
        w = (0.5 * P1 - pp[k - 1]) / (pp[k] - pp[k - 1])
        xs.append(px[k - 1] + w * (px[k] - px[k - 1]))
    return np.array(xs)


def measure(case):
    s = Snapshot(case)
    s0 = Snapshot(case, 0)
    i = np.argmin(s0["p"])
    p0, r0, a0 = s0["p"][i], s0["rho"][i], s0["a"][i]
    t = s.time * a0
    # The stem: a line through the front between y = 0.5 and 0.9 of the triple point's height.
    yt = 0.34 * t / 0.2
    ys = np.linspace(0.5, 0.9, 17) * yt
    k, c = np.polyfit(ys, front(s, p0, ys), 1)
    # The incident shock: x = TIP + (y + 2 Ms t)/sqrt(3).
    y3 = (TIP + 2 * MS * t / math.sqrt(3) - c) / (k - 1 / math.sqrt(3))
    x3 = c + k * y3
    foot = float(front(s, p0, np.array([0.004]))[0])
    at = lambda x, y: (float(s["rho"][s.nearest([x], [y])[0]]) / r0, float(s["p"][s.nearest([x], [y])[0]]) / p0)
    # Region 1: between the incident shock and the reflected one, near the top of the domain.
    ri = at(TIP + (0.95 + 2 * MS * t) / math.sqrt(3) - 0.06, 0.95)
    # Region 2: just behind the triple point, under the reflected shock and above the slipstream.

    def patch(x0, x1, y0, y1, n=12):
        X, Y = np.meshgrid(np.linspace(x3 + x0, x3 + x1, n), np.linspace(y3 + y0, y3 + y1, n))
        c = s.nearest(X.ravel(), Y.ravel())
        return float(s["rho"][c].mean()) / r0, float(s["p"][c].mean()) / p0

    r2 = patch(-0.09, -0.065, -0.045, -0.03)
    r3 = patch(-0.045, -0.025, -0.07, -0.055)
    rf = at(foot - 0.015, 0.004)
    mf = (foot - TIP) / t
    mn2 = mf * mf
    res = dict(t=t, chi=math.degrees(math.atan2(y3, x3 - TIP)), mfoot=mf, r1=ri[0], p1=ri[1], r2=r2[0], p2=r2[1], r3=r3[0],
               rfoot=rf[0], rfoot_exact=(G + 1) * mn2 / ((G - 1) * mn2 + 2), x3=x3, y3=y3)
    h = 1 / 96
    X, Y = np.meshgrid(np.arange(1.0 + h / 2, 2.9, h), np.arange(h / 2, 0.9, h))
    c = s.nearest(X.ravel(), Y.ravel())
    res["field"] = s["rho"][c] / r0
    res.update(cost(case))
    return res


if __name__ == "__main__":
    cases = [c.rstrip("/") for c in sys.argv[1:] if os.path.exists(os.path.join(c, "summary.txt"))]
    if not cases:
        sys.exit(__doc__)
    runs = {os.path.basename(c): measure(c) for c in cases}
    uni = [n for n in runs if n.startswith("uniform-")]
    ref = max(uni, key=lambda n: int(n.split("-")[1])) if uni else None
    th = solve(MS, 30.0, G)
    print(f"exact: rho1 {th['r1']:.3f}, p1 {th['p1']:.1f}; with a straight stem: chi {th['chi']:.2f} deg, "
          f"M foot {th['Mfoot']:.2f}; L1 against {ref}")
    print(f"{'run':16s} {'chi':>6s} {'Mfoot':>6s} {'rho1':>6s} {'p1':>6s} {'rho2':>6s} {'theory':>6s} {'p2':>6s} {'theory':>6s} {'rho3':>6s} {'theory':>6s} {'rhoft':>6s} "
          f"{'exact':>6s} {'L1 %':>6s} {'cells':>8s} {'steps':>6s} {'cellsteps':>9s} {'wall s':>7s}")
    for n, r in sorted(runs.items()):
        l1 = 100 * np.mean(np.abs(r["field"] - runs[ref]["field"])) / np.mean(runs[ref]["field"]) if ref else 0
        q = at_triple_point(r["chi"], MS, 30.0, G)
        print(f"{n:16s} {r['chi']:6.2f} {r['mfoot']:6.2f} {r['r1']:6.3f} {r['p1']:6.1f} {r['r2']:6.3f} {q['r2']:6.3f} {r['p2']:6.1f} {q['p2']:6.1f} {r['r3']:6.3f} {q['r3']:6.3f} "
              f"{r['rfoot']:6.3f} {r['rfoot_exact']:6.3f} {l1:6.2f} {r['cells']:8d} {r['steps']:6d} "
              f"{r['cellsteps']:9.2e} {r['wall'] or 0:7.1f}")
