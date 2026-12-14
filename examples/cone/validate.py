#!/usr/bin/env python3
"""
validate.py: compare a 20-degree cone solution with Taylor-Maccoll theory.

Run in a case directory (one holding lmrsim/). It samples the final snapshot
with `lmr extract-line`, which works on any block layout. Theory comes from
gdtk.ideal_gas_flow (installed in $DGD/lib; needs numpy).

  shock angle  least-squares line through the points where p first reaches
               halfway from p1 to the post-shock p2, on lines y = const
  cone surface mean p and T of the cells just off the surface, 0.4 <= x <= 0.95

Pass criteria (EILMER_AMR_PLAN.md Phase 2): shock angle within 0.2 deg,
cone-surface pressure (and temperature) within 1%.
"""

import math
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.environ.get("DGD", os.path.expanduser("~/gdtkinst")), "lib"))
from gdtk.ideal_gas_flow import beta_cone, theta_cone  # noqa: E402

V1, P1, T1, CONE, X_APEX = 1000.0, 95.84e3, 1103.0, math.radians(20.0), 0.2
GAMMA, R = 1.4, 287.1


def extract(lines):
    """Cells under the sample points of each line (lmr extract-line).
    The spec goes in one argument: with "-l SPEC", a leading minus sign in SPEC is lost."""
    spec = ";".join(f"{x0},{y0},0,{x1},{y1},0,{n}" for (x0, y0, x1, y1, n) in lines)
    out = subprocess.run(["lmr", "extract-line", "--line-list=" + spec],
                         capture_output=True, text=True, check=True).stdout
    rows, names = [], None
    for line in out.splitlines():
        tok = line.split()
        if not tok:
            continue
        if tok[0] == "pos.x":
            names = tok
            continue
        try:
            rows.append(dict(zip(names, map(float, tok))))
        except (ValueError, TypeError):
            continue
    seen, cells = set(), []
    for r in rows:
        key = (round(r["pos.x"], 12), round(r["pos.y"], 12))
        if key not in seen:
            seen.add(key)
            cells.append(r)
    return cells


def main():
    beta_th = beta_cone(V1, P1, T1, CONE, R=R, g=GAMMA)
    _, _, pc_th, Tc_th = theta_cone(V1, P1, T1, beta_th, R=R, g=GAMMA)
    M1 = V1 / math.sqrt(GAMMA * R * T1)
    p2_th = P1 * (1.0 + 2.0 * GAMMA / (GAMMA + 1.0) * ((M1 * math.sin(beta_th)) ** 2 - 1.0))

    free = extract([(0.05, 0.5, 0.15, 0.5, 10)])
    p1 = sum(c["p"] for c in free) / len(free)

    # Shock angle.
    plev = p1 + 0.5 * (p2_th - p1)
    tb, tc = math.tan(beta_th), math.tan(CONE)
    xs, ys = [], []
    for k in range(29):
        y = 0.05 + 0.025 * k
        x0 = max(0.0, X_APEX + y / tb - 0.3)
        x1 = min(1.0, X_APEX + y / tc) - 1e-6
        cells = sorted(extract([(x0, y, x1, y, 2000)]), key=lambda c: c["pos.x"])
        for a, b in zip(cells, cells[1:]):
            if a["p"] < plev <= b["p"]:
                f = (plev - a["p"]) / (b["p"] - a["p"])
                xs.append(a["pos.x"] + f * (b["pos.x"] - a["pos.x"]))
                ys.append(y)
                break
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    beta = math.degrees(math.atan(slope))

    # Cone surface: points 1e-4 off the surface, normal to it.
    nx, ny = -math.sin(CONE), math.cos(CONE)
    s0, s1 = 0.4, 0.95
    surf = extract([(s0 + 1e-4 * nx, (s0 - X_APEX) * tc + 1e-4 * ny,
                     s1 + 1e-4 * nx, (s1 - X_APEX) * tc + 1e-4 * ny, 400)])
    pc = sum(c["p"] for c in surf) / len(surf)
    Tc = sum(c["T"] for c in surf) / len(surf)

    err = {"beta": beta - math.degrees(beta_th), "p": 100.0 * (pc / pc_th - 1.0), "T": 100.0 * (Tc / Tc_th - 1.0)}
    ok = abs(err["beta"]) <= 0.2 and abs(err["p"]) <= 1.0 and abs(err["T"]) <= 1.0
    print(f"shock {beta:.3f} deg (theory {math.degrees(beta_th):.3f}, {err['beta']:+.3f}); "
          f"cone p {pc / 1e3:.2f} kPa (theory {pc_th / 1e3:.2f}, {err['p']:+.2f}%), "
          f"T {Tc:.1f} K (theory {Tc_th:.1f}, {err['T']:+.2f}%): {'PASS' if ok else 'FAIL'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
