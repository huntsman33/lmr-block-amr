#!/usr/bin/env python3
"""
validate.py: Mach 6 argon over a sphere (R = 10 mm, nose at the origin).

Run in a case directory (one holding lmrsim/). Samples the final snapshot with
`lmr extract-line` (any block layout). Standard library only.

  stagnation p   the cell on the axis against the sphere, against the exact
                 Rayleigh pitot pressure (pass: within 1%)
  shock standoff along the axis, where p first reaches halfway from p1 to the
                 normal-shock p2; reported against Lobb's correlation
                 delta/R = 0.78 rho1/rho2 (approximate, for information).
                 AMR is judged against the uniform finest mesh instead.
"""

import math
import subprocess
import sys

G, M1, R_SPHERE = 5.0 / 3.0, 6.0, 0.01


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
    g, M = G, M1
    p02_p1 = ((g + 1) ** 2 * M**2 / (4 * g * M**2 - 2 * (g - 1))) ** (g / (g - 1)) * (1 - g + 2 * g * M**2) / (g + 1)
    p2_p1 = 1 + 2 * g / (g + 1) * (M**2 - 1)
    rho2_rho1 = (g + 1) * M**2 / ((g - 1) * M**2 + 2)
    lobb = 0.78 / rho2_rho1 * R_SPHERE

    axis = sorted(extract([(-0.0029, 1e-6, -1e-7, 1e-6, 4000)]), key=lambda c: c["pos.x"])
    p1 = axis[0]["p"]
    plev = p1 * (1 + 0.5 * (p2_p1 - 1))
    x_shock = None
    for a, b in zip(axis, axis[1:]):
        if a["p"] < plev <= b["p"]:
            f = (plev - a["p"]) / (b["p"] - a["p"])
            x_shock = a["pos.x"] + f * (b["pos.x"] - a["pos.x"])
            break
    standoff = -x_shock
    p0 = axis[-1]["p"]  # the cell against the sphere, on the axis
    err_p0 = 100 * (p0 / (p02_p1 * p1) - 1)
    err_lobb = 100 * (standoff / lobb - 1)
    ok = abs(err_p0) <= 1.0
    print(f"stagnation p {p0 / 1e3:.2f} kPa (Rayleigh pitot {p02_p1 * p1 / 1e3:.2f}, {err_p0:+.2f}%); "
          f"standoff {standoff * 1e3:.4f} mm = {standoff / R_SPHERE:.4f} R (Lobb {lobb / R_SPHERE:.4f} R, {err_lobb:+.1f}%): "
          f"{'PASS' if ok else 'FAIL'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
