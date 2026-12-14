#!/usr/bin/env python3
"""
validate.py: compare a wedge solution with oblique-shock theory.

Run in a case directory (one holding lmrsim/). It samples the final snapshot
with `lmr extract-line`, which works on any block layout, so the same
measurement applies to uniform and adapted meshes. Standard library only.

  shock angle  least-squares line through the points where p first reaches
               halfway from p1 to the theoretical p2, on 21 lines y = const
  plateaus     mean p, rho, T, M of the cells along the ray halfway between
               the wall and the shock, 0.5 <= r <= 1.0 from the apex

Pass criteria (EILMER_AMR_PLAN.md Phase 2): beta within 0.2 deg, plateaus
within 1%. Prints one summary line, and JSON with --json.
"""

import json
import math
import subprocess
import sys

M1, THETA, GAMMA = 3.0, math.radians(15.0), 1.4


def oblique_shock(M, theta, g):
    """Weak oblique shock: beta and the jump ratios."""
    def tan_theta(beta):
        return 2.0 / math.tan(beta) * (M**2 * math.sin(beta)**2 - 1.0) / (M**2 * (g + math.cos(2.0 * beta)) + 2.0)
    lo, hi = math.asin(1.0 / M) + 1e-12, math.asin(1.0 / M)
    # Climb to the maximum deflection, then bisect between the Mach angle and there.
    best = lo
    for k in range(1, 2001):
        b = math.asin(1.0 / M) + k * (math.pi / 2 - math.asin(1.0 / M)) / 2000
        if tan_theta(b) > tan_theta(best):
            best = b
    hi = best
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if tan_theta(mid) < math.tan(theta):
            lo = mid
        else:
            hi = mid
    beta = 0.5 * (lo + hi)
    Mn1 = M * math.sin(beta)
    p21 = 1.0 + 2.0 * g / (g + 1.0) * (Mn1**2 - 1.0)
    r21 = (g + 1.0) * Mn1**2 / ((g - 1.0) * Mn1**2 + 2.0)
    T21 = p21 / r21
    Mn2 = math.sqrt((1.0 + 0.5 * (g - 1.0) * Mn1**2) / (g * Mn1**2 - 0.5 * (g - 1.0)))
    M2 = Mn2 / math.sin(beta - theta)
    return {"beta": math.degrees(beta), "p": p21, "rho": r21, "T": T21, "M": M2}


def extract(lines):
    """Cells under the sample points of each line, as a list of dicts (lmr extract-line).
    The spec goes in one argument: with "-l SPEC", a leading minus sign in SPEC is lost."""
    spec = ";".join(f"{x0},{y0},0,{x1},{y1},0,{n}" for (x0, y0, x1, y1, n) in lines)
    out = subprocess.run(["lmr", "extract-line", "--add-vars=mach", "--line-list=" + spec],
                         capture_output=True, text=True, check=True).stdout
    rows, names = [], None
    for line in out.splitlines():
        tok = line.split()
        if not tok:
            continue
        if names is None or tok[0] == "pos.x":
            names = tok
            continue
        try:
            rows.append(dict(zip(names, map(float, tok))))
        except ValueError:
            continue
    return rows


def unique_cells(rows):
    seen, cells = set(), []
    for r in rows:
        key = (round(r["pos.x"], 12), round(r["pos.y"], 12))
        if key not in seen:
            seen.add(key)
            cells.append(r)
    return cells


def main():
    th = oblique_shock(M1, THETA, GAMMA)
    free = unique_cells(extract([(-0.9, 0.5, -0.5, 0.5, 20)]))
    p1 = sum(c["p"] for c in free) / len(free)
    rho1 = sum(c["rho"] for c in free) / len(free)
    T1 = sum(c["T"] for c in free) / len(free)

    # Shock angle.
    plev = p1 * (1.0 + 0.5 * (th["p"] - 1.0))
    xs, ys = [], []
    tb, tw = math.tan(math.radians(th["beta"])), math.tan(THETA)
    for k in range(21):
        y = 0.05 + 0.025 * k
        x0 = max(0.0, y / tb - 0.3)
        x1 = min(1.0, y / tw) - 1e-6
        cells = unique_cells(extract([(x0, y, x1, y, 2000)]))
        cells.sort(key=lambda c: c["pos.x"])
        for a, b in zip(cells, cells[1:]):
            if a["p"] < plev <= b["p"]:
                f = (plev - a["p"]) / (b["p"] - a["p"])
                xs.append(a["pos.x"] + f * (b["pos.x"] - a["pos.x"]))
                ys.append(y)
                break
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    beta = math.degrees(math.atan(slope))

    # Post-shock plateau along the mid ray.
    phi = 0.5 * (THETA + math.radians(th["beta"]))
    rmax = 0.98 / math.cos(phi)
    ray = unique_cells(extract([(0.5 * math.cos(phi), 0.5 * math.sin(phi),
                                 rmax * math.cos(phi), rmax * math.sin(phi), 400)]))
    mean = lambda key: sum(c[key] for c in ray) / len(ray)
    meas = {"beta": beta, "p": mean("p") / p1, "rho": mean("rho") / rho1, "T": mean("T") / T1, "M": mean("M_local")}

    err = {"beta": meas["beta"] - th["beta"]}
    for k in ("p", "rho", "T", "M"):
        err[k] = 100.0 * (meas[k] / th[k] - 1.0)
    ok = abs(err["beta"]) <= 0.2 and all(abs(err[k]) <= 1.0 for k in ("p", "rho", "T", "M"))
    result = {"theory": th, "measured": meas, "error": err, "shock_points": n, "pass": ok}
    if "--json" in sys.argv:
        print(json.dumps(result))
    else:
        print(f"beta {meas['beta']:.3f} deg (theory {th['beta']:.3f}, {err['beta']:+.3f}); "
              f"p2/p1 {meas['p']:.4f} ({err['p']:+.2f}%), rho2/rho1 {meas['rho']:.4f} ({err['rho']:+.2f}%), "
              f"T2/T1 {meas['T']:.4f} ({err['T']:+.2f}%), M2 {meas['M']:.4f} ({err['M']:+.2f}%): "
              f"{'PASS' if ok else 'FAIL'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
