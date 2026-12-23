#!/usr/bin/env python3
"""richardson.py: Richardson extrapolation and the grid convergence index (GCI) from three meshes.

Checks how a result converges as the cells shrink, and estimates the error of the finest mesh,
without a finer reference: the observed order of accuracy p, the extrapolated value, and Roache's
GCI. The procedure is that of Celik et al., J. Fluids Eng. 130, 078001 (2008), which allows
unequal refinement ratios.

  Scalars (one quantity on three meshes, finest first):
    python3 richardson.py --values F1 F2 F3 [--ratio 2 | --ratios R21 R32]

  Fields (three runs, finest first; each run is a case directory with lmrsim/):
    python3 richardson.py FINE MEDIUM COARSE --var rho [--var p ...] [--snapshot N] [--ratio 2]
                          [--region x0,x1,y0,y1[,z0,z1]]

  For fields, the finer runs are averaged by volume onto the cells of the coarsest one (each fine
  cell goes to the coarse cell whose centre is nearest), so that the three are compared as cell
  averages, the unknowns of a finite-volume scheme. The order comes from the volume-weighted L1
  norms of the differences, and each coarse cell is also classed as converging monotonically,
  oscillating or diverging. The meshes should be refined everywhere by the ratio (uniform series);
  for AMR runs, choose a region that is at the finest level in all three, or the unrefined parts
  dilute the differences.

  Shocks and other discontinuities converge at first order or less in the L1 norm whatever the
  scheme's order; smooth regions should show the scheme's own (about 2 here).
"""
import argparse
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

FS = 1.25  # GCI safety factor for three meshes (Roache)


def order(f1, f2, f3, r21=2.0, r32=2.0, tol=1e-10, maxit=200):
    """Observed order p from three values, finest first, and the kind of convergence.

    kind: 'monotone' (the differences shrink and keep their sign), 'oscillatory' (they shrink but
    change sign), 'diverging' (they grow), or 'converged' (no differences at all). p is the
    apparent order of Celik et al. (fixed-point iteration for unequal ratios).
    """
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0.0 and e32 == 0.0:
        return math.inf, "converged"
    if e21 == 0.0:
        return math.inf, "monotone"
    if e32 == 0.0:
        return math.nan, "diverging"
    s = 1.0 if e32 / e21 > 0 else -1.0
    p = abs(math.log(abs(e32 / e21))) / math.log(r21) if r21 == r32 else 1.0
    for _ in range(maxit):
        q = math.log((r21 ** p - s) / (r32 ** p - s)) if r21 != r32 else 0.0
        pn = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
        if abs(pn - p) < tol:
            p = pn
            break
        p = pn
    if abs(e32) < abs(e21):
        kind = "diverging"
    else:
        kind = "monotone" if s > 0 else "oscillatory"
    return p, kind


def extrapolate(f1, f2, r21, p):
    """The Richardson-extrapolated value from the two finest meshes and order p."""
    return (r21 ** p * f1 - f2) / (r21 ** p - 1.0)


def gci(fa, fb, r, p, scale=None):
    """Grid convergence index of the finer of two meshes, relative to scale (default |fa|)."""
    scale = abs(fa) if scale is None else scale
    return FS * abs((fb - fa) / scale) / (r ** p - 1.0) if scale > 0 else math.nan


def scalar_report(f, r21, r32):
    f1, f2, f3 = f
    p, kind = order(f1, f2, f3, r21, r32)
    print(f"values (fine, medium, coarse): {f1:.6g}, {f2:.6g}, {f3:.6g}; ratios {r21:g}, {r32:g}")
    print(f"  convergence: {kind}; observed order p = {p:.3f}")
    if kind in ("monotone", "oscillatory") and math.isfinite(p) and p > 0:
        fx = extrapolate(f1, f2, r21, p)
        g21, g32 = gci(f1, f2, r21, p), gci(f2, f3, r32, p)
        print(f"  extrapolated value {fx:.6g}; error of the fine mesh {100 * (f1 - fx) / fx:+.3f}%")
        print(f"  GCI fine {100 * g21:.3f}%, medium {100 * g32:.3f}%; "
              f"asymptotic-range check GCI32 / (r^p GCI21) = {g32 / (r21 ** p * g21):.3f} (1 when in range)")
    elif kind == "diverging":
        print("  the differences grow with refinement: no extrapolation (not in the asymptotic range)")
    return p, kind


def coarse_average(fine, coarse, names, region_mask=None):
    """Volume averages of the fine snapshot's variables over the coarse snapshot's cells."""
    from scipy.spatial import cKDTree
    dims = 3 if "pos.z" in coarse.names and np.ptp(coarse["pos.z"]) > 0 else 2
    keys = ["pos.x", "pos.y", "pos.z"][:dims]
    tree = cKDTree(np.column_stack([coarse[k] for k in keys]))
    _, idx = tree.query(np.column_stack([fine[k] for k in keys]))
    v = fine["vol"]
    n = len(coarse)
    vol = np.bincount(idx, weights=v, minlength=n)
    count = np.bincount(idx, minlength=n)
    out = {}
    for name in names:
        out[name] = np.bincount(idx, weights=v * fine[name], minlength=n) / np.where(vol > 0, vol, 1.0)
    return out, count


def field_report(cases, names, snapshot, r21, r32, region):
    import lmrsnap
    snaps = [lmrsnap.Snapshot(c, snapshot) for c in cases]
    coarse = snaps[2]
    for s, c in zip(snaps, cases):
        print(f"{c}: snapshot {s.index}, t = {s.time:.6g}, {len(s)} cells")
    times = [s.time for s in snaps]
    spread = (max(times) - min(times)) / max(abs(times[0]), 1e-300)
    if spread > 1e-6:
        print(f"  the snapshots' times differ by {spread:.1e} of the time (each run stops on its own last step);"
              " a moving shock then sits a little apart, which counts as error")
    f1, n1 = coarse_average(snaps[0], coarse, names)
    f2, n2 = coarse_average(snaps[1], coarse, names)
    f3 = {name: coarse[name] for name in names}
    mask = np.ones(len(coarse), bool)
    if region:
        x = [float(v) for v in region.split(",")]
        mask &= (coarse["pos.x"] >= x[0]) & (coarse["pos.x"] <= x[1]) & (coarse["pos.y"] >= x[2]) & (coarse["pos.y"] <= x[3])
        if len(x) == 6:
            mask &= (coarse["pos.z"] >= x[4]) & (coarse["pos.z"] <= x[5])
    d = 3 if "pos.z" in coarse.names and np.ptp(coarse["pos.z"]) > 0 else 2
    full = np.mean(n1[mask] == round(r21 * r32) ** d), np.mean(n2[mask] == round(r32) ** d)
    print(f"  {mask.sum()} coarse cells compared; holding exactly (r21 r32)^d fine and r32^d medium cells: "
          f"{100 * full[0]:.0f}%, {100 * full[1]:.0f}%")
    if full[0] < 0.9 or full[1] < 0.9:
        print("  (the meshes do not nest as uniform refinements here: AMR runs, or a different block layout)")
    V = coarse["vol"][mask]
    results = {}
    for name in names:
        a, b, c = f1[name][mask], f2[name][mask], f3[name][mask]
        rng = max(np.ptp(a), 1e-300)
        e21 = np.sum(np.abs(b - a) * V) / V.sum()
        e32 = np.sum(np.abs(c - b) * V) / V.sum()
        # The norms are positive, so the order from them is that of a monotone sequence.
        p, kind = order(0.0, e21, e21 + e32, r21, r32)
        print(f"  {name}: L1 differences, relative to the range {rng:.4g}: medium-fine {e21 / rng:.3e}, "
              f"coarse-medium {e32 / rng:.3e}; observed order p = {p:.3f}"
              + ("" if kind == "monotone" else f" ({kind})"))
        # Cell by cell.
        tiny = 1e-9 * rng
        live = (np.abs(b - a) > tiny) | (np.abs(c - b) > tiny)
        with np.errstate(divide="ignore", invalid="ignore"):
            R = (b - a) / (c - b)
        mono = live & (R > 0) & (R < 1)
        osc = live & (R < 0) & (R > -1)
        div = live & (np.abs(R) >= 1)
        Vl = V[live].sum() if live.any() else 1.0
        with np.errstate(divide="ignore", invalid="ignore"):
            pl = np.log(1.0 / R[mono]) / np.log(r21)
        med = np.median(pl) if mono.any() else math.nan
        print(f"     cells (by volume): monotone {100 * V[mono].sum() / Vl:.0f}%, oscillatory {100 * V[osc].sum() / Vl:.0f}%, "
              f"diverging {100 * V[div].sum() / Vl:.0f}%; median order of the monotone cells {med:.2f}")
        if math.isfinite(p) and p > 0:
            g = FS * np.abs(b - a) / (r21 ** p - 1.0) / rng
            print(f"     GCI of the fine mesh with p = {p:.2f}: mean {100 * np.sum(g * V) / V.sum():.3f}%, "
                  f"largest {100 * g.max():.2f}% of the range")
        results[name] = (p, e21, e32)
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cases", nargs="*", help="three runs, finest first")
    ap.add_argument("--values", nargs=3, type=float, metavar=("F1", "F2", "F3"), help="three values, finest first")
    ap.add_argument("--var", action="append", default=[], help="variable(s) to compare (field mode)")
    ap.add_argument("--snapshot", type=int, default=-1, help="snapshot index (default: the last)")
    ap.add_argument("--ratio", type=float, default=2.0, help="refinement ratio between neighbouring meshes")
    ap.add_argument("--ratios", nargs=2, type=float, metavar=("R21", "R32"), help="unequal ratios")
    ap.add_argument("--region", help="compare only coarse cells in x0,x1,y0,y1[,z0,z1]")
    a = ap.parse_args()
    r21, r32 = a.ratios if a.ratios else (a.ratio, a.ratio)
    if a.values:
        scalar_report(a.values, r21, r32)
    elif len(a.cases) == 3 and a.var:
        field_report(a.cases, a.var, a.snapshot, r21, r32, a.region)
    else:
        ap.error("give --values F1 F2 F3, or three runs and at least one --var")


if __name__ == "__main__":
    main()
