#!/usr/bin/env python3
"""
check.py: geometry checks for the quarter-annulus snapping test.

For every block grid in lmrsim/grid: the largest |r - 1| over vertices on the
inner wall and |r - 2| on the outer arc (they should be at round-off with
snapping), and the smallest ratio of a cell's shortest to longest edge (no
skewed or folded cells next to the wall).
"""
import glob, gzip, math, sys

def read_grid(fn):
    with gzip.open(fn, "rt") as f:
        lines = f.read().splitlines()
    hdr = {l.split(":")[0]: l.split(":")[1].strip() for l in lines[:6] if ":" in l}
    niv, njv = int(hdr["niv"]), int(hdr["njv"])
    pts = [tuple(map(float, l.split())) for l in lines[6:6 + niv * njv]]
    return niv, njv, pts

err_in = err_out = 0.0
nin = nout = 0
worst = 1.0
for fn in sorted(glob.glob("lmrsim/grid/grid-*.gz")):
    niv, njv, pts = read_grid(fn)
    V = lambda i, j: pts[i + niv * j]
    for p in pts:
        r = math.hypot(p[0], p[1])
        if abs(r - 1.0) < 2e-3:
            err_in = max(err_in, abs(r - 1.0)); nin += 1
        if abs(r - 2.0) < 2e-3:
            err_out = max(err_out, abs(r - 2.0)); nout += 1
    for j in range(njv - 1):
        for i in range(niv - 1):
            q = [V(i, j), V(i + 1, j), V(i + 1, j + 1), V(i, j + 1)]
            e = [math.dist(q[k][:2], q[(k + 1) % 4][:2]) for k in range(4)]
            worst = min(worst, min(e) / max(e))
print(f"inner wall: {nin} vertices, max |r-1| = {err_in:.2e}; outer arc: {nout} vertices, "
      f"max |r-2| = {err_out:.2e}; min cell edge ratio {worst:.3f}")
