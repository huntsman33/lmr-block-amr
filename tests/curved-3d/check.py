#!/usr/bin/env python3
"""
check.py stream CASE [CASE...]: pressure and velocity are uniform in every snapshot, the mesh kept changing, and every
                                further case is identical, byte for byte, to the first
check.py restart CASE RESTARTED  the restarted run ends on the same cells with the same state, to round-off
check.py walls DIR...           every vertex of the grids in DIR (gziptext) near the shell's two spheres is on them
"""
import glob
import gzip
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "examples"))
from lmrsnap import Snapshot, indices  # noqa: E402

failed = False


def check(ok, what):
    global failed
    failed = failed or not ok
    print("  [%s] %s" % ("pass" if ok else "FAIL", what))


def stream(cases):
    worst, levels = 0.0, set()
    for k in indices(cases[0]):
        s = Snapshot(cases[0], k)
        levels |= set(s.level)
        c = np.sqrt(1.4 * np.median(s["p"] / s["rho"]))
        worst = max(worst, np.ptp(s["p"]) / 1.0e5, *(np.ptp(s["vel." + d]) / c for d in "xyz"))
    log = [line.split() for line in open(os.path.join(cases[0], "lmrsim/amr/regrid.log")) if line[0] != "#"]
    changes = sum(a[2:3] + a[4:] != b[2:3] + b[4:] for a, b in zip(log, log[1:]))
    check(worst < 1.0e-12 and max(levels) == 2 and changes >= 10,
          "a uniform stream stays uniform to %.0e (%d snapshots, levels 0-%d, %d changes of the cell count)"
          % (worst, len(indices(cases[0])), max(levels), changes))
    for c in cases[1:]:
        same = all(open(f, "rb").read() == open(f.replace(cases[0], c, 1), "rb").read()
                   for f in glob.glob(cases[0] + "/lmrsim/snapshots/0*/fluid-*"))
        check(same and indices(c) == indices(cases[0]), "%s is identical to %s" % (c, cases[0]))


def restart(cases):
    a, b = (Snapshot(c) for c in cases)
    # The blocks may be in another order: sort the cells by place.
    order = [np.lexsort(np.round([s["pos.x"], s["pos.y"], s["pos.z"]], 10)) for s in (a, b)]
    off = {q: np.abs(a[q][order[0]] - b[q][order[1]]).max() / np.abs(a[q]).max() for q in ("pos.x", "rho", "p", "vel.x")} \
        if len(a["p"]) == len(b["p"]) else {"cells": np.inf}
    check(indices(cases[0]) == indices(cases[1]) and max(off.values()) < 1.0e-12,
          "%s ends as %s does, to %.0e (%d and %d cells)" % (cases[1], cases[0], max(off.values()), len(b["p"]), len(a["p"])))


def walls(dirs):
    for d in dirs:
        worst, n, files = 0.0, 0, sorted(glob.glob(d + "/grid-*.gz"))
        for f in files:
            lines = gzip.open(f, "rt").read().split("\n")
            first = next(i for i, line in enumerate(lines) if line.startswith("nkv")) + 1
            x = np.array([line.split() for line in lines[first:] if len(line.split()) == 3], dtype=float)
            r = np.sqrt((x**2).sum(axis=1))
            for wall in (1.0, 2.0):
                near = abs(r - wall) < 5.0e-3
                n += near.sum()
                worst = max(worst, abs(r[near] - wall).max(initial=0.0))
        check(n > 1000 and worst < 1.0e-12, "%s: %d wall vertices of %d grids on the spheres to %.0e" % (d, n, len(files), worst))


{"stream": stream, "restart": restart, "walls": walls}[sys.argv[1]](sys.argv[2:])
sys.exit(1 if failed else 0)
