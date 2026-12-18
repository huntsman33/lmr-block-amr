#!/usr/bin/env python3
"""
validate.py: score Sedov runs against the exact solution at the final time, as the
OpenFOAM study's compareSedov.py does, so the numbers compare with its table.

  rays        along an axis, a face diagonal and the body diagonal from the blast
              corner, 1000 points each to r = 0.98, shifted by a fraction of a fine
              cell (as the OpenFOAM rays are), sampled with `lmr extract-line`
              (cell values; any block layout, adapted snapshots included)
  R err       mean shock radius over the rays against the exact radius; the radius
              is where p first crosses half its peak, coming in from outside
  spread      max - min of the radius over the rays, relative to the exact radius
  L1          mean |q - q_exact| / mean |q_exact| along the rays for r < 1.2 R
              (rho, p, |u|), averaged over the rays
  peak rho    the largest density on the rays (exact: 6 just behind the shock)
  energy      change of the octant's total energy over the run, relative to E/8
  cost        cells at the end, peak cells, steps, cell-steps (in-loop AMR runs
              from lmrsim/amr/regrid.log), wall time (summary.txt)

Usage: python3 validate.py CASE_DIR [CASE_DIR ...]  (each holding lmrsim/).
Standard library only (rawbinary fields are read with the array module).
"""

import array
import json
import math
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from sedov_exact import Sedov  # noqa: E402

E, RHO0, P0 = 1.0, 1.0, 1.0e-3
REND = 0.98
OFF = (0.000271, 0.000193, 0.000229)
RAYS = {
    "axis": (REND + OFF[0], OFF[1], OFF[2]),
    "face": (REND / math.sqrt(2) + OFF[0], REND / math.sqrt(2) + OFF[1], OFF[2]),
    "body": (REND / math.sqrt(3) + OFF[0], REND / math.sqrt(3) + OFF[1], REND / math.sqrt(3) + OFF[2]),
}
NPTS = 1000


def snapshots(case):
    d = os.path.join(case, "lmrsim", "snapshots")
    return sorted(int(x) for x in os.listdir(d) if x.isdigit())


def snapshot_times(case):
    times, cur = {}, None
    for line in open(os.path.join(case, "lmrsim", "snapshots", "snapshot-times-metadata")):
        s = line.strip()
        if s.startswith("'") and s.endswith("':"):
            cur = int(s[1:-2])
        elif cur is not None and s.startswith("time:"):
            times[cur] = float(s.split()[1])
    return times


def ray(case, snap, end):
    spec = "%g,%g,%g,%g,%g,%g,%d" % (OFF + end + (NPTS,))
    out = subprocess.run(["lmr", "extract-line", "--snapshot=%d" % snap, "--line-list=" + spec,
                          "--names=rho,p,vel.x,vel.y,vel.z"], cwd=case, capture_output=True, text=True, check=True).stdout
    rows = []
    for line in out.splitlines():
        t = line.split()
        if len(t) != 8 or not re.match(r"^[-+0-9.eE]+$", t[0]):
            continue
        x, y, z, rho, p, u, v, w = map(float, t)
        rows.append((math.sqrt(x * x + y * y + z * z), p, rho, math.sqrt(u * u + v * v + w * w)))
    rows.sort()
    return [r[0] for r in rows], [r[1] for r in rows], [r[2] for r in rows], [r[3] for r in rows]


def shock_radius(r, p):
    pm = max(p)
    for i in range(len(r) - 1, 0, -1):
        if p[i - 1] >= pm / 2 > p[i]:
            return r[i - 1] + (pm / 2 - p[i - 1]) * (r[i] - r[i - 1]) / (p[i] - p[i - 1])
    return float("nan")


def fluid_vars(case):
    names, on = [], False
    for line in open(os.path.join(case, "lmrsim", "snapshots", "fluid.metadata")):
        s = line.strip()
        if s.startswith("variables:"):
            on = True
            continue
        if on:
            if s.startswith("- "):
                names.append(s[2:].strip("'\""))
            elif s:
                on = False
    return names


def layout(case, snap):
    """Number of blocks and cells per block (list) in a snapshot."""
    fj = os.path.join(case, "lmrsim", "snapshots", "%04d" % snap, "amr-forest.json")
    if os.path.exists(fj):
        j = json.load(open(fj))
        if j.get("adapted"):
            if "blocks" in j:  # run blocks: each with its own size
                return [b[5] * b[6] * b[7] for b in j["blocks"]]
            n = 1
            for b in j["block_size"]:
                n *= b
            return [n] * j["nblocks"]
    return [int(l.split()[3]) for l in open(os.path.join(case, "lmrsim", "blocks.list")) if not l.startswith("#")]


def total_energy(case, snap):
    names = fluid_vars(case)
    ix = {n: i for i, n in enumerate(names)}
    tot = 0.0
    for b, nc in enumerate(layout(case, snap)):
        a = array.array("d")
        with open(os.path.join(case, "lmrsim", "snapshots", "%04d" % snap, "fluid-%04d" % b), "rb") as f:
            a.fromfile(f, len(names) * nc)
        col = lambda name: a[ix[name] * nc:(ix[name] + 1) * nc]
        vol, rho, e = col("vol"), col("rho"), col("e")
        u, v, w = col("vel.x"), col("vel.y"), col("vel.z")
        for c in range(nc):
            tot += rho[c] * vol[c] * (e[c] + 0.5 * (u[c] ** 2 + v[c] ** 2 + w[c] ** 2))
    return tot


def cost(case, last):
    cells = sum(layout(case, last))
    steps = 0
    log = os.path.join(case, "run.log")
    if os.path.exists(log):
        m = re.findall(r"FINAL-STEP: (\d+)", open(log).read())
        steps = int(m[-1]) if m else 0
    cs, peak = cells * steps, cells
    rlog = os.path.join(case, "lmrsim", "amr", "regrid.log")
    if os.path.exists(rlog):
        cpb, rows = 512, []
        for line in open(rlog):
            if line.startswith("#"):
                m = re.search(r"cells per block: (\d+)", line)
                cpb = int(m.group(1)) if m else cpb
                continue
            w = line.split()
            # Newer logs give the cells (run blocks differ in size); older ones blocks of cpb cells.
            rows.append((int(w[0]), int(w[4]) if len(w) > 4 else int(w[2]) * cpb))
        cs, peak = 0, max(c for _, c in rows)
        for i, (s, c) in enumerate(rows):
            nxt = rows[i + 1][0] if i + 1 < len(rows) else steps
            cs += (nxt - s) * c
        cfile = os.path.join(case, "lmrsim", "amr", "cellsteps.txt")
        if os.path.exists(cfile):  # subcycled: the runtime's count per level
            cs = sum(int(l.split()[2]) for l in open(cfile) if not l.startswith("#"))
    wall = float("nan")
    sfile = os.path.join(case, "summary.txt")
    if os.path.exists(sfile):
        m = re.search(r"wall=([\d.]+)", open(sfile).read())
        wall = float(m.group(1)) if m else wall
    return cells, peak, steps, cs, wall


def analyse(case, sedov):
    snaps = snapshots(case)
    last = snaps[-1]
    t = snapshot_times(case)[last]
    Rex = sedov.radius(t, E, RHO0)
    radii, peaks, errs = [], [], {"rho": [], "p": [], "u": []}
    for name, end in RAYS.items():
        r, p, rho, u = ray(case, last, end)
        radii.append(shock_radius(r, p))
        peaks.append(max(rho))
        num = dict.fromkeys(errs, 0.0)
        den = dict.fromkeys(errs, 0.0)
        for i, ri in enumerate(r):
            if ri > 1.2 * Rex:
                break
            ex = sedov.at(ri, t, E, RHO0, P0)
            for k, a, b in (("rho", rho[i], ex[0]), ("p", p[i], ex[2]), ("u", u[i], ex[1])):
                num[k] += abs(a - b)
                den[k] += abs(b)
        for k in errs:
            errs[k].append(100 * num[k] / den[k])
    e0, e1 = total_energy(case, snaps[0]), total_energy(case, last)
    cells, peak, steps, cs, wall = cost(case, last)
    return {
        "case": os.path.basename(os.path.abspath(case)), "t": t, "R": Rex, "radii": radii,
        "Rerr": 100 * (sum(radii) / len(radii) - Rex) / Rex, "spread": 100 * (max(radii) - min(radii)) / Rex,
        "L1": {k: sum(v) / len(v) for k, v in errs.items()}, "peak": max(peaks), "dE": (e1 - e0) / (E / 8),
        "cells": cells, "peak_cells": peak, "steps": steps, "cellsteps": cs, "wall": wall,
    }


def main():
    sedov = Sedov(1.4)
    cases = [a for a in sys.argv[1:] if not a.startswith("--")]
    print("%-12s %7s %8s %8s %7s %18s %6s %9s %9s %9s %6s %9s %8s" % (
        "case", "t", "R exact", "R err", "spread", "L1 rho/p/|u| [%]", "peak", "dE/(E/8)",
        "cells", "peak", "steps", "cell-steps", "wall"))
    for case in cases:
        try:
            a = analyse(case, sedov)
        except Exception as e:  # noqa: BLE001
            print("%-12s failed: %s" % (os.path.basename(os.path.abspath(case)), e))
            continue
        print("%-12s %7.4f %8.4f %+7.2f%% %6.2f%% %6.1f/%4.1f/%5.1f %6.2f %+9.1e %9d %9d %6d %9.2e %7.0fs" % (
            a["case"], a["t"], a["R"], a["Rerr"], a["spread"], a["L1"]["rho"], a["L1"]["p"], a["L1"]["u"],
            a["peak"], a["dE"], a["cells"], a["peak_cells"], a["steps"], a["cellsteps"], a["wall"]))
        if "--json" in sys.argv:
            print(json.dumps(a))


if __name__ == "__main__":
    main()
