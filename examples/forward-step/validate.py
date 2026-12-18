#!/usr/bin/env python3
"""
validate.py: Mach 3 forward-facing step, Eilmer runs on fixed meshes and with
in-loop block AMR, compared with a reference run and with OpenFOAM.

  python3 validate.py [--ref=RUN] [--foam=DIR] [--times=1,2,3,4] RUN [RUN ...]

Each RUN is a case directory holding lmrsim/. There is no exact solution, so
runs are compared with a reference run (default: the finest uniform run given)
and with the OpenFOAM uniform 160-per-unit run (cases/forwardStepMach3 of the
OpenFOAM study, rhoCentralFoam), as in that study's compareStep.py:

  standoff    bow-shock standoff on the approach line (y = 0.1): 0.6 minus the
              first x where p reaches halfway to the normal-shock pressure
  p peak      the largest p/p_inf on the step face (the pitot pressure; normal
              shock theory gives 12.061)
  rho diff    mean |rho - rho_ref| / mean rho_ref along three lines, in %: into
              the step at mid step height, up the step face, along the top wall
              (each half a 160-per-unit cell inside the domain)
  cost        cells at the end, steps, cell-steps (cells summed over the steps;
              in-loop AMR runs from lmrsim/amr/regrid.log), wall time

Times are in units of L / a_inf (OpenFOAM's normalised gas has a = 1). Runs
with in-loop AMR are sampled through `lmr-amr snapshot`. Standard library only.
"""

import bisect
import glob
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

G, M1 = 1.4, 3.0
DX = 0.5 / 160
LINES = {
    "approach": (0, (0.0, 0.1, 0.6 - DX, 0.1, 241)),
    "stepFace": (1, (0.6 - DX, 0.0, 0.6 - DX, 0.2, 101)),
    "top": (0, (0.0, 1.0 - DX, 3.0, 1.0 - DX, 601)),
}
FOAM = os.path.expanduser("~/foam/cases/forwardStepMach3")
P2 = 1 + 2 * G / (G + 1) * (M1 * M1 - 1)  # normal-shock pressure ratio


def pitot():
    m2 = math.sqrt((1 + 0.5 * (G - 1) * M1 * M1) / (G * M1 * M1 - 0.5 * (G - 1)))
    return P2 * (1 + 0.5 * (G - 1) * m2 * m2) ** (G / (G - 1))


def extract(case, snapshot, line):
    """(s, rho, p) of the cells under the line's sample points, sorted by s."""
    axis, (x0, y0, x1, y1, n) = line
    out = subprocess.run(["lmr", "extract-line", f"--snapshot={snapshot}", "--names=rho,p",
                          f"--line-list={x0},{y0},0,{x1},{y1},0,{n}"],
                         cwd=case, capture_output=True, text=True, check=True).stdout
    rows, names = [], None
    for ln in out.splitlines():
        tok = ln.split()
        if not tok:
            continue
        if tok[0] == "pos.x":
            names = tok
            continue
        try:
            rows.append(dict(zip(names, map(float, tok))))
        except (TypeError, ValueError):
            continue
    key = "pos.x" if axis == 0 else "pos.y"
    rows.sort(key=lambda r: r[key])
    return [r[key] for r in rows], [r["rho"] for r in rows], [r["p"] for r in rows]


def snapshot_times(case):
    text = open(os.path.join(case, "lmrsim/snapshots/snapshot-times-metadata")).read()
    times = {}
    for m in re.finditer(r"'(\d+)':\s*\n\s*step:\s*(\d+)\s*\n\s*time:\s*(\S+)", text):
        times[int(m.group(1))] = (int(m.group(2)), float(m.group(3)))
    return times


def free_stream(case):
    s, rho, p = extract(case, 0, (0, (0.01, 0.5, 0.02, 0.5, 2)))
    out = subprocess.run(["lmr", "extract-line", "--snapshot=0", "--names=a",
                          "--line-list=0.01,0.5,0,0.02,0.5,0,2"],
                         cwd=case, capture_output=True, text=True, check=True).stdout
    a = None
    for ln in out.splitlines():
        tok = ln.split()
        if tok and tok[0] != "pos.x":
            try:
                a = float(tok[-1])
            except ValueError:
                pass
    return rho[0], p[0], a


class Run:
    def __init__(self, case):
        self.case = case.rstrip("/")
        self.name = os.path.basename(self.case)
        self.rho_inf, self.p_inf, self.a_inf = free_stream(self.case)
        self.t_ref = 1.0 / self.a_inf
        self.times = snapshot_times(self.case)
        self.amr = os.path.exists(os.path.join(self.case, "lmrsim/amr/regrid.log"))
        self.lines = {}

    def snapshot_at(self, t):
        idx = min(self.times, key=lambda i: abs(self.times[i][1] - t * self.t_ref))
        return idx, self.times[idx][1] / self.t_ref

    def sample(self, t):
        if t in self.lines:
            return self.lines[t]
        idx, tt = self.snapshot_at(t)
        if abs(tt - t) > 0.01:
            self.lines[t] = None
            return None
        case = self.case
        tmp = None
        if os.path.exists(os.path.join(case, "lmrsim/snapshots/%04d/amr-forest.json" % idx)):
            tmp = tempfile.mkdtemp(prefix="fs-validate-")
            subprocess.run(["lmr-amr", "snapshot", f"--snapshot={idx}", "--out=" + os.path.join(tmp, "lmrsim"),
                            "--sim-dir=" + os.path.join(case, "lmrsim")], check=True, capture_output=True)
            for gas in glob.glob(os.path.join(case, "*.gas")):
                shutil.copy(gas, tmp)
            case, idx = tmp, 0
        try:
            res = {}
            for name, line in LINES.items():
                s, rho, p = extract(case, idx, line)
                res[name] = (s, [r / self.rho_inf for r in rho], [q / self.p_inf for q in p])
        finally:
            if tmp:
                shutil.rmtree(tmp)
        res["t"] = tt
        self.lines[t] = res
        return res

    def cost(self):
        steps = 0
        log = os.path.join(self.case, "run.log")
        if os.path.exists(log):
            m = re.findall(r"FINAL-STEP: (\d+)", open(log).read())
            steps = int(m[-1]) if m else 0
        wall = None
        sfile = os.path.join(self.case, "summary.txt")
        if os.path.exists(sfile):
            m = re.search(r"wall=([\d.]+)", open(sfile).read())
            wall = float(m.group(1)) if m else None
        if self.amr:
            rows = []
            cpb = 64
            for ln in open(os.path.join(self.case, "lmrsim/amr/regrid.log")):
                if ln.startswith("#"):
                    m = re.search(r"cells per block: (\d+)", ln)
                    cpb = int(m.group(1)) if m else cpb
                    continue
                w = ln.split()
                # Newer logs give the cells (run blocks differ in size); older ones blocks of cpb cells.
                rows.append((int(w[0]), int(w[4]) if len(w) > 4 else int(w[2]) * cpb))
            cs = 0
            for i, (st, cells) in enumerate(rows):
                nxt = rows[i + 1][0] if i + 1 < len(rows) else steps
                cs += cells * max(0, nxt - st)
            cfile = os.path.join(self.case, "lmrsim/amr/cellsteps.txt")
            if os.path.exists(cfile):  # subcycled: the runtime's count per level
                cs = sum(int(l.split()[2]) for l in open(cfile) if not l.startswith("#"))
            cells_end = rows[-1][1] if rows else 0
            peak = max(c for _, c in rows) if rows else 0
        else:
            cells_end = sum(int(l.split()[3]) for l in open(os.path.join(self.case, "lmrsim/blocks.list"))
                            if not l.startswith("#"))
            cs = cells_end * steps
            peak = cells_end
        return dict(steps=steps, cellsteps=cs, cells=cells_end, peak=peak, wall=wall)


def interp(xs, ys, x):
    i = bisect.bisect_left(xs, x)
    if i <= 0:
        return ys[0]
    if i >= len(xs):
        return ys[-1]
    w = (x - xs[i - 1]) / (xs[i] - xs[i - 1])
    return ys[i - 1] + w * (ys[i] - ys[i - 1])


def standoff(line):
    s, rho, p = line
    mid = 0.5 * (1 + P2)
    for i in range(1, len(s)):
        if p[i - 1] < mid <= p[i]:
            xs = s[i - 1] + (mid - p[i - 1]) / (p[i] - p[i - 1]) * (s[i] - s[i - 1])
            return 0.6 - xs
    return float("nan")


def diff(a, b):
    """Mean |rho_a - rho_b| / mean rho_b along a line, sampled at b's points, in %."""
    if not a or not b:
        return float("nan")
    num = sum(abs(interp(a[0], a[1], x) - y) for x, y in zip(b[0], b[1]))
    return 100 * num / sum(b[1])


def foam_lines(t):
    d = os.path.join(FOAM, "postProcessing/lines", "%g" % t)
    if not os.path.isdir(d):
        return None
    res = {}
    for name in LINES:
        rows = [list(map(float, l.split())) for l in open(os.path.join(d, name + "_Ma_p_rho.xy"))
                if l.strip() and not l.startswith("#")]
        # OpenFOAM's normalised gas: p_inf = 1, rho_inf = gamma.
        res[name] = ([r[0] for r in rows], [r[3] / G for r in rows], [r[2] for r in rows])
    return res


def main(argv):
    ref_case, times = None, [1, 2, 3, 4]
    cases = []
    for a in argv:
        if a.startswith("--ref="):
            ref_case = a.split("=", 1)[1]
        elif a.startswith("--times="):
            times = [float(x) for x in a.split("=", 1)[1].split(",")]
        elif a.startswith("--foam="):
            global FOAM
            FOAM = a.split("=", 1)[1]
        else:
            cases.append(a)
    cases = [c for c in cases if os.path.exists(os.path.join(c, "lmrsim/snapshots/snapshot-times-metadata"))]
    if not cases:
        sys.exit("validate.py: no finished runs given")
    runs = [Run(c) for c in cases]
    if ref_case:
        ref = Run(ref_case)
    else:
        uni = [r for r in runs if r.name.startswith("uniform-")]
        ref = max(uni, key=lambda r: int(r.name.split("-")[1])) if uni else runs[0]
    foam = {t: foam_lines(t) for t in times}
    print("Reference: %s; OpenFOAM: %s (uniform 160)" % (ref.name, FOAM))
    print("Normal-shock theory: p2/p1 = %.3f, pitot = %.3f" % (P2, pitot()))
    table = []
    for r in runs:
        print("== %s" % r.name)
        print("   %5s %7s %9s %8s   %-24s %-24s" % ("t", "t(snap)", "standoff", "p peak",
                                                    "rho diff vs ref [%]", "vs OpenFOAM 160 [%]"))
        dref, dfoam = [], []
        last = None
        for t in times:
            L = r.sample(t)
            if L is None:
                print("   %5g  (no snapshot)" % t)
                continue
            R = ref.sample(t) if r is not ref else None
            F = foam.get(t)
            dr = [diff(L[n], R[n]) for n in LINES] if R else []
            df = [diff(L[n], F[n]) for n in LINES] if F else []
            dref += dr
            dfoam += df
            last = (standoff(L["approach"]), max(L["stepFace"][2]))
            print("   %5g %7.3f %9.4f %8.3f   %-24s %-24s" % (
                t, L["t"], last[0], last[1],
                "/".join("%.2f" % x for x in dr) if dr else "ref",
                "/".join("%.2f" % x for x in df) if df else "-"))
        c = r.cost()
        print("   cost: %d cells at end (peak %d), %d steps, %.3g cell-steps, %s s wall" % (
            c["cells"], c["peak"], c["steps"], c["cellsteps"], "%.0f" % c["wall"] if c["wall"] else "?"))
        mean = lambda v: sum(v) / len(v) if v else float("nan")
        table.append((r.name, c, last, mean(dref) if r is not ref else None, mean(dfoam)))
    print()
    print("Summary at t = %g (rho diff: mean over the three lines and the sample times)" % times[-1])
    print("%-16s %8s %8s %9s %8s %10s %10s %11s %7s" % ("run", "cells", "peak", "standoff", "p peak",
                                                        "vs ref %", "vs OF %", "cell-steps", "wall s"))
    for name, c, last, dr, df in table:
        print("%-16s %8d %8d %9s %8s %10s %10.2f %11.3g %7s" % (
            name, c["cells"], c["peak"], "%.4f" % last[0] if last else "-", "%.3f" % last[1] if last else "-",
            "ref" if dr is None else "%.2f" % dr, df, c["cellsteps"], "%.0f" % c["wall"] if c["wall"] else "?"))


if __name__ == "__main__":
    main(sys.argv[1:])
