"""
lmrsnap.py: read the rawbinary snapshots of lmr runs, with or without in-loop AMR (numpy only).

  s = Snapshot(case, index)   index -1: the last one
  s["p"], s["pos.x"], ...     a value per cell, over all blocks
  s.time, s.level, s.block    time, AMR level and block id of each cell
  s.nearest(x, y)             the cell nearest to each point (2D)
  flat_wall(s, mu, k)         shear, heat flux and pressure along a flat wall at y = 0
  cost(case)                  steps, cells at the end, peak cells, cell-steps, wall time
  steady_cost(case)           the same for a steady run, and its last relative residual
  history(case)               each history point's data, a dict of columns per point
  loads(case)                 the surface loads: time and, per boundary group, a dict of columns over all its faces
  force(faces)                the total force on those faces, pressure plus shear
"""

import json
import os
import re

import numpy as np


def snapshot_times(case):
    times, cur = {}, None
    f = os.path.join(case, "lmrsim", "snapshots", "snapshot-times-metadata")
    if not os.path.exists(f):  # a steady run
        return times
    for line in open(f):
        s = line.strip()
        if s.startswith("'") and s.endswith("':"):
            cur = int(s[1:-2])
        elif cur is not None and s.startswith("time:"):
            times[cur] = float(s.split()[1])
    return times


def indices(case):
    d = os.path.join(case, "lmrsim", "snapshots")
    return sorted(int(x) for x in os.listdir(d) if x.isdigit())


def _variables(case):
    names, on = [], False
    for line in open(os.path.join(case, "lmrsim", "snapshots", "fluid.metadata")):
        s = line.strip()
        if s.startswith("variables:"):
            on = True
        elif on and s.startswith("- "):
            names.append(s[2:].strip("'\""))
        elif on and s:
            on = False
    return names


class Snapshot:
    def __init__(self, case, index=-1):
        self.case = case
        self.index = indices(case)[-1] if index < 0 else index
        self.time = snapshot_times(case).get(self.index, float("nan"))
        d = os.path.join(case, "lmrsim", "snapshots", "%04d" % self.index)
        self.names = _variables(case)
        fj = os.path.join(d, "amr-forest.json")
        levels = None
        if os.path.exists(fj):
            j = json.load(open(fj))
            if j.get("adapted"):
                self.block_size = j["block_size"]
                # Run blocks (blocks of several leaves) have their own list; otherwise one block per leaf.
                levels = [b[1] for b in j["blocks"]] if "blocks" in j else [leaf[1] for leaf in j["leaves"]]
        nb = len([f for f in os.listdir(d) if re.fullmatch(r"fluid-\d+", f)])
        nv = len(self.names)
        parts = [np.fromfile(os.path.join(d, "fluid-%04d" % b)).reshape(nv, -1) for b in range(nb)]
        self.data = np.concatenate(parts, axis=1)
        n = [p.shape[1] for p in parts]
        self.block = np.repeat(np.arange(nb), n)
        self.level = np.repeat(levels if levels else [0] * nb, n)
        self.nblocks = nb
        self._bins = None

    def __getitem__(self, name):
        return self.data[self.names.index(name)]

    def __len__(self):
        return self.data.shape[1]

    def nearest(self, x, y):
        """The cell whose centre is nearest to each point, by bins of about the mean cell size."""
        cx, cy = self["pos.x"], self["pos.y"]
        if self._bins is None:
            x0, y0 = cx.min(), cy.min()
            h = max(np.sqrt((np.ptp(cx) + 1e-30) * (np.ptp(cy) + 1e-30) / len(cx)), 1e-30)
            bx, by = ((cx - x0) / h).astype(int), ((cy - y0) / h).astype(int)
            nx = bx.max() + 1
            key = by * nx + bx
            order = np.argsort(key, kind="stable")
            start = np.searchsorted(key[order], np.arange(nx * (by.max() + 1) + 1))
            self._bins = (x0, y0, h, nx, by.max() + 1, order, start)
        x0, y0, h, nx, ny, order, start = self._bins
        out = np.empty(np.size(x), dtype=int)
        for k, (px, py) in enumerate(zip(np.ravel(x), np.ravel(y))):
            i0, j0 = int((px - x0) / h), int((py - y0) / h)
            best, bd, r = -1, np.inf, 1
            while True:
                for j in range(max(0, j0 - r), min(ny, j0 + r + 1)):
                    lo, hi = max(0, i0 - r), min(nx - 1, i0 + r)
                    if lo > hi:
                        continue
                    c = order[start[j * nx + lo]:start[j * nx + hi + 1]]
                    if len(c):
                        d = (cx[c] - px) ** 2 + (cy[c] - py) ** 2
                        m = int(np.argmin(d))
                        if d[m] < bd:
                            best, bd = c[m], d[m]
                if (best >= 0 and bd <= (r * h) ** 2) or r > nx + ny:
                    break
                r *= 2
            out[k] = best
        return out


def history(case, part=-1):
    """Per history point: its columns. A restart starts a new file (part 0, 1, ...; -1 the last)."""
    d = os.path.join(case, "lmrsim", "hist")
    files = {}
    for f in os.listdir(d):
        m = re.fullmatch(r"hc-(\d+)-.*\.dat\.(\d+)", f)
        files.setdefault(int(m.group(1)), {})[int(m.group(2))] = os.path.join(d, f)
    out = []
    for ih in sorted(files):
        f = files[ih][sorted(files[ih])[part]]
        names = open(f).readline().split()
        out.append(dict(zip(names, np.loadtxt(f, skiprows=1, ndmin=2).T)))
    return out


def loads(case):
    """
    The surface loads, a list of (time, {group: columns}) over the loads times. lmr writes one file per block
    face, and with in-loop AMR the blocks differ from one time to the next: here they are joined.
    """
    d = os.path.join(case, "lmrsim", "loads")
    out = []
    for line in open(os.path.join(d, "loads-metadata")).readlines()[1:]:
        k, t = line.split()[:2]
        groups, names = {}, None
        for f in sorted(os.listdir(os.path.join(d, k))):
            g = re.fullmatch(r"blk-\d+-bndry-\d+-(.*)\.dat", f).group(1)
            f = os.path.join(d, k, f)
            names = open(f).readline().split()
            groups.setdefault(g, []).append(np.loadtxt(f, skiprows=1, ndmin=2))
        out.append((float(t), {g: dict(zip(names, np.concatenate(a).T)) for g, a in groups.items()}))
    return out


def force(c):
    """The force (x, y, z) on faces from loads(): pressure plus shear, per unit depth in 2D."""
    a = c["area"] * c["outsign"]
    return np.array([np.sum(a * (c["p"] * c["n." + d] + c["tau_wall." + d])) for d in "xyz"])


def cost(case):
    """Steps, final and peak cells, cell-steps (in-loop AMR from regrid.log) and wall time (summary.txt)."""
    log = open(os.path.join(case, "run.log")).read() if os.path.exists(os.path.join(case, "run.log")) else ""
    m = re.findall(r"FINAL-STEP: (\d+)", log)
    steps = int(m[-1]) if m else 0
    rlog = os.path.join(case, "lmrsim", "amr", "regrid.log")
    if os.path.exists(rlog):
        cpb, rows = 64, []
        for line in open(rlog):
            if line.startswith("#"):
                m = re.search(r"cells per block: (\d+)", line)
                cpb = int(m.group(1)) if m else cpb
            else:
                w = line.split()
                # Newer logs give the cells (blocks may differ in size); older ones blocks of cpb cells.
                rows.append((int(w[0]), int(w[4]) if len(w) > 4 else int(w[2]) * cpb))
        cs = sum(c * max(0, (rows[i + 1][0] if i + 1 < len(rows) else steps) - st) for i, (st, c) in enumerate(rows))
        sub = os.path.join(case, "lmrsim", "amr", "cellsteps.txt")
        if os.path.exists(sub):
            cs = sum(int(line.split()[2]) for line in open(sub) if not line.startswith("#"))
        cells, peak = rows[-1][1], max(c for _, c in rows)
    else:
        cells = sum(int(line.split()[3]) for line in open(os.path.join(case, "lmrsim", "blocks.list"))
                    if not line.startswith("#"))
        peak, cs = cells, cells * steps
    wall = None
    s = os.path.join(case, "summary.txt")
    if os.path.exists(s):
        m = re.search(r"wall=([\d.]+)", open(s).read())
        wall = float(m.group(1)) if m else None
    return dict(steps=steps, cells=cells, peak=peak, cellsteps=cs, wall=wall)


def steady_cost(case):
    """Cells, Newton steps, cell-steps and relative residual of a steady run."""
    rows = [l.split() for l in open(os.path.join(case, "lmrsim/diagnostics/nk-diagnostics"))]
    head = rows[0]
    body = [r for r in rows[1:] if len(r) == len(head)]
    steps = [int(r[0]) for r in body]
    rel = [h for h in head if "rel" in h.lower() and "global" in h.lower()] or [h for h in head if "rel" in h.lower()]
    res = float(body[-1][head.index(rel[0])]) if rel else float("nan")
    c = cost(case)
    if not os.path.exists(os.path.join(case, "lmrsim/amr/regrid.log")):
        c["cellsteps"] = c["cells"] * steps[-1]
    c["steps"] = steps[-1]
    return c, res


def flat_wall(s, mu, k=None):
    """
    Along a flat wall at y = 0: x, wall shear, heat flux into the gas (None without the conductivity k(T)) and
    wall pressure, one per column of cells that starts at the wall.

    They come from the first face above the wall, between the first two cells, and the boundary-layer equations
    from there to the wall: tau_w = tau - y dp/dx, q_w = q + tau u (viscous work). The slope between the wall and
    the first cell is not used: on coarse cells lmr's wall treatment leaves a small slip there, which shrinks
    in proportion to the cell, so that a slope taken across it does not converge.
    """
    x, y = s["pos.x"], s["pos.y"]
    # Number the columns by gaps in the sorted x: rounding x instead splits a column whose x lies at a rounding edge.
    by_x = np.argsort(x)
    key = np.empty(len(x), dtype=int)
    key[by_x] = np.cumsum(np.concatenate(([0], np.diff(x[by_x]) > 1.0e-9)))
    o = np.lexsort((y, key))
    first = np.concatenate(([True], np.diff(key[o]) > 0))
    i = np.where(first)[0]
    i = i[i + 1 < len(o)]
    c1, c2 = o[i], o[i + 1]
    y1, y2 = y[c1], y[c2]
    ok = (key[c1] == key[c2]) & (y1 < 0.75 * (y2 - y1))
    c1, c2, y1, y2 = c1[ok], c2[ok], y1[ok], y2[ok]
    T, u, yf = 0.5 * (s["T"][c1] + s["T"][c2]), 0.5 * (s["vel.x"][c1] + s["vel.x"][c2]), 0.5 * (y1 + y2)
    tau = mu(T) * (s["vel.x"][c2] - s["vel.x"][c1]) / (y2 - y1)
    q = None if k is None else -k(T) * (s["T"][c2] - s["T"][c1]) / (y2 - y1) + tau * u
    return x[c1], tau - yf * np.gradient(s["p"][c1], x[c1]), q, s["p"][c1]


def sutherland_air(T):
    """The viscosity of gdtk's ideal-air model."""
    return 1.716e-5 * (T / 273.0) ** 1.5 * (273.0 + 111.0) / (T + 111.0)
