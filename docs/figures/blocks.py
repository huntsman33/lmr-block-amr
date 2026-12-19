"""blocks.py: per-block and per-leaf geometry of a 2D in-loop AMR snapshot read with examples/lmrsnap.py.

A snapshot's blocks are leaves (block_size cells a side) or, with run blocks, groups of same-level leaves
stepped as one block. Each block's cells are stored with i varying fastest. amr-forest.json lists the run
blocks as [root, level, i0, j0, k0, ni, nj, nk] (origin in cells of that level) and the leaves as
[root, level, i, j, k] (in leaves), so every cell's leaf follows from its block and its index there.
The helpers assume blocks aligned with the axes (true for the double Mach, shock tunnel and forward step grids).
"""
import json
import os

import numpy as np


def forest(s):
    """The snapshot's amr-forest.json."""
    d = os.path.join(s.case, "lmrsim", "snapshots", "%04d" % s.index, "amr-forest.json")
    return json.load(open(d))


def block_layout(s):
    """(root, level, i0, j0, ni, nj) per block, in cells of the block's level."""
    j = forest(s)
    bs = j["block_size"]
    if "blocks" in j:
        return [(b[0], b[1], b[2], b[3], b[5], b[6]) for b in j["blocks"]]
    return [(l[0], l[1], l[2] * bs[0], l[3] * bs[1], bs[0], bs[1]) for l in j["leaves"]]


def block_arrays(s, names):
    """Per block: (level, {name: (nj, ni) array}) with 'pos.x' and 'pos.y' always included."""
    lay = block_layout(s)
    names = list(dict.fromkeys(["pos.x", "pos.y"] + list(names)))
    out = []
    start = 0
    for (root, lev, i0, j0, ni, nj) in lay:
        n = ni * nj
        sl = slice(start, start + n)
        out.append((lev, {k: s[k][sl].reshape(nj, ni) for k in names}))
        start += n
    if start != len(s):
        raise ValueError("block sizes in amr-forest.json do not add up to the snapshot's cells")
    return out


def edges(c):
    """Cell edges from cell centres along one axis (uniform spacing within a block)."""
    if len(c) == 1:
        return np.array([c[0] - 0.5, c[0] + 0.5])
    m = 0.5 * (c[1:] + c[:-1])
    return np.concatenate(([2 * c[0] - m[0]], m, [2 * c[-1] - m[-1]]))


def leaf_rectangles(s):
    """One (x0, y0, x1, y1, level) per leaf: its cells' centre extents padded by half a cell."""
    bs = forest(s)["block_size"]
    rects = []
    for (root, lev, i0, j0, ni, nj), (_, a) in zip(block_layout(s), block_arrays(s, [])):
        x, y = a["pos.x"], a["pos.y"]
        for lj in range(nj // bs[1]):
            for li in range(ni // bs[0]):
                cx = x[lj * bs[1]:(lj + 1) * bs[1], li * bs[0]:(li + 1) * bs[0]]
                cy = y[lj * bs[1]:(lj + 1) * bs[1], li * bs[0]:(li + 1) * bs[0]]
                hx = 0.5 * abs(cx[0, 1] - cx[0, 0]) if cx.shape[1] > 1 else 0.0
                hy = 0.5 * abs(cy[1, 0] - cy[0, 0]) if cy.shape[0] > 1 else 0.0
                rects.append((cx.min() - hx, cy.min() - hy, cx.max() + hx, cy.max() + hy, int(lev)))
    return rects


def draw_levels(ax, s, colours, edge="#ffffff", lw=0.3):
    """Fill each leaf with its level's colour and outline it (leaves, whether or not they run merged)."""
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import Rectangle
    rects = leaf_rectangles(s)
    patches = [Rectangle((x0, y0), x1 - x0, y1 - y0) for x0, y0, x1, y1, _ in rects]
    faces = [colours[min(lev, len(colours) - 1)] for *_, lev in rects]
    ax.add_collection(PatchCollection(patches, facecolors=faces, edgecolors=edge, linewidths=lw))
    return rects
