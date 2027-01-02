"""method.py: figure 5, how the method works.

    python3 docs/figures/method.py CASE SNAPSHOT [OUTDIR] [--box=x0,x1,y0,y1]

CASE is a run of an example with axis-aligned blocks (forward step). Top left: a part of its real mesh at that
snapshot, from amr-forest.json; top right: the tree of one level-0 leaf of it, as stored. Bottom, drawn by hand: what
happens at a coarse-fine face (coarsefine.d): prolongation, restriction and the flux correction.
Writes method-schematic.png, .pdf and a caption.
"""
import os
import sys

import numpy as np

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import style  # noqa: E402
from blocks import forest, leaf_rectangles  # noqa: E402

sys.path[:0] = [style.EXAMPLES]
from lmrsnap import Snapshot  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

COL = style.LEVEL_COLOURS
INK, INK2 = style.TEXT, style.TEXT_SECONDARY


def tint(c, f):
    """The colour mixed with white: f = 1 the colour, 0 white."""
    v = np.array([int(c[i:i + 2], 16) for i in (1, 3, 5)]) / 255
    return tuple(1 - f * (1 - v))


def children(leaves, root, lev, i, j):
    """The subtree under a cell of the forest: (level, [subtrees]); a leaf has none."""
    if (root, lev, i, j) in leaves:
        return lev, []
    return lev, [children(leaves, root, lev + 1, 2 * i + a, 2 * j + b) for b in (0, 1) for a in (0, 1)]


def count(t, lev):
    return (t[0] == lev and not t[1]) + sum(count(c, lev) for c in t[1])


def draw_tree(ax, t, x0, x1, y, dy, size):
    """Nodes as squares coloured by level; solid where the node is a leaf (a block of the mesh), hollow where it was split."""
    lev, kids = t
    x = 0.5 * (x0 + x1)
    w = (x1 - x0) / 4
    for k, c in enumerate(kids):
        xc = x0 + (k + 0.5) * w
        ax.plot([x, xc], [y, y - dy], color=INK2, lw=0.7, zorder=1)
        draw_tree(ax, c, x0 + k * w, x0 + (k + 1) * w, y - dy, dy, size)
    ax.plot([x], [y], "s", ms=size[lev], mfc=COL[lev] if not kids else style.SURFACE, mec=COL[lev] if lev else INK2,
            mew=1.2, zorder=2)


def mesh_panel(ax, s, box):
    x0, x1, y0, y1 = box
    j = forest(s)
    rects = [(r, l) for r, l in zip(leaf_rectangles(s), leaf_order(s))]
    leaves = {(l[0], l[1], l[2], l[3]) for l in j["leaves"]}
    inside = lambda r: r[0] > x0 - 1e-9 and r[2] < x1 + 1e-9 and r[1] > y0 - 1e-9 and r[3] < y1 + 1e-9
    for r, _ in rects:
        ax.add_patch(Rectangle((r[0], r[1]), r[2] - r[0], r[3] - r[1], fc=COL[r[4]], ec="#ffffff", lw=0.7))
    # The level-0 leaf shown as a tree: both levels below it are leaves somewhere.
    roots = {}
    for r, (root, lev, i, k) in rects:
        q = (root, i >> lev, k >> lev)
        a = roots.setdefault(q, [np.inf, np.inf, -np.inf, -np.inf])
        a[:] = [min(a[0], r[0]), min(a[1], r[1]), max(a[2], r[2]), max(a[3], r[3])]
    best = None
    for q, a in roots.items():
        t = children(leaves, q[0], 0, q[1], q[2])
        n1, n2 = count(t, 1), count(t, 2)
        if inside(a) and n1 and n2 and (best is None or abs(n1 - 2) < best[0]):
            best = (abs(n1 - 2), a, t)
    # The cells of one leaf per level, the nearest to the chosen root.
    _, a, t = best
    c = np.array([0.5 * (a[0] + a[2]), 0.5 * (a[1] + a[3])])
    for lev in range(3):
        cand = [r for r, _ in rects if r[4] == lev and inside(r) and (lev == 0 or not (r[0] > a[0] - 1e-9 and r[2] < a[2] + 1e-9
                                                                                     and r[1] > a[1] - 1e-9 and r[3] < a[3] + 1e-9))]
        r = min(cand, key=lambda r: np.hypot(0.5 * (r[0] + r[2]) - c[0], 0.5 * (r[1] + r[3]) - c[1]))
        for f in np.linspace(0, 1, 9)[1:-1]:
            ax.plot([r[0] + f * (r[2] - r[0])] * 2, [r[1], r[3]], color=INK, lw=0.35)
            ax.plot([r[0], r[2]], [r[1] + f * (r[3] - r[1])] * 2, color=INK, lw=0.35)
        ax.add_patch(Rectangle((r[0], r[1]), r[2] - r[0], r[3] - r[1], fill=False, ec=INK, lw=0.7))
    ax.add_patch(Rectangle((a[0], a[1]), a[2] - a[0], a[3] - a[1], fill=False, ec=INK, lw=2.0, zorder=5))
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    return t


def leaf_order(s):
    """(root, level, i, j) per rectangle of leaf_rectangles, in leaves of that level."""
    from blocks import block_layout
    j = forest(s)
    bs, f = j["block_size"], lambda lev: 2 ** (j["max_level"] - lev)
    return [(root, lev, i0 // (bs[0] * f(lev)) + li, j0 // (bs[1] * f(lev)) + lj) for root, lev, i0, j0, ni, nj in block_layout(s)
            for lj in range(nj // bs[1]) for li in range(ni // bs[0])]


def face_panel(ax, kind):
    """Coarse cells (2 wide) on the left of the face x = 0, fine cells (1 wide) on the right."""
    cc, fc = COL[1], COL[2]
    for i in (-2, -1):
        for j in (0, 1):
            ax.add_patch(Rectangle((2 * i, 2 * j), 2, 2, fc=tint(cc, 0.28), ec=cc, lw=1.0))
    for i in range(4):
        for j in range(4):
            ax.add_patch(Rectangle((i, j), 1, 1, fc=tint(fc, 0.28), ec=fc, lw=1.0))
    ax.plot([0, 0], [0, 4], color=INK, lw=2.0, zorder=4)
    arrow = dict(arrowstyle="-|>", mutation_scale=7, lw=0.9, color=INK, shrinkA=2.5, shrinkB=3.0)
    dot = dict(ls="none", color=INK, zorder=6)
    if kind == "prolong":     # the fine block's two ghost layers lie in the first coarse cell
        for i in (-2, -1):
            for j in range(4):
                ax.add_patch(Rectangle((i, j), 1, 1, fill=False, ec=fc, lw=1.3, ls=(0, (2.5, 1.5)), zorder=3))
        for J in (1, 3):
            ax.plot([-1], [J], "o", ms=5, **dot)
            for i in (-1.5, -0.5):
                for d in (-0.5, 0.5):
                    ax.plot([i], [J + d], "o", ms=3.2, mfc=style.SURFACE, mec=INK, zorder=6)
                    ax.annotate("", (i, J + d), (-1, J), arrowprops=arrow, zorder=5)
    elif kind == "restrict":  # the coarse block's two ghost layers each cover 2 x 2 fine cells
        for i in (0, 1):
            for j in (0, 1):
                ax.add_patch(Rectangle((2 * i, 2 * j), 2, 2, fill=False, ec=cc, lw=1.7, ls=(0, (2.5, 1.5)), zorder=3))
                x, y = 2 * i + 1, 2 * j + 1
                ax.plot([x], [y], "o", ms=5, mfc=style.SURFACE, mec=INK, zorder=6)
                for a in (-0.5, 0.5):
                    for b in (-0.5, 0.5):
                        ax.plot([x + a], [y + b], "o", ms=3.2, **dot)
                        ax.annotate("", (x, y), (x + a, y + b), arrowprops=arrow, zorder=5)
    else:                     # the coarse flux is the sum of the fine ones
        big = dict(arrow, mutation_scale=9, lw=1.3, shrinkA=0, shrinkB=0)
        for J in (1, 3):
            for d in (-0.5, 0.5):
                ax.annotate("", (0.85, J + d), (0.06, J + d), arrowprops=dict(big, color=INK), zorder=5)
            ax.annotate("", (-0.1, J), (-1.5, J), arrowprops=dict(big, lw=2.4, mutation_scale=13), zorder=5)
            ax.text(-1.6, J, "F", ha="right", va="center", fontsize=9, style="italic")
            ax.text(0.98, J + 0.5, "f₂", ha="left", va="center", fontsize=9, style="italic")
            ax.text(0.98, J - 0.5, "f₁", ha="left", va="center", fontsize=9, style="italic")
    ax.text(-2, 4.18, "coarse", ha="center", va="bottom", fontsize=8, color=INK2)
    ax.text(2, 4.18, "fine", ha="center", va="bottom", fontsize=8, color=INK2)
    ax.set_xlim(-4.1, 4.1)
    ax.set_ylim(-0.1, 4.75)
    ax.set_aspect("equal")
    ax.axis("off")


def main(case, index, outdir, box):
    s = Snapshot(case, index)
    fig = plt.figure(figsize=(style.FULL_WIDTH_IN, 5.15))
    a = fig.add_axes([0.02, 0.475, 0.46, 0.475])
    t = mesh_panel(a, s, box)
    a.text(1.0, 0.1, "the step", ha="center", va="center", fontsize=8, color=INK2)
    a.set_title("(a) The mesh: blocks of 8 × 8 cells at every level", loc="left")
    b = fig.add_axes([0.52, 0.475, 0.47, 0.475])
    b.set_title("(b) The outlined block as a tree", loc="left")
    draw_tree(b, t, 0, 1, 2, 1, (17, 12, 6))
    b.set_xlim(-0.02, 1.02)
    b.set_ylim(-0.62, 2.35)
    b.axis("off")
    b.text(0.57, 2, "level-0 block, split", va="center", fontsize=8)
    b.plot([0.03], [-0.42], "s", ms=7, mfc=INK2, mec=INK2)
    b.text(0.055, -0.42, "block in the mesh", va="center", fontsize=8)
    b.plot([0.42], [-0.42], "s", ms=7, mfc=style.SURFACE, mec=INK2, mew=1.2)
    b.text(0.445, -0.42, "split into 4 (8 in 3D)", va="center", fontsize=8)
    for k, (kind, title, text) in enumerate((
            ("prolong", "(c) Fine ghost cells", "coarse value + limited slope"),
            ("restrict", "(d) Coarse ghost cells", "volume average of the fine cells"),
            ("reflux", "(e) Fluxes through the face", "F A = f₁ A₁ + f₂ A₂, so none is lost"))):
        ax = fig.add_axes([0.02 + 0.33 * k, 0.125, 0.3, 0.25])
        face_panel(ax, kind)
        fig.text(0.02 + 0.33 * k, 0.395, title, fontsize=9, va="bottom")
        fig.text(0.17 + 0.33 * k, 0.115, text, fontsize=8, ha="center", va="top", color=INK)
    style.level_legend(fig, 40, 2, "per L")
    w = style.save(fig, "method-schematic", outdir)
    cap = (f"How the method works. (a) Part of a real mesh (forward step, t = {s.time * Snapshot(case, 0)['a'][0]:.1f} L/a, base 40 cells per L + 2 levels): every block has "
           "8 × 8 cells, drawn in one block of each level, and neighbours differ by at most one level. (Complete groups of 4 may be stepped as one 16 × 16 block; not shown.) (b) The outlined block's tree, from "
           "amr-forest.json. (c-e) At a coarse-fine face: ghost cells dashed, values read solid, values set hollow. "
           f"Commit {style.commit()}.")
    w.append(style.write_caption(outdir, "method-schematic", cap))
    print("\n".join(w + [cap]))


if __name__ == "__main__":
    opt = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    arg = [a for a in sys.argv[1:] if not a.startswith("--")]
    if len(arg) < 2:
        sys.exit(__doc__)
    main(arg[0].rstrip("/"), int(arg[1]), arg[2] if len(arg) > 2 else os.path.join(style.REPO, "docs", "img"),
         [float(v) for v in opt.get("box", "0.2,1.4,0,1").split(",")])
