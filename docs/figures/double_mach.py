"""double_mach.py: figure 1, the double Mach reflection at t = 0.2 with its refinement.

    python3 docs/figures/double_mach.py CASE [OUTDIR]

CASE is a finished run of examples/double-mach (e.g. `./run-study.sh amr 3`, base 48 + 3 levels).
Top: numerical schlieren, exp(-K |grad rho| / max |grad rho|), worked out block by block, with the
triple point from examples/double-mach/validate.py and an inset on the triple point and the wall jet.
Bottom: each leaf filled with its level's colour. Writes double-mach-amr.png (README width), .pdf and
a caption with the numbers it quotes.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE]
import style  # noqa: E402  (sets the matplotlib style)
from blocks import block_arrays, draw_levels, edges  # noqa: E402

sys.path[:0] = [os.path.join(style.EXAMPLES, "double-mach"), style.EXAMPLES]
from lmrsnap import Snapshot, cost  # noqa: E402
import validate  # noqa: E402  (examples/double-mach/validate.py)

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch, Rectangle  # noqa: E402

K = 25.0            # schlieren contrast
XMAX = validate.TIP + 3.0


def schlieren_blocks(s):
    """Per block: (x edges, y edges, |grad rho|)."""
    out = []
    for lev, a in block_arrays(s, ["rho"]):
        x, y, r = a["pos.x"][0, :], a["pos.y"][:, 0], a["rho"]
        gy, gx = np.gradient(r, y, x) if r.shape[0] > 1 and r.shape[1] > 1 else (np.zeros_like(r), np.zeros_like(r))
        out.append((edges(x), edges(y), np.hypot(gx, gy)))
    return out


def draw_schlieren(ax, blocks, gmax):
    for xe, ye, g in blocks:
        ax.pcolormesh(xe, ye, np.exp(-K * g / gmax), cmap="gray", vmin=0.0, vmax=1.0, shading="flat",
                      rasterized=True)


def main(case, outdir):
    s = Snapshot(case)
    m = validate.measure(case)
    c = cost(case)
    blocks = schlieren_blocks(s)
    gmax = max(g.max() for *_, g in blocks)
    lmax = int(s.level.max())

    # Base resolution: any block's cell size, scaled to level 0.
    lev0, arr0 = block_arrays(s, [])[0]
    base = int(round(1.0 / (abs(arr0["pos.x"][0, 1] - arr0["pos.x"][0, 0]) * 2 ** lev0)))
    bs = validate_block_size(s)

    # Zoom: from behind the triple point down to the wall jet and the foot of the Mach stem.
    x3, y3 = m["x3"], m["y3"]
    zx0, zx1, zy0, zy1 = x3 - 0.55, x3 + 0.22, 0.0, min(1.0, y3 + 0.14)
    wm, wz = XMAX, (zx1 - zx0) / (zy1 - zy0)  # widths for equal heights at equal aspect
    fig = plt.figure(figsize=(style.FULL_WIDTH_IN, 3.9))
    gs = fig.add_gridspec(2, 2, width_ratios=[wm, wz], wspace=0.06, hspace=0.32,
                          left=0.075, right=0.99, top=0.92, bottom=0.2)
    a1, z1 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])
    a2, z2 = fig.add_subplot(gs[1, 0], sharex=a1), fig.add_subplot(gs[1, 1], sharex=z1)
    ring = dict(marker="o", ms=7, mfc="none", mec=style.SERIES[1], mew=1.4, ls="none")
    for a, z, draw in ((a1, z1, lambda ax: draw_schlieren(ax, blocks, gmax)),
                       (a2, z2, lambda ax: draw_levels(ax, s, style.LEVEL_COLOURS))):
        draw(a)
        draw(z)
        a.set_xlim(0.0, XMAX)
        a.set_ylim(0.0, 1.0)
        a.set_ylabel("y / L")
        z.set_xlim(zx0, zx1)
        z.set_ylim(zy0, zy1)
        for ax in (a, z):
            ax.set_aspect("equal")
        z.set_yticks([])
        for sp in z.spines.values():
            sp.set_visible(True)
            sp.set_color(style.TEXT_SECONDARY)
            sp.set_linewidth(0.6)
        a.add_patch(Rectangle((zx0, zy0), zx1 - zx0, zy1 - zy0, fill=False, ec=style.TEXT, lw=0.7, ls=(0, (3, 2))))
        a.plot([x3], [y3], **ring)
        z.plot([x3], [y3], **ring)
    plt.setp(a1.get_xticklabels(), visible=False)
    plt.setp(z1.get_xticklabels(), visible=False)
    a2.set_xlabel("x / L")
    z2.set_xlabel("x / L")
    z2.set_xticks([round(v, 1) for v in np.arange(np.ceil(zx0 * 10) / 10, zx1, 0.2)])
    a1.annotate("triple point", (x3, y3), xytext=(x3 - 0.75, y3 + 0.3), color=style.TEXT, fontsize=8,
                arrowprops=dict(arrowstyle="-", color=style.TEXT_SECONDARY, lw=0.6), ha="right", va="center",
                bbox=dict(boxstyle="round,pad=0.2", fc=style.SURFACE, ec="none", alpha=0.85))
    a1.set_title("Numerical schlieren, t = %.2f" % m["t"], loc="left")
    z1.set_title("Triple point and wall jet", loc="left")
    a2.set_title("Refinement: each %d × %d-cell leaf filled by its level" % tuple(bs), loc="left")
    names = ["base, %d cells per L" % base] + ["level %d, %d per L" % (k, base * 2 ** k) for k in range(1, lmax + 1)]
    fig.legend(handles=[Patch(fc=style.LEVEL_COLOURS[k], ec="none", label=names[k]) for k in range(lmax + 1)],
               loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=lmax + 1, handlelength=1.2, columnspacing=1.6)

    written = style.save(fig, "double-mach-amr", outdir)
    cap = (f"Double Mach reflection (Mach 10 shock on a 30° wedge) at t = {m['t']:.2f}: base {base} cells per L "
           f"+ {lmax} levels of {bs[0]} × {bs[1]}-cell leaves. "
           f"Triple-point angle {m['chi']:.2f}° (validate.py). {c['cells']:,} cells at the end; "
           f"{c['cellsteps']:.2e} cell-steps. Commit {style.commit()}.")
    written.append(style.write_caption(outdir, "double-mach-amr", cap))
    print("\n".join(written))
    print(cap)


def validate_block_size(s):
    from blocks import forest
    return forest(s)["block_size"][:2]


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1].rstrip("/"), sys.argv[2] if len(sys.argv) > 2 else os.path.join(style.REPO, "docs", "img"))
