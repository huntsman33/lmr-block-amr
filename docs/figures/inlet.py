"""inlet.py: figure 10, the scramjet inlet at its design point with its refinement.

    python3 docs/figures/inlet.py CASE [OUTDIR]

CASE is a finished run of examples/scramjet-inlet (`./run-study.sh amr 3`, base 16 + 3 levels). Top: pressure
over the free stream's, with the shocks of oblique-shock theory (theory.py) dashed; bottom: the levels.
Writes scramjet-inlet.png, .pdf and a caption with validate.py's numbers.
"""
import os
import sys

import numpy as np

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import style  # noqa: E402
from blocks import draw_field, draw_leaves  # noqa: E402

validate = style.load_validate("scramjet-inlet")
from lmrsnap import Snapshot  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402


def main(case, outdir):
    s, s0, r = Snapshot(case), Snapshot(case, 0), validate.measure(case)
    S = validate.SOL
    lmax = int(s.level.max())
    fig, (a, b) = plt.subplots(2, 1, figsize=(style.FULL_WIDTH_IN, 4.1), sharex=True)
    fig.subplots_adjust(left=0.08, right=0.9, top=0.94, bottom=0.17, hspace=0.05)
    m = draw_field(a, s, s["p"] / s0["p"][0], cmap="viridis", norm=LogNorm(1, 30))
    draw_leaves(b, s, style.LEVEL_COLOURS)
    (xl, yl), (xk, yk), (xs, ys) = S["lip"], S["kink"], S["shoulder"]
    for k, (p, q) in enumerate((((0, 0), (xl, yl)), ((xk, yk), (xl, yl)), ((xl, yl), (xs, ys)))):
        a.plot(*zip(p, q), color="#ffffff", lw=0.9, ls=(0, (4, 3)), label="shocks, exact" if k == 0 else None)
    x1 = xs + 0.8
    for ax in (a, b):
        ax.plot([0, xk, xs, x1], [0, yk, ys, ys], color=style.TEXT, lw=1.2, solid_capstyle="butt")  # ramps
        ax.plot([xl, x1], [1, 1], color=style.TEXT, lw=1.6, solid_capstyle="butt", clip_on=False)   # cowl
        ax.set_aspect("equal")
        ax.set_xlim(-0.25, x1)
        ax.set_ylim(0, 1.005)
        ax.set_ylabel("y / H")
        ax.set_yticks([0, 0.5, 1])
    a.text(1.0, 0.72, "free stream, Mach 6", color="#ffffff", fontsize=8, ha="center")
    a.text(1.0, 0.045, "ramps 8° + 8°", color=style.TEXT, fontsize=8)
    a.text(x1, 1.04, "cowl", color=style.TEXT, fontsize=8, ha="right")
    b.set_xlabel("x / H")
    a.set_title("Pressure over the free stream's (dashed: shocks from oblique-shock theory)", loc="left")
    b.set_title("Refinement: each 8 × 8-cell leaf filled by its level", loc="left")
    fig.canvas.draw()
    p = a.get_position()
    cb = fig.colorbar(m, cax=fig.add_axes([0.915, p.y0, 0.014, p.height]))
    cb.outline.set_visible(False)
    cb.ax.minorticks_off()
    cb.set_ticks([1, 3, 10, 30], labels=["1", "3", "10", "30"])
    style.level_legend(fig, 16, lmax, "over H")
    w = style.save(fig, "scramjet-inlet", outdir)
    uni = 8.5 * 16 * 16 * 4 ** lmax
    cap = (f"Planar two-ramp scramjet inlet at Mach 6, design point: base 16 cells over the capture height H + {lmax} levels of "
           f"8 × 8-cell leaves. Mean pressure error over the inlet {r['L1']:.2f}% (oblique-shock theory), isolator pressure "
           f"{r['regions'][2][0]:+.2f}%. The saving is modest because the shocks span the inlet: {r['cells']:,} cells at the end, "
           f"{100 * r['cells'] / uni:.0f}% of the uniform mesh of the finest cells; {r['cellsteps']:.2e} cell-steps. "
           f"Commit {style.commit()}.")
    w.append(style.write_caption(outdir, "scramjet-inlet", cap))
    print("\n".join(w + [cap]))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1].rstrip("/"), sys.argv[2] if len(sys.argv) > 2 else os.path.join(style.REPO, "docs", "img"))
