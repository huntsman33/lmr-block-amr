"""forward_step.py: figure 11, the Mach 3 forward step at t = 4 with its refinement.

    python3 docs/figures/forward_step.py CASE [OUTDIR]

CASE is a finished run of examples/forward-step (`./run-study.sh amr`, base 40 + 2 levels). Top: density over the
inflow's; bottom: each leaf filled with its level's colour. Writes forward-step-amr.png, .pdf and a caption.
"""
import os
import sys

import numpy as np

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import style  # noqa: E402
from blocks import draw_field, draw_leaves  # noqa: E402

sys.path[:0] = [style.EXAMPLES]
from lmrsnap import Snapshot, cost  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402


def main(case, outdir):
    s, s0, c = Snapshot(case), Snapshot(case, 0), cost(case)
    rho1, t = s0["rho"][0], s.time * s0["a"][0]
    lmax = int(s.level.max())
    share = [100 * s["vol"][s.level == k].sum() / s["vol"].sum() for k in range(lmax + 1)]
    fig, (a, b) = plt.subplots(2, 1, figsize=(style.FULL_WIDTH_IN, 5.35), sharex=True)
    fig.subplots_adjust(left=0.07, right=0.9, top=0.95, bottom=0.13, hspace=0.16)
    m = draw_field(a, s, s["rho"] / rho1, cmap="viridis", vmin=0, vmax=np.ceil(s["rho"].max() / rho1))
    draw_leaves(b, s, style.LEVEL_COLOURS)
    for ax in (a, b):
        ax.set_aspect("equal")
        ax.set_xlim(0, 3)
        ax.set_ylim(0, 1)
        ax.set_ylabel("y / L")
    b.set_xlabel("x / L")
    a.set_title("Density over the inflow's, t = %.1f L/a" % t, loc="left")
    b.set_title("Refinement: each 8 × 8-cell leaf filled by its level", loc="left")
    p = a.get_position()
    fig.colorbar(m, cax=fig.add_axes([0.915, p.y0, 0.014, p.height])).outline.set_visible(False)
    style.level_legend(fig, 40, lmax, "per L")
    w = style.save(fig, "forward-step-amr", outdir)
    cap = (f"Mach 3 flow over a forward-facing step at t = {t:.1f} L/a: base 40 cells per L + {lmax} levels of 8 × 8-cell leaves. "
           f"{c['cells']:,} cells at the end, {c['cellsteps']:.2e} cell-steps; levels 0 to {lmax} cover "
           + ", ".join("%.0f%%" % q for q in share) + f" of the domain. Commit {style.commit()}.")
    w.append(style.write_caption(outdir, "forward-step-amr", cap))
    print("\n".join(w + [cap]))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1].rstrip("/"), sys.argv[2] if len(sys.argv) > 2 else os.path.join(style.REPO, "docs", "img"))
