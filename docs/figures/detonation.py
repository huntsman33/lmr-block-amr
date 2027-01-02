"""detonation.py: figure 9, the oblique detonation: field against the exact solution, and convergence.

    python3 docs/figures/detonation.py STUDY [OUTDIR]

STUDY holds finished runs of examples/detonation-wave: uniform-64, -128, -256, amr-L1, amr-L2.
detonation.png: density of the finest AMR run, the exact Powers-Aslam density on the same cells, and the levels.
detonation-l1.{png,pdf,csv}: L1 errors (validate.py, the whole region behind the wave) against cells at the end.
"""
import csv
import os
import sys

import numpy as np

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import style  # noqa: E402
from blocks import draw_field, draw_leaves  # noqa: E402

validate = style.load_validate("detonation-wave")
from lmrsnap import Snapshot  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402


def field(case, outdir):
    s, r = Snapshot(case), validate.measure(case)
    X = s["pos.x"] * validate.SB - s["pos.y"] * validate.CB
    ex = np.where(X > 0, validate.exact(np.maximum(X, 0))[1], validate.RHO1)
    lmax = int(s.level.max())
    fig, axs = plt.subplots(1, 3, figsize=(style.FULL_WIDTH_IN, 3.25), sharey=True)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.93, bottom=0.31, wspace=0.07)
    kw = dict(cmap="viridis", vmin=1.0, vmax=np.ceil(10 * ex.max()) / 10)
    m = draw_field(axs[0], s, s["rho"], **kw)
    draw_field(axs[1], s, ex, **kw)
    draw_leaves(axs[2], s, style.LEVEL_COLOURS)
    for ax, t in zip(axs, ("Density, AMR (kg/m³)", "Density, exact", "Refinement levels")):
        ax.set_aspect("equal")
        ax.set_xlim(-0.25, 1.75)
        ax.set_ylim(0, 2)
        ax.set_title(t, loc="left")
        ax.set_xlabel("x (m)")
        ax.set_xticks([0, 0.5, 1, 1.5])
        ax.set_yticks([0, 0.5, 1, 1.5, 2])
    axs[0].set_ylabel("y (m)")
    fig.canvas.draw()
    p, q = axs[0].get_position(), axs[1].get_position()
    fig.colorbar(m, cax=fig.add_axes([p.x0 + 0.1, 0.085, q.x1 - p.x0 - 0.2, 0.025]), orientation="horizontal").outline.set_visible(False)
    p = axs[2].get_position()
    style.level_legend(fig, 64, lmax, "a side", loc="center", bbox_to_anchor=(0.5 * (p.x0 + p.x1), 0.085), ncol=1, labelspacing=0.25)
    w = style.save(fig, "detonation", outdir, pdf=False, png_300=True)
    cap = (f"Oblique detonation (Powers and Aslam 2006, Mach 3, one reaction A → B), steady: base 64 × 64 cells + {lmax} levels of "
           f"8 × 8-cell leaves, against the exact solution on the same cells. Wave angle {r['angle']:.3f}° (exact 45°); L1 density error "
           f"behind the wave {r['all'][0]:.3f}%. {r['cells']:,} cells at the end, {r['cellsteps']:.2e} cell-steps. Commit {style.commit()}.")
    w.append(style.write_caption(outdir, "detonation", cap))
    print("\n".join(w + [cap]))


def convergence(study, outdir):
    rows = []
    for kind, names in (("uniform", ("uniform-64", "uniform-128", "uniform-256")), ("AMR", ("amr-L1", "amr-L2"))):
        for n in names:
            r = validate.measure(os.path.join(study, n))
            rows.append(dict(run=n, kind=kind, cells=r["cells"], cellsteps=r["cellsteps"], rho=r["all"][0], p=r["all"][1], B=r["all"][2]))
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "detonation-l1.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        for r in rows:
            w.writerow({k: "%.4g" % v if isinstance(v, float) else v for k, v in r.items()})
    fig, axs = plt.subplots(1, 3, figsize=(style.FULL_WIDTH_IN, 2.75), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.085, right=0.985, top=0.9, bottom=0.19, wspace=0.08)
    u, a = [r for r in rows if r["kind"] == "uniform"], [r for r in rows if r["kind"] == "AMR"]
    cu, ca = [r["cells"] for r in u], [r["cells"] for r in a]
    for ax, k, t in zip(axs, ("rho", "p", "B"), ("Density", "Pressure", "Product mass fraction")):
        y = [r[k] for r in u]
        g = np.array([cu[0], cu[-1]], float)
        ax.plot(g, y[0] * 1.35 * np.sqrt(g[0] / g), color=style.TEXT_SECONDARY, lw=0.8, ls=(0, (4, 3)), label="first order")
        ax.plot(cu, y, "-o", color=style.SERIES[0], lw=1.6, ms=5, label="uniform")
        ax.plot(ca, [r[k] for r in a], "-s", color=style.SERIES[1], lw=1.6, ms=5, label="AMR, base 64 + 1, 2 levels")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_title(t, loc="left")
        ax.set_xlabel("cells at the end")
        ax.grid(True, which="major", color=style.GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.set_ylim(0.2, 3)
        ax.set_xlim(3e3, 9e4)
        ax.set_yticks([0.2, 0.5, 1, 2])
        ax.set_yticklabels(["0.2%", "0.5%", "1%", "2%"])
        ax.minorticks_off()
        ax.set_xticks([4e3, 1.6e4, 6.4e4])
        ax.set_xticklabels(["4,000", "16,000", "64,000"])
    axs[0].set_ylabel("L1 error behind the wave")
    axs[0].legend(loc="lower left")
    w = [os.path.join(outdir, "detonation-l1.csv")] + style.save(fig, "detonation-l1", outdir)
    o = np.log2(u[-2]["rho"] / u[-1]["rho"])
    cap = ("Oblique detonation: L1 errors behind the wave against the exact solution (validate.py), wave included. "
           f"Observed order of the density on the two finest uniform meshes: {o:.2f}. AMR with 1 and 2 levels has the error of uniform 128 and 256 "
           f"({a[0]['rho']:.3f}% and {a[1]['rho']:.3f}% against {u[1]['rho']:.3f}% and {u[2]['rho']:.3f}%) with {u[1]['cells'] / a[0]['cells']:.1f}× and "
           f"{u[2]['cells'] / a[1]['cells']:.1f}× fewer cells. Commit {style.commit()}.")
    w.append(style.write_caption(outdir, "detonation-l1", cap))
    print("\n".join(w + [cap]))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    st, out = sys.argv[1].rstrip("/"), sys.argv[2] if len(sys.argv) > 2 else os.path.join(style.REPO, "docs", "img")
    field(os.path.join(st, "amr-L2"), out)
    convergence(st, out)
