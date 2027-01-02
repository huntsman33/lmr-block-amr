"""shock_tunnel.py: figures 6 and 7, the ideal-gas reflected shock tunnel.

    python3 docs/figures/shock_tunnel.py STUDY [OUTDIR]

STUDY holds finished runs of examples/shock-tunnel made with TUNNEL_DTHIST=0.01: uniform-16 to -128 and amr-L3
(amr-L3 also with TUNNEL_DTPLOT=0.02, a snapshot per row of the x-t diagram).
shock-tunnel-xt.{png,pdf}: pressure (log scale) and refinement level along the tube (y = 0.76, above the nozzle
entry) against time, with the waves of one-dimensional theory (theory.py).
shock-tunnel-p5.{png,pdf}: the end-wall pressure on every mesh against the theory's reservoir.
"""
import math
import os
import sys

import numpy as np

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import style  # noqa: E402

validate = style.load_validate("shock-tunnel")
from lmrsnap import Snapshot, cost, history, indices, snapshot_times  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import ListedColormap, LogNorm  # noqa: E402

S = validate.S
Y = 0.76  # just off a leaf edge (0.75), so that the line lies in one cell everywhere
MESHES = (16, 32, 64, 128)


def units(case):
    """The driven gas's pressure and sound speed."""
    s = Snapshot(case, 0)
    i = int(np.argmin(np.abs(s["pos.x"] - 2.5)))
    return s["p"][i], s["a"][i]


def xt(case, n=1280):
    """Times, x, and p/p1 and level on (time, x); n samples along the tube, each from the cell it lies in."""
    p1, a1 = units(case)
    x = -5 + (np.arange(n) + 0.5) * 10 / n
    T = snapshot_times(case)
    t, p, lev = [], [], []
    for k in indices(case):
        s = Snapshot(case, k)
        near = np.where(np.abs(s["pos.y"] - Y) < 0.05)[0]           # cells by the line: aligned with it in the tube
        X, D = s["pos.x"][near], np.abs(s["pos.y"][near] - Y)
        h = 0.5 / (16 * 2.0 ** s.level[near])                        # half a cell
        on = near[(D < h) & (X < 5)]
        on = on[np.argsort(s["pos.x"][on])]
        xe = s["pos.x"][on] + 0.5 / (16 * 2.0 ** s.level[on])        # right edges
        c = on[np.minimum(np.searchsorted(xe, x - 1e-9), len(on) - 1)]
        t.append(T[k] * a1)
        p.append(s["p"][c] / p1)
        lev.append(s.level[c])
    return np.array(t), x, np.array(p), np.array(lev)


def figure_xt(case, outdir):
    t, x, p, lev = xt(case)
    te = np.concatenate(([t[0]], 0.5 * (t[1:] + t[:-1]), [t[-1]]))
    xe = np.linspace(-5, 5, len(x) + 1)
    lmax = int(lev.max())
    fig, axs = plt.subplots(1, 2, figsize=(style.FULL_WIDTH_IN, 3.9), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.065, right=0.985, top=0.93, bottom=0.235, wspace=0.07)
    m = axs[0].pcolormesh(xe, te, p, cmap="viridis", norm=LogNorm(0.5, 60), shading="flat", rasterized=True)
    axs[1].pcolormesh(xe, te, lev, cmap=ListedColormap(style.LEVEL_COLOURS[:lmax + 1]), vmin=-0.5, vmax=lmax + 0.5,
                      shading="flat", rasterized=True)
    tr = 5 / S["Ms"]
    a4, a3 = math.sqrt(S["T4"]), math.sqrt(S["T2"])
    for ax, col in zip(axs, ("#ffffff", style.TEXT)):
        kw = dict(color=col, lw=0.9, ls=(0, (4, 3)))
        ax.plot([0, 5], [0, tr], **kw)                                         # incident shock
        ax.plot([5, 5 - S["Wr"] * (t[-1] - tr)], [tr, t[-1]], **kw)             # reflected shock
        ax.plot([0, -5], [0, 5 / a4], **kw)                                    # head of the expansion
        ax.set_xlim(-5, 5)
        ax.set_ylim(0, t[-1])
        ax.set_xlabel("x / h")
    axs[0].set_ylabel("time, t a₁ / h")
    axs[0].set_title("Pressure over the fill pressure", loc="left")
    axs[1].set_title("Refinement level", loc="left")
    kw = dict(color="#ffffff", fontsize=8, ha="center", va="center", rotation_mode="anchor")
    sl = lambda dx, dt: math.degrees(math.atan2(dt / t[-1] * 3.9 * 0.695, dx / 10 * style.FULL_WIDTH_IN * 0.445))
    axs[0].text(3.1, 0.72, "incident shock", rotation=sl(3, 1), **dict(kw))
    axs[0].text(2.35, 3.85, "reflected shock", rotation=sl(-S["Wr"], 1) - 180, **dict(kw, color=style.TEXT))
    axs[0].text(-2.9, 1.08, "expansion", rotation=sl(-a4, 1) - 180, **dict(kw, color=style.TEXT))
    fig.canvas.draw()
    q = axs[0].get_position()
    cb = fig.colorbar(m, cax=fig.add_axes([q.x0 + 0.06, 0.085, q.width - 0.12, 0.022]), orientation="horizontal")
    cb.outline.set_visible(False)
    cb.ax.minorticks_off()
    cb.set_ticks([1, 3, 10, 30, 60], labels=["1", "3", "10", "30", "60"])
    q = axs[1].get_position()
    style.level_legend(fig, 16, lmax, "per h", loc="center", bbox_to_anchor=(0.5 * (q.x0 + q.x1), 0.07), ncol=2)
    w = style.save(fig, "shock-tunnel-xt", outdir, png_300=True)
    c = cost(case)
    cap = (f"Ideal-gas reflected shock tunnel, Mach {S['Ms']:.0f} incident shock: pressure and refinement level along the tube "
           f"(y = {Y} h, h the half-height; the end wall is at x = 5 h) against time, {len(t)} snapshots. Base 16 cells per h + {lmax} levels. "
           "Dashed: one-dimensional theory for the incident shock, the reflected shock (with the nozzle's mass flow taken out) and the "
           "head of the driver's expansion. While the nozzle starts, the pressure behind the reflected shock is below the "
           "theory's (shock-tunnel-p5) and the shock falls behind it. The driver is tailored, so the contact surface has no jump and none appears. "
           f"{c['cellsteps']:.2e} cell-steps. Commit {style.commit()}.")
    w.append(style.write_caption(outdir, "shock-tunnel-xt", cap))
    print("\n".join(w + [cap]))


def figure_p5(study, outdir):
    fig, ax = plt.subplots(figsize=(style.FULL_WIDTH_IN, 3.1))
    fig.subplots_adjust(left=0.07, right=0.985, top=0.97, bottom=0.145)
    runs = [("uniform-%d" % n, "uniform %d" % n, col, 1.1 if n < MESHES[-1] else 3.2) for n, col in zip(MESHES, style.UNIFORM)]
    runs.append(("amr-L3", "AMR, 16 + 3 levels", style.SERIES[1], 1.2))
    ax.axhline(S["p5"], color=style.TEXT_SECONDARY, lw=1, ls=(0, (4, 3)), label="theory, %.1f" % S["p5"])
    means, top = {}, 0
    for d, lab, col, lw in runs:
        case = os.path.join(study, d)
        p1, a1 = units(case)
        h = history(case)[0]
        t, p = h["time"] * a1, h["p"] / p1
        ax.plot(t, p, color=col, lw=lw, label=lab)
        top = max(top, p.max())
        k = (t >= 4) & (t <= 5)
        means[d] = (p[k].mean(), p[k].std())
    ax.set_xlim(1.5, 5)
    ax.set_ylim(0, 5 * np.ceil(1.02 * top / 5))
    ax.set_xlabel("time, t a₁ / h")
    ax.set_ylabel("end-wall pressure, p / p₁")
    ax.grid(True, color=style.GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="lower right", ncol=2)
    w = style.save(fig, "shock-tunnel-p5", outdir)
    dev = {d: 100 * (m / S["p5"] - 1) for d, (m, _) in means.items()}
    cap = (f"Reflected shock tunnel: pressure at the end wall (y = 0.75 h, above the nozzle entry) against the one-dimensional theory's "
           f"reservoir p5/p1 = {S['p5']:.2f} with the nozzle flowing. Means over t = 4 to 5 from theory: "
           + ", ".join("%s %+.1f%%" % (d, v) for d, v in dev.items())
           + f". The pressure is low while the nozzle starts (t about 2 to 2.7), then settles; refining does not bring it closer to the theory. "
           f"Commit {style.commit()}.")
    w.append(style.write_caption(outdir, "shock-tunnel-p5", cap))
    print("\n".join(w + [cap]))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    st, out = sys.argv[1].rstrip("/"), sys.argv[2] if len(sys.argv) > 2 else os.path.join(style.REPO, "docs", "img")
    if "--p5" not in sys.argv:
        figure_xt(os.path.join(st, "amr-L3"), out)
    if "--xt" not in sys.argv:
        figure_p5(st, out)
