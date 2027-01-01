"""double_mach_pareto.py: figure 4, the density error of the double Mach reflection against its cost.

    python3 docs/figures/double_mach_pareto.py REFERENCE OUTDIR CASE [CASE ...]

REFERENCE is a uniform run finer than every CASE (`DMR_SPLIT_CELLS=64 ./run-study.sh uniform 768`, 15 GB of
memory); the cases are finished runs named uniform-N or amr-L<levels> (base 48) at the same time.

Error: mean |rho - rho_ref| over mean rho_ref at the end, behind the shocks (x from 1 to 2.9, y to 0.9, as in
validate.py). Both densities are averaged over the cells of a 96-per-unit mesh first (a 48-per-unit cell fills
the four it covers), so that meshes with different cell centres are compared alike. Cost: cell-steps, which do
not depend on the machine. Two panels: the whole region, and the same without the wall jet (x > 2.25, y < 0.2).
Inviscid flow has no smallest scale, so the jet and the slip line rolling up there change with every
refinement and converge slowly. The saving at equal error is the horizontal gap between the curves: the uniform
mesh's cell-steps at the AMR run's error, by interpolation between the uniform runs on log axes. Writes double-mach-pareto.pdf, .png, .csv and a caption.
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE]
import style  # noqa: E402  (sets the matplotlib style)

sys.path[:0] = [style.EXAMPLES]
from lmrsnap import Snapshot, cost  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402

N = 96              # the comparison mesh, cells per unit length
BASE = 48           # the AMR runs' base mesh
NX, NY = N * 19 // 6, N   # the domain is 19/6 by 1
X, Y = (1.0, 2.9), (0.0, 0.9)
JET = (2.25, 0.2)   # the wall jet: x above, y below


def density(case):
    """The final density over that ahead of the shock, averaged onto the comparison mesh; and the time."""
    name = os.path.basename(case)
    s, s0 = Snapshot(case), Snapshot(case, 0)
    i = np.argmin(s0["p"])
    n = np.full(len(s), int(name.split("-")[1])) if name.startswith("uniform-") else BASE * 2 ** s.level.astype(int)
    total, area = np.zeros((NY, NX)), np.zeros((NY, NX))
    for m in np.unique(n):
        c = n == m
        x, y, r, w = s["pos.x"][c], s["pos.y"][c], s["rho"][c], 1.0 / m ** 2
        q = max(1, N // m)  # cells of the comparison mesh across one of these
        if m < N and N % m or m > N and m % N:
            sys.exit(f"{case}: cells of 1/{m} don't fit a mesh of {N} per unit")
        for a in range(q):
            for b in range(q):
                ix = ((x + ((a + 0.5) / q - 0.5) / m) * N).astype(int)
                iy = ((y + ((b + 0.5) / q - 0.5) / m) * N).astype(int)
                np.add.at(total, (iy, ix), r * w / q ** 2)
                np.add.at(area, (iy, ix), w / q ** 2)
    if not np.allclose(area, 1.0 / N ** 2):
        sys.exit(f"{case}: its cells do not cover the domain exactly once")
    return total / area / s0["rho"][i], s.time * s0["a"][i]


def equal_error_saving(rows, a, key):
    """Cell-steps a uniform mesh would need for the error of AMR run a, over those of a (nan outside the uniform runs)."""
    u = sorted((r for r in rows if not r["amr"]), key=lambda r: r[key])
    need = np.interp(np.log(a[key]), np.log([r[key] for r in u]), np.log([r["cellsteps"] for r in u]), left=np.nan, right=np.nan)
    return float(np.exp(need)) / a["cellsteps"]


def main(ref, outdir, cases):
    os.makedirs(outdir, exist_ok=True)
    fine, t = density(ref)
    y, x = (np.mgrid[0:NY, 0:NX] + 0.5) / N
    window = (x > X[0]) & (x < X[1]) & (y > Y[0]) & (y < Y[1])
    smooth = window & ~((x > JET[0]) & (y < JET[1]))
    error = lambda r, m: 100 * np.abs(r - fine)[m].mean() / fine[m].mean()
    rows = []
    for case in cases:
        r, tc = density(case)
        if abs(tc - t) > 1e-3 * t:
            sys.exit(f"{case} ends at t = {tc:.4f}, the reference at {t:.4f}")
        k, name = cost(case), os.path.basename(case)
        amr = name.startswith("amr-L")
        finest = BASE * 2 ** int(name[5]) if amr else int(name.split("-")[1])
        rows.append(dict(run=name, amr=int(amr), finest=finest, cells=k["cells"], steps=k["steps"], cellsteps=k["cellsteps"],
                         l1_percent=error(r, window), l1_no_jet_percent=error(r, smooth)))
    rows.sort(key=lambda r: (r["amr"], r["finest"]))
    for r in rows:
        for key, out in (("l1_percent", "saving_equal_error"), ("l1_no_jet_percent", "saving_equal_error_no_jet")):
            r[out] = "%.2f" % equal_error_saving(rows, r, key) if r["amr"] else ""
    with open(os.path.join(outdir, "double-mach-pareto.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys())
        w.writeheader()
        for r in rows:
            w.writerow({**r, **{k: "%.4g" % r[k] for k in ("cellsteps", "l1_percent", "l1_no_jet_percent")}})
            print("%(run)-12s finest %(finest)4d  %(cells)8d cells  %(cellsteps).3e cell-steps  L1 %(l1_percent).3f%%, without the jet %(l1_no_jet_percent).3f%%  "
                  "saving at equal error %(saving_equal_error)s, %(saving_equal_error_no_jet)s" % r)

    fig, axs = plt.subplots(1, 2, figsize=(style.FULL_WIDTH_IN, 3.2), sharey=True)
    fig.subplots_adjust(left=0.085, right=0.985, top=0.9, bottom=0.15, wspace=0.07)
    nref = os.path.basename(ref).split("-")[1]
    every = [r[k] for r in rows for k in ("l1_percent", "l1_no_jet_percent")]
    lo, hi = min(every), max(every)
    for ax, key, title in ((axs[0], "l1_percent", "All behind the shocks"), (axs[1], "l1_no_jet_percent", "Without the wall jet")):
        for amr, colour, mark, label in ((0, style.TEXT_SECONDARY, "s", "Uniform mesh"), (1, style.SERIES[0], "o", "AMR, base 48 + levels")):
            rs = [r for r in rows if r["amr"] == amr]
            ax.plot([r["cellsteps"] for r in rs], [r[key] for r in rs], marker=mark, ms=5.5, lw=1.6, color=colour, label=label)
            for r in rs:
                text = "%d" % r["finest"] if not amr else "+%d (%d)" % (np.log2(r["finest"] / BASE), r["finest"])
                ax.annotate(text, (r["cellsteps"], r[key]), xytext=(6, 4) if not amr else (-6, -4), textcoords="offset points",
                            ha="right" if amr else "left", va="top" if amr else "bottom", fontsize=8, color=style.TEXT)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_ylim(0.72 * lo, 1.35 * hi)
        ax.set_xlim(0.45 * min(r["cellsteps"] for r in rows), 2.6 * max(r["cellsteps"] for r in rows))
        ticks = [v for v in (0.1, 0.2, 0.5, 1, 2, 5) if 0.72 * lo <= v <= 1.35 * hi]
        ax.set_yticks(ticks, ["%g%%" % v for v in ticks])
        ax.set_yticks([], minor=True)
        ax.grid(color=style.GRID, lw=0.6)
        ax.set_axisbelow(True)
        ax.set_xlabel("Cost: cell-steps")
        ax.set_title(title, loc="left")
    axs[0].set_ylabel("Density difference from uniform %s" % nref)
    axs[1].legend(loc="upper right")
    written = style.save(fig, "double-mach-pareto", outdir)
    pairs = [(u, a) for a in rows if a["amr"] for u in rows if not u["amr"] and u["finest"] == a["finest"]]
    cap = (f"Double Mach reflection at t = {t:.2f}: density difference from a uniform mesh of {nref} cells per L, against cell-steps. "
           "Labels give the finest cells per L. "
           + "; ".join(f"+{int(np.log2(a['finest'] / BASE))} level{'s' if a['finest'] > 2 * BASE else ''}: {a['l1_percent']:.2f}% ({a['l1_no_jet_percent']:.2f}% without "
                       f"the wall jet) against {u['l1_percent']:.2f}% ({u['l1_no_jet_percent']:.2f}%) for uniform {u['finest']}, {u['cellsteps'] / a['cellsteps']:.1f}× fewer cell-steps "
                       f"at the same finest cells and {float(a['saving_equal_error']):.1f}× ({float(a['saving_equal_error_no_jet']):.1f}×) at the same error" for u, a in pairs)
           + f". The reference has an error of its own, so the finest meshes' errors are underestimated, uniform and AMR alike. Commit {style.commit()}.")
    written.append(style.write_caption(outdir, "double-mach-pareto", cap))
    print("\n".join(written))
    print(cap)


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(sys.argv[1].rstrip("/"), sys.argv[2], [c.rstrip("/") for c in sys.argv[3:]])
