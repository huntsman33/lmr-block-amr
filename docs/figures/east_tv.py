"""east_tv.py: figure 8, the vibrational temperature along the EAST nozzle against measurements.

    python3 docs/figures/east_tv.py STUDY [OUTDIR]

STUDY holds finished runs of examples/east-nozzle: uniform-1, -2, -4 and amr-L2. Profiles on the axis, means over
160 to 200 us (validate.py), over the theory's reservoir temperature, with the points of Sharma et al. (1993).
"""
import os
import sys

import numpy as np

sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import style  # noqa: E402

validate = style.load_validate("east-nozzle")

import matplotlib.pyplot as plt  # noqa: E402


def main(study, outdir):
    T0 = validate.S["T5"]
    x = np.linspace(-0.02, 0.08, 400)  # as validate.measure samples the axis
    fig, ax = plt.subplots(figsize=(style.FULL_WIDTH_IN, 3.4))
    fig.subplots_adjust(left=0.08, right=0.985, top=0.97, bottom=0.135)
    runs = [("uniform-1", "base mesh", style.UNIFORM[0], 1.3), ("uniform-2", "uniform, 2× finer", style.UNIFORM[1], 1.3),
            ("uniform-4", "uniform, 4× finer", style.UNIFORM[3], 1.3), ("amr-L2", "AMR, base + 2 levels", style.SERIES[1], 1.6)]
    res = {}
    for d, lab, col, lw in runs:
        r = res[d] = validate.measure(os.path.join(study, d), 160.0)
        # The axis samples take the nearest cell: draw each cell's value once, at the middle of its samples.
        v = r["tv_axis"] / T0
        g = np.split(np.arange(len(v)), np.where(np.abs(np.diff(v)) > 1e-12)[0] + 1)
        ax.plot([100 * x[k].mean() for k in g], [v[k[0]] for k in g], color=col, lw=lw, label=lab)
    r = res["amr-L2"]
    ax.errorbar(100 * r["xe"], r["exp"], yerr=r["err"], fmt="o", ms=4, color=style.TEXT, mfc=style.SURFACE, mew=1, elinewidth=0.9,
                capsize=2, label="measured, Sharma et al. (1993)", zorder=5)
    ax.axvline(0, color=style.TEXT_SECONDARY, lw=0.7, ls=(0, (2, 2)))
    ax.text(0.08, 0.985, "throat", color=style.TEXT_SECONDARY, fontsize=8, va="top")
    ax.set_xlim(-2, 8)
    ax.set_ylim(0.5, 1.0)
    ax.set_xlabel("distance from the throat (cm)")
    ax.set_ylabel("$T_v$ / $T_0$ on the axis")
    ax.grid(True, color=style.GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right")
    w = style.save(fig, "east-tv", outdir)
    f = lambda q: (np.mean(q["tv_exp"] / T0 - q["exp"]), np.sqrt(np.mean((q["tv_exp"] / T0 - q["exp"]) ** 2)),
                   int(np.sum(np.abs(q["tv_exp"] / T0 - q["exp"]) <= q["err"])))
    u, a = f(res["uniform-4"]), f(r)
    ref = res["uniform-4"]["tv_axis"]
    dv = 100 * np.mean(np.abs(r["tv_axis"] - ref)) / np.mean(ref)
    cap = (f"EAST shock-tunnel nozzle, two-temperature nitrogen: vibrational temperature on the axis over T0 = {T0:.0f} K, the equilibrium "
           "normal-shock theory's reservoir temperature, means over 160 to 200 µs. Points and error bars: Sharma et al. (1993), digitised by P. Jacobs. "
           f"From the measurements, mean {u[0]:+.3f} and rms {u[1]:.3f} for the finest uniform mesh ({u[2]} of {len(r['exp'])} points inside the error bars), "
           f"{a[0]:+.3f} and {a[1]:.3f} for AMR ({a[2]}). Each run's own reservoir is cooler than the theory's (uniform 4: {res['uniform-4']['T5']:.0f} K, "
           f"AMR: {r['T5']:.0f} K). AMR is {dv:.2f}% from the finest uniform mesh with {res['uniform-4']['cellsteps'] / r['cellsteps']:.1f}× fewer cell-steps. "
           f"gdtk 65ea885b (with its two-temperature reactor fix, f2d979c); time step capped at 4e-8 s. Commit {style.commit()}.")
    w.append(style.write_caption(outdir, "east-tv", cap))
    print("\n".join(w + [cap]))


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1].rstrip("/"), sys.argv[2] if len(sys.argv) > 2 else os.path.join(style.REPO, "docs", "img"))
