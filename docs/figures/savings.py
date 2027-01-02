"""savings.py: figure 3, what AMR saves against the uniform mesh of its finest cells, case by case.

    python3 docs/figures/savings.py WHOLE_CSV [OUTDIR] [TAG]

TAG names the build the runs came from (default v0.1.0).

WHOLE_CSV is the table the timing batch writes (example, case, ranks, steps, cell_steps, cells_at_end,
wall_s, stop, processor), one line per whole run, all on the same number of ranks. Both runs of a pair must
come from the same processor: Azure gives one VM size different ones. Each pair below is an
AMR run and the uniform mesh of its finest cells; every pair was validated (the examples' validate.py)
from the same runs. Writes savings.csv first, then savings.png (README width) and savings.pdf.
"""
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE]
import style  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

# (label, example, uniform run or runs, AMR run). Order: largest saving at the top.
PAIRS = [
    ("Sedov blast (3D), 32 + 2", "sedov", "uniform-128", "amr-L2"),
    ("Sedov blast (3D), 32 + 1", "sedov", "uniform-64", "amr-L1"),
    ("Shock tunnel, 16 + 3", "shock-tunnel", "uniform-128", "amr-L3"),
    ("Double Mach, 48 + 3", "double-mach", "uniform-384", "amr-L3"),
    ("Double Mach, 48 + 2", "double-mach", "uniform-192", "amr-L2"),
    ("Detonation, 64 + 2", "detonation-wave", "uniform-256", "amr-L2"),
    ("EAST nozzle (2T), base + 2", "east-nozzle", "uniform-4", "amr-L2"),
    ("Scramjet inlet, 16 + 3", "scramjet-inlet", "uniform-128-tr", "amr-L3-tr"),
    ("Lehr's sphere (H2–O2), 32 + 2", "lehr-sphere", "uniform-128", "amr-L2"),
    ("Forward step, 40 + 2", "forward-step", "uniform-160", "amr-40-L2"),
    ("Flat plate (viscous), 24 + 2", "flat-plate", "uniform-96", "amr-L2"),
    ("Flat plate (viscous), 24 + 1", "flat-plate", ("uniform-48", "uniform-48-s16"), "amr-L1"),
    ("Hakkinen SWBLI (viscous), 32 + 1", "hakkinen-swbli", ("uniform-64", "uniform-64-s16"), "amr-L1"),
    ("Hakkinen SWBLI (viscous), 32 + 2", "hakkinen-swbli", "uniform-128", "amr-L2"),
]


def table(whole):
    runs = {(r["example"], r["case"]): r for r in csv.DictReader(open(whole))}
    rows = []
    for label, ex, us, a in PAIRS:
        # Where the uniform mesh was run with two block splits, the faster one is the reference.
        done = [u for u in ((us,) if isinstance(us, str) else us)
                if (ex, u) in runs and runs[(ex, u)]["stop"] == "maximum-time"]
        if not done or (ex, a) not in runs:
            continue
        u = min(done, key=lambda n: float(runs[(ex, n)]["wall_s"]))
        U, A = runs[(ex, u)], runs[(ex, a)]
        if U["stop"] != "maximum-time" or A["stop"] != "maximum-time":
            continue
        cpus = {R.get("processor") or "not recorded" for R in (U, A)}
        if len(cpus) > 1:
            sys.exit("%s: the two runs are from different processors (%s)" % (label, ", ".join(sorted(cpus))))
        cu, ca, wu, wa = (float(U["cell_steps"]), float(A["cell_steps"]), float(U["wall_s"]), float(A["wall_s"]))
        rows.append(dict(case=label, example=ex, uniform=u, amr=a, ranks=A["ranks"],
                         cellsteps_uniform=cu, cellsteps_amr=ca, wall_uniform=wu, wall_amr=wa,
                         fewer_cellsteps=cu / ca, less_wall=wu / wa, cost_per_cellstep=(wa / ca) / (wu / cu),
                         processor=cpus.pop()))
    return rows


def main(whole, outdir, tag):
    rows = table(whole)
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "savings.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: ("%.4g" % v if isinstance(v, float) else v) for k, v in r.items()})

    n = len(rows)
    fig, ax = plt.subplots(figsize=(style.FULL_WIDTH_IN, 0.36 * n + 1.3))
    y = np.arange(n)[::-1]
    h = 0.36
    cs = [r["fewer_cellsteps"] for r in rows]
    wt = [r["less_wall"] for r in rows]
    # Bars start at 1x (no saving) and run right for a saving, left for a loss.
    ax.barh(y + h / 2, np.array(cs) - 1, left=1, height=h * 0.92, color=style.SERIES[0], label="fewer cell-steps")
    ax.barh(y - h / 2, np.array(wt) - 1, left=1, height=h * 0.92, color=style.SERIES[1], label="less wall time")
    for yi, v in zip(y, wt):
        # A loss is labelled to the right of the 1x line, clear of the case names.
        ax.text(v * 1.04 if v >= 1 else 1.04, yi - h / 2, "%.1f×" % v if v >= 1 else "%.2f× (slower)" % v,
                va="center", ha="left", fontsize=7.5, color=style.TEXT)
    ax.axvline(1.0, color=style.TEXT_SECONDARY, lw=0.8)
    ax.set_xscale("log")
    ticks = [t for t in (0.5, 1, 2, 5, 10, 20) if t <= max(cs + wt) * 1.6]
    ax.set_xticks(ticks)
    ax.set_xticklabels(["%g×" % t for t in ticks])
    ax.minorticks_off()
    ax.set_xlim(min(0.8, min(wt + cs) / 1.2), max(cs + wt) * 1.5)
    ax.set_yticks(y)
    ax.set_yticklabels([r["case"] for r in rows])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.grid(axis="x", color=style.GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.set_xlabel("Saving against the uniform mesh of the finest cells (log scale; 1× = no saving)")
    ranks = sorted({r["ranks"] for r in rows})
    ax.set_title("AMR against the uniform mesh of its finest cells", loc="left")
    ax.legend(loc="lower right", ncol=2)
    fig.tight_layout()
    written = style.save(fig, "savings", outdir)
    med = float(np.median([r["cost_per_cellstep"] for r in rows]))
    cap = (f"For each case, the AMR run (base + levels) against a uniform mesh of its finest cells; both validated "
           f"against the same references (each example's validate.py). Whole runs on {', '.join(ranks)} MPI ranks, "
           f"Azure D8as_v4, tag {tag}. The gap between the bars is the extra cost of an AMR cell-step: "
           f"median {med:.2f}× a uniform one on these ranks."
           + (" Lehr's sphere saves more wall time than cell-steps: its uniform run is slower per cell-step than"
              " its AMR run here (probably the burning region's work spread unevenly over the ranks; not investigated)."
              if any(r["example"] == "lehr-sphere" and r["cost_per_cellstep"] < 1 for r in rows) else ""))
    written.append(style.write_caption(outdir, "savings", cap))
    print("\n".join([os.path.join(outdir, "savings.csv")] + written))
    print(cap)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else os.path.join(style.REPO, "docs", "img"),
         sys.argv[3] if len(sys.argv) > 3 else "v0.1.0")
