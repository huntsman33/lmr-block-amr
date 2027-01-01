"""double_mach_anim.py: figure 2, the double Mach reflection in motion with its refinement.

    python3 docs/figures/double_mach_anim.py CASE [OUTDIR]

CASE is a finished run of examples/double-mach with many snapshots, e.g.
`DMR_DTPLOT=0.0025 ./run-study.sh amr 3` (base 48 + 3 levels, 80 frames).

Writes double-mach-amr.gif (800 px wide, for the README: schlieren above the refinement levels),
double-mach-amr.mp4 (1080 x 1080: the same, with the number of cells against time below) and a caption.
The schlieren is that of double_mach.py, on one scale for every frame. Every number comes from the
snapshots. Needs ffmpeg with libx264 (on PATH, or its path in FFMPEG).
"""
import multiprocessing
import os
import shutil
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE]
import style  # noqa: E402  (sets the matplotlib style)
from blocks import block_arrays, draw_levels, forest  # noqa: E402
from double_mach import K, schlieren_blocks  # noqa: E402

sys.path[:0] = [style.EXAMPLES]
from lmrsnap import Snapshot, indices  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

FPS = 12.5          # a whole number of the GIF's 1/100 s ticks
HOLD = 2.0          # seconds on the last frame
GIF, MP4 = (800, 614), (1080, 1080)  # pixels
SS = 2              # each GIF frame is drawn at twice its size and scaled down


def read(job):
    """One snapshot: time in L/a0, cells, and what sets the scales."""
    case, k = job
    s = Snapshot(case, k)
    lev, a = block_arrays(s, [])[0]
    h0 = float(a["pos.x"][0, 1] - a["pos.x"][0, 0]) * 2 ** lev
    return dict(k=k, t=s.time, cells=len(s), lmax=int(s.level.max()), h0=h0,
                xmax=float(s["pos.x"].max()), ymax=float(s["pos.y"].max()),
                gmax=max(float(g.max()) for *_, g in schlieren_blocks(s)))


def raster(blocks, h, nx, ny):
    """The schlieren on the finest mesh: each coarser cell fills the finest cells it covers."""
    img = np.zeros((ny, nx))
    for xe, ye, g in blocks:
        i0, i1, j0, j1 = (int(round(v / h)) for v in (xe[0], xe[-1], ye[0], ye[-1]))
        ri, rj = (i1 - i0) // g.shape[1], (j1 - j0) // g.shape[0]
        img[j0:j1, i0:i1] = np.repeat(np.repeat(g, rj, axis=0), ri, axis=1)
    return img


def frame(job):
    """Draw one frame for one output; returns its file."""
    case, d, G, kind, out = job
    w, h = GIF if kind == "gif" else MP4
    s = Snapshot(case, d["k"])
    fig = plt.figure(figsize=(w / 125, h / 125))
    # Axes placed in pixels from the top left, so that both panels keep the domain's shape.
    x0, x1 = (0.085 if kind == "gif" else 0.075) * w, 0.965 * w
    ph = (x1 - x0) * G["ny"] / G["nx"]
    top1, gap = (34, 50) if kind == "gif" else (114, 44)
    axes = lambda top, height: fig.add_axes([x0 / w, 1 - (top + height) / h, (x1 - x0) / w, height / h])
    a1, a2 = axes(top1, ph), axes(top1 + ph + gap, ph)
    img = raster(schlieren_blocks(s), G["h"], G["nx"], G["ny"])
    a1.imshow(np.exp(-K * img / G["gmax"]), cmap="gray", vmin=0, vmax=1, origin="lower",
              extent=(0, G["nx"] * G["h"], 0, G["ny"] * G["h"]), interpolation="antialiased")
    draw_levels(a2, s, style.LEVEL_COLOURS, lw=0.25)
    for a in (a1, a2):
        a.set_xlim(0, G["nx"] * G["h"])
        a.set_ylim(0, G["ny"] * G["h"])
        a.set_aspect("equal")
        a.set_yticks([0, 0.5, 1])
        a.set_ylabel("y / L")
    plt.setp(a1.get_xticklabels(), visible=False)
    a2.set_xlabel("x / L")
    a1.set_title("Numerical schlieren", loc="left")
    a1.set_title("t = %.3f" % d["t"], loc="right")
    bs = forest(s)["block_size"]
    a2.set_title("Refinement: blocks of %d × %d cells" % tuple(bs[:2]), loc="left")
    a2.set_title("{:,} cells, {:.0%} of the uniform fine mesh".format(d["cells"], d["cells"] / G["uniform"]), loc="right")
    names = ["base, %d cells per L" % G["base"]] + ["level %d, %d" % (k, G["base"] * 2 ** k) for k in range(1, G["lmax"] + 1)]
    leg = dict(handles=[Patch(fc=style.LEVEL_COLOURS[k], ec="none", label=n) for k, n in enumerate(names)],
               ncol=len(names), handlelength=1.2, columnspacing=1.6)
    if kind == "gif":
        fig.legend(loc="lower center", bbox_to_anchor=(0.52, 0.0), **leg)
    else:
        fig.text(0.075, 0.972, "Double Mach reflection: the mesh follows the shocks", fontsize=13, va="center")
        fig.text(0.075, 0.944, "Mach 10 shock on a 30° wedge, Eilmer 5 with block AMR", fontsize=9,
                 color=style.TEXT_SECONDARY, va="center")
        fig.legend(loc="center", bbox_to_anchor=(0.52, 1 - (top1 + 2 * ph + gap + 66) / h), **leg)
        a3 = axes(top1 + 2 * ph + gap + 114, 130)
        n = [i for i, t in enumerate(G["t"]) if t <= d["t"] + 1e-12]
        a3.axhline(G["uniform"] / 1e3, color=style.TEXT_SECONDARY, lw=1.2)
        a3.text(0.0015, G["uniform"] / 1e3 * 0.97, "uniform mesh of the finest cells: {:,}".format(G["uniform"]), va="top",
                color=style.TEXT, fontsize=8)
        a3.plot([G["t"][i] for i in n], [G["cells"][i] / 1e3 for i in n], color=style.SERIES[0], lw=2)
        a3.plot([d["t"]], [d["cells"] / 1e3], "o", ms=6, color=style.SERIES[0], clip_on=False)
        a3.set_xlim(0, G["t"][-1])
        a3.set_ylim(0, G["uniform"] / 1e3 * 1.08)
        a3.set_xlabel("t, in L / a₀")
        a3.set_title("Cells in the mesh (thousands)", loc="left")
        a3.grid(axis="y", color=style.GRID, lw=0.6)
        a3.set_axisbelow(True)
    p = os.path.join(out, "%s-%04d.png" % (kind, d["n"]))
    fig.savefig(p, dpi=125 * (SS if kind == "gif" else 1))
    plt.close(fig)
    return p


def encode(ffmpeg, tmp, outdir):
    """The PNG frames to a GIF (one palette for all frames) and an H.264 MP4."""
    run = lambda *a: subprocess.run([ffmpeg, "-y", "-loglevel", "error", *a], check=True)
    hold = "tpad=stop_mode=clone:stop_duration=%g" % HOLD
    gif, mp4 = (os.path.join(outdir, "double-mach-amr." + e) for e in ("gif", "mp4"))
    run("-framerate", str(FPS), "-i", os.path.join(tmp, "gif-%04d.png"), "-filter_complex",
        f"scale={GIF[0]}:{GIF[1]}:flags=area,{hold},split[a][b];[a]palettegen=max_colors=64:stats_mode=full[p];"
        "[b][p]paletteuse=dither=none:diff_mode=rectangle", "-loop", "0", gif)
    run("-framerate", str(FPS), "-i", os.path.join(tmp, "mp4-%04d.png"), "-vf", f"{hold},fps=25,format=yuv420p",
        "-c:v", "libx264", "-crf", "16", "-preset", "slow", "-movflags", "+faststart", mp4)
    return [gif, mp4]


def main(case, outdir):
    ffmpeg = os.environ.get("FFMPEG") or shutil.which("ffmpeg")
    if not ffmpeg:
        sys.exit("ffmpeg not found: put it on PATH or set FFMPEG")
    os.makedirs(outdir, exist_ok=True)
    with multiprocessing.Pool(min(10, os.cpu_count())) as pool, tempfile.TemporaryDirectory() as tmp:
        # Snapshot 0 is the start on the unadapted base mesh, without a list of leaves: begin with the next one.
        data = pool.map(read, [(case, k) for k in indices(case)[1:]])
        a0 = float(Snapshot(case, 0)["a"].min())  # sound speed ahead of the shock
        for n, d in enumerate(data):
            d["n"], d["t"] = n, d["t"] * a0
        lmax = max(d["lmax"] for d in data)
        h = data[0]["h0"] / 2 ** lmax
        last = data[-1]
        # The domain from the last snapshot's outermost cell centres, in finest cells.
        nx, ny = (int(round(v / data[0]["h0"] + 0.49)) * 2 ** lmax for v in (last["xmax"], last["ymax"]))
        G = dict(h=h, nx=nx, ny=ny, uniform=nx * ny, lmax=lmax, base=int(round(1 / data[0]["h0"])), gmax=last["gmax"],
                 t=[d["t"] for d in data], cells=[d["cells"] for d in data])
        pool.map(frame, [(case, d, G, kind, tmp) for kind in ("gif", "mp4") for d in data], chunksize=2)
        written = encode(ffmpeg, tmp, outdir)
        if os.environ.get("KEEP_FRAMES"):
            shutil.copytree(tmp, os.environ["KEEP_FRAMES"], dirs_exist_ok=True)
    cap = (f"Double Mach reflection (Mach 10 shock on a 30° wedge), to t = {last['t']:.2f} in {len(data)} frames: base "
           f"{G['base']} cells per L + {lmax} levels. {last['cells']:,} cells at the end against {G['uniform']:,} on the uniform "
           f"mesh of the finest cells ({last['cells'] / G['uniform']:.0%}). Commit {style.commit()}.")
    written.append(style.write_caption(outdir, "double-mach-anim", cap))
    for p in written:
        print("%s  %.2f MB" % (p, os.path.getsize(p) / 1e6))
    print(cap)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    main(sys.argv[1].rstrip("/"), sys.argv[2] if len(sys.argv) > 2 else os.path.join(style.REPO, "docs", "img"))
