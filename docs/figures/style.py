"""style.py: the house style shared by every figure script in docs/figures.

Level colours are fixed: level 0 light grey, then three categorical slots that stay distinct
for every pair under colour-vision deficiency (checked with a palette validator, all pairs).
Flow fields use greyscale (numerical schlieren) or a perceptual map; never a rainbow.
"""
import os
import subprocess

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
EXAMPLES = os.path.join(REPO, "examples")

# Level 0 is the base mesh; levels 1-3 are the first three categorical slots.
LEVEL_COLOURS = ["#d4d4d4", "#257de0", "#f47230", "#00b894"]
# Two series that must read apart (e.g. cell-steps and wall time): the first two slots.
SERIES = ["#257de0", "#f47230"]
# Uniform meshes from coarse to fine: one hue, light to dark (an ordered set).
UNIFORM = ["#a9cdf5", "#6aa7ea", "#257de0", "#0f4c94"]
TEXT = "#191919"
TEXT_SECONDARY = "#666666"
GRID = "#e6e6e6"
SURFACE = "#ffffff"

# Output sizes: README images are 1200 px wide; paper figures are vector PDF, or PNG at 300 dpi.
README_WIDTH_PX = 1200
FULL_WIDTH_IN = 7.0  # full page width in a two-column paper template

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9,
    "axes.titlesize": 9,
    "axes.labelsize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "axes.edgecolor": TEXT_SECONDARY,
    "axes.labelcolor": TEXT,
    "xtick.color": TEXT_SECONDARY,
    "ytick.color": TEXT_SECONDARY,
    "text.color": TEXT,
    "axes.linewidth": 0.6,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "savefig.facecolor": SURFACE,
    "legend.frameon": False,
    "pdf.fonttype": 42,
})


def commit():
    """The repository's commit (tag if there is one), with '+dirty' when tracked files have changed."""
    def git(*a):
        return subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True).stdout.strip()
    name = git("describe", "--tags", "--always")
    dirty = git("status", "--porcelain", "--untracked-files=no")
    return name + ("+dirty" if dirty else "")


def save(fig, name, outdir, png_readme=True, pdf=True, png_300=False):
    """Write <name>.png at the README width, and <name>.pdf (vector) or a 300 dpi PNG for papers."""
    os.makedirs(outdir, exist_ok=True)
    written = []
    if png_readme:
        p = os.path.join(outdir, name + ".png")
        fig.savefig(p, dpi=README_WIDTH_PX / fig.get_figwidth())
        written.append(p)
    if pdf:
        p = os.path.join(outdir, name + ".pdf")
        fig.savefig(p)
        written.append(p)
    if png_300:
        p = os.path.join(outdir, name + "-300dpi.png")
        fig.savefig(p, dpi=300)
        written.append(p)
    return written


def write_caption(outdir, name, text):
    p = os.path.join(outdir, name + ".caption.txt")
    with open(p, "w") as f:
        f.write(text.strip() + "\n")
    return p


def level_legend(fig, base, lmax, unit, **kw):
    """The legend of the refinement levels: 'base, 48 cells per L', 'level 1, 96', ..."""
    from matplotlib.patches import Patch
    names = ["base, %g cells %s" % (base, unit)] + ["level %d, %g" % (k, base * 2 ** k) for k in range(1, lmax + 1)]
    kw = dict(dict(loc="lower center", bbox_to_anchor=(0.5, 0.0), ncol=lmax + 1, handlelength=1.2, columnspacing=1.6), **kw)
    return fig.legend(handles=[Patch(fc=LEVEL_COLOURS[k], ec="none", label=names[k]) for k in range(lmax + 1)], **kw)


def load_validate(example):
    """The example's validate.py as a module, whatever else of that name is loaded."""
    import importlib.util
    import sys
    d = os.path.join(EXAMPLES, example)
    sys.path[:0] = [d, EXAMPLES]
    spec = importlib.util.spec_from_file_location("validate_" + example.replace("-", "_"), os.path.join(d, "validate.py"))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m
