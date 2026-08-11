"""Figure 2. Pipeline architecture.

Stages left to right, with the inputs that come from the upstream single-source tool separated from
the ones that are assets of this project. Calibration sits off the main path because it is run
offline and its output is an input to every later run.
"""

import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from common import parser, save
from palette import CATEGORICAL, INK, INK_MUTED, SURFACE

BLUE, ORANGE, AQUA = CATEGORICAL["blue"], CATEGORICAL["orange"], CATEGORICAL["aqua"]

STAGES = [
    ("classify", "reads to a\nper-CE reference"),
    ("flank SNPs", "pileup outside\nthe repeat"),
    ("join", "one molecule\nper read"),
    ("peel", "fold stutter\nin branch"),
    ("QC", "count, sex,\nratio phi"),
    ("deconvolve", "least-squares\ndosage fit"),
]

# (label, colour, index of the stage it feeds)
INPUTS = [
    ("per-locus BAMs", ORANGE, 0),
    ("genome BAM", ORANGE, 1),
    ("locus catalogue", AQUA, 0),
    ("SNP panel", AQUA, 1),
]

OUTPUTS = ["major_profile.tsv", "minor_profile.tsv", "possibilities.tsv", "run_manifest.json"]


def box(ax, x, y, w, h, text, sub=None, face=SURFACE, edge=INK, lw=1.1, fs=9):
    ax.add_patch(mpatches.FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.03",
        facecolor=face, edgecolor=edge, linewidth=lw, zorder=3))
    ax.text(x + w / 2, y + h * (0.62 if sub else 0.5), text, ha="center", va="center",
            fontsize=fs, color=INK, zorder=4)
    if sub:
        ax.text(x + w / 2, y + h * 0.26, sub, ha="center", va="center",
                fontsize=7, color=INK_MUTED, zorder=4)


def arrow(ax, x0, y0, x1, y1, colour=INK, lw=1.1, style="-|>"):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0),
                arrowprops=dict(arrowstyle=style, color=colour, lw=lw,
                                shrinkA=0, shrinkB=0), zorder=2)


def draw(out_dir):
    fig, ax = plt.subplots(figsize=(10.0, 3.5))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 3.5)
    ax.axis("off")

    w, h, y = 1.42, 0.78, 1.35
    xs = [0.35 + i * 1.60 for i in range(len(STAGES))]
    for (name, sub), x in zip(STAGES, xs, strict=True):
        box(ax, x, y, w, h, name, sub)
    for i in range(len(xs) - 1):
        arrow(ax, xs[i] + w, y + h / 2, xs[i + 1], y + h / 2)

    # inputs feeding the first three stages
    for k, (label, colour, stage) in enumerate(INPUTS):
        bx = 0.35 + k * 2.42
        box(ax, bx, 2.65, 2.0, 0.46, label, face=SURFACE, edge=colour, lw=1.1, fs=8)
        # each asset points at the stage that actually consumes it, not at the nearest box
        arrow(ax, bx + 1.0, 2.65, xs[stage] + w / 2, y + h, colour=colour, lw=0.9)

    # calibration, offline, feeding the peel
    box(ax, xs[3] - 0.55, 0.28, 2.5, 0.5, "calibrate  (offline)", face=SURFACE, edge=BLUE, fs=8)
    arrow(ax, xs[3] + 0.7, 0.78, xs[3] + w / 2, y, colour=BLUE, lw=0.9)

    # outputs
    arrow(ax, xs[-1] + w, y + h / 2, 9.85, y + h / 2)
    ax.text(9.9, y + h / 2, "\n".join(OUTPUTS), fontsize=7.5, va="center", ha="left",
            color=INK_MUTED)

    ax.text(0.35, 3.30, "from the single-source tool", fontsize=7.5, color=ORANGE)
    ax.text(5.19, 3.30, "project assets", fontsize=7.5, color=AQUA)
    save(fig, out_dir, "fig2_pipeline")


if __name__ == "__main__":
    draw(parser(__doc__).parse_args().out)
