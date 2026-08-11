"""Figure 1. Why a whole-locus read separates a minor allele from a major's stutter.

A schematic, drawn to illustrative counts rather than to data. The real instance of the same
mechanism, measured, is Figure 3.

(a) Fragment length alone. The major's n-1 stutter product and the minor's true allele occupy one
    repeat number and arrive as a single observation.
(b) The same reads carry two things stutter cannot change: the flanking SNP haplotype and the
    internal repeat block pattern. A slip alters one block's count, so the products of the major
    stay in the major's branch.
(c) Folding stutter within a branch leaves the minor's allele standing.
"""

import matplotlib.pyplot as plt
from common import bare, parser, save
from palette import CATEGORICAL, INK, INK_MUTED

MAJOR = CATEGORICAL["blue"]
MINOR = CATEGORICAL["orange"]

# illustrative depths, chosen so the collision at 19 is genuinely ambiguous on length alone
CE = [17, 18, 19, 20, 21]
MAJOR_TRUE = {20: 1000}
MAJOR_STUTTER = {19: 120, 18: 14, 21: 40}
MINOR_TRUE = {19: 150}
MINOR_STUTTER = {18: 18, 20: 6}


def stack(ax, layers, width=0.66):
    bottom = {ce: 0.0 for ce in CE}
    for values, colour, alpha, label in layers:
        xs = [ce for ce in CE if values.get(ce)]
        ax.bar([x for x in xs], [values[x] for x in xs],
               bottom=[bottom[x] for x in xs], width=width, color=colour, alpha=alpha,
               edgecolor="white", linewidth=0.8, zorder=3, label=label)
        for x in xs:
            bottom[x] += values[x]
    return bottom


def frame(ax, tag):
    ax.set_xticks(CE)
    ax.set_xticklabels(CE, fontsize=8)
    ax.set_yticks([])
    ax.set_ylim(0, 1250)
    ax.set_xlim(16.4, 21.6)
    bare(ax, keep=("bottom",))
    ax.text(-0.02, 1.04, tag, transform=ax.transAxes, fontsize=10, fontweight="bold",
            color=INK, ha="left", va="bottom")


def draw(out_dir):
    fig, axes = plt.subplots(1, 3, figsize=(9.6, 2.9))

    # (a) length only: everything pooled into one grey histogram
    pooled = {}
    for d in (MAJOR_TRUE, MAJOR_STUTTER, MINOR_TRUE, MINOR_STUTTER):
        for ce, v in d.items():
            pooled[ce] = pooled.get(ce, 0) + v
    axes[0].bar(list(pooled), list(pooled.values()), width=0.66, color=INK_MUTED, zorder=3)
    axes[0].annotate("one peak,\ntwo explanations", (19, pooled[19]), xytext=(17.1, 620),
                     fontsize=8, color=INK,
                     arrowprops=dict(arrowstyle="->", color=INK, lw=0.9))
    frame(axes[0], "a")

    # (b) split by branch: the two invariant axes separate the contributors
    stack(axes[1], [
        (MAJOR_TRUE, MAJOR, 1.0, "major, true allele"),
        (MAJOR_STUTTER, MAJOR, 0.42, "major, stutter"),
        (MINOR_TRUE, MINOR, 1.0, "minor, true allele"),
        (MINOR_STUTTER, MINOR, 0.42, "minor, stutter"),
    ])
    frame(axes[1], "b")

    # (c) after folding within each branch
    stack(axes[2], [
        ({20: sum(MAJOR_TRUE.values()) + sum(MAJOR_STUTTER.values())}, MAJOR, 1.0, None),
        ({19: sum(MINOR_TRUE.values()) + sum(MINOR_STUTTER.values())}, MINOR, 1.0, None),
    ])
    frame(axes[2], "c")

    axes[0].set_ylabel("reads", fontsize=9)
    for ax in axes:
        ax.set_xlabel("repeat number", fontsize=9)
    handles, labels = axes[1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.005, -0.03),
               ncol=4, fontsize=8, handlelength=1.0, columnspacing=1.4)
    save(fig, out_dir, "fig1_mechanism")


if __name__ == "__main__":
    draw(parser(__doc__).parse_args().out)
