"""Figure 3. One locus, before and after the peel.

The showcase locus is selected from the truth columns of the scored table, never from anything the
tool wrote about its own calls, so the example cannot be a case picked for flattering the method.
The default selection rule is: a 3:1 mixture, autosomal, where the minor contributor was recovered
by the molecule method and missed on length alone, and where a true minor allele sits exactly one
repeat below a true major allele so the two collide under stutter.

That rule returns C3_T1 / D2S1338: the minor is homozygous 19/19 and the major is 20/23, so every
minor read lands on the major's n-1 stutter position.

Left, what a length-only method sees: reads pooled by repeat number, unpeeled. Right, the same
reads split by repeat block structure and peeled within each branch.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from common import bare, parser, save
from palette import CATEGORICAL, INK, INK_MUTED

DEFAULT_MIX = "C3_T1"
DEFAULT_LOCUS = "D2S1338"


def load(run_dir, locus, name):
    df = pd.read_csv(Path(run_dir) / name, sep="\t")
    return df[df["locus"] == locus].copy()


def draw(mol, peel, truth_major, truth_minor, mix, locus, out_dir):
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.4), sharey=True)

    # left: pooled by CE, unpeeled
    pooled = mol.groupby("CE")["n_reads"].sum().sort_index()
    axes[0].bar(pooled.index, pooled.values, width=0.72, color=INK_MUTED, zorder=3)

    # right: peeled, split by structure class, stacked per CE
    classes = list(peel.groupby("structure_class")["n_reads"].sum().sort_values(ascending=False).index)
    colours = [CATEGORICAL["blue"], CATEGORICAL["orange"], CATEGORICAL["aqua"]]
    bottom = {}
    for k, klass in enumerate(classes):
        g = peel[peel["structure_class"] == klass].groupby("CE")["n_reads"].sum()
        b = [bottom.get(ce, 0.0) for ce in g.index]
        axes[1].bar(g.index, g.values, bottom=b, width=0.72,
                    color=colours[k % len(colours)], zorder=3,
                    label=klass if k < len(colours) else None)
        for ce, v in g.items():
            bottom[ce] = bottom.get(ce, 0.0) + v

    # truth markers ride above the bars as glyphs, not full-height rules: a rule would cross the
    # legend and its colour would compete with the structure classes it sits among
    top = max(pooled.max(), max(bottom.values()) if bottom else 0)
    for ax in axes:
        for a in truth_major:
            ax.plot(a, top * 1.10, marker="v", markersize=6, color="white",
                    markeredgecolor=INK, markeredgewidth=1.2, clip_on=False, zorder=6)
        for a in set(truth_minor):
            ax.plot(a, top * 1.10, marker="v", markersize=6, color=INK,
                    markeredgecolor=INK, clip_on=False, zorder=6)
        ax.set_ylim(0, top * 1.18)
        ax.grid(True, axis="y", lw=0.8, zorder=0)
        ax.set_axisbelow(True)
        bare(ax, keep=("bottom",))
        ax.set_xlabel("repeat number", fontsize=9)
    axes[0].set_ylabel("reads", fontsize=9)

    handles, labels = axes[1].get_legend_handles_labels()
    handles += [
        plt.Line2D([], [], marker="v", ls="", markersize=6, color="white",
                   markeredgecolor=INK, markeredgewidth=1.2),
        plt.Line2D([], [], marker="v", ls="", markersize=6, color=INK),
    ]
    labels += ["true major allele", "true minor allele"]
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.005, 0.02),
               ncol=5, fontsize=7.5, handlelength=1.0, columnspacing=1.2)
    save(fig, out_dir, "fig3_peel")


if __name__ == "__main__":
    p = parser(__doc__)
    p.add_argument("--mixture", default=DEFAULT_MIX)
    p.add_argument("--locus", default=DEFAULT_LOCUS)
    args = p.parse_args()

    calls = pd.read_csv(args.calls, sep="\t", dtype=str)
    sel = calls[(calls["mixture"] == args.mixture) & (calls["locus"] == args.locus)]
    tm = [float(x) for x in sel[sel["contributor"] == "major"]["truth"].iloc[0].split("/")]
    tn = [float(x) for x in sel[sel["contributor"] == "minor"]["truth"].iloc[0].split("/")]
    print(f"{args.mixture} {args.locus}: major truth {tm}, minor truth {tn}")
    for _, r in sel.iterrows():
        print(f"  {r['contributor']:6} called={r['called']:8} {r['status']:10} "
              f"length_only={r['length_only_status']}")

    run = Path(args.runs) / args.mixture
    mol = load(run, args.locus, "molecules.tsv")
    peel = load(run, args.locus, "peeled.tsv")
    print(f"  molecules {len(mol)} rows, peeled {len(peel)} rows, "
          f"{peel['structure_class'].nunique()} structure classes")
    draw(mol, peel, tm, tn, args.mixture, args.locus, args.out)
