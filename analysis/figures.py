"""Figures for the report, built from analysis/results/calls.tsv.

Every locus and contributor a run called falls into exactly one of four outcomes, ordered from
best to worst:

    correct                      called, and it matches truth
    unresolved, truth in poss.   no call, but truth was among the genotypes the fit weighed
    unresolved, truth absent     no call, and truth was not among them
    wrong                        called, and it does not match truth

The middle two are both "not called"; splitting them is the point. An inconclusive that still
holds the truth is a different thing from one that has lost it, and forensic practice cares which.

Autosomal and Y are panelled apart because they are not the same problem. A Y locus is haploid, so
the fit splits the depth two ways rather than four, and every reference sample here is male. Read
the Y panel with one caveat the figure cannot show: at 44 percent of Y loci the two men carry the
same allele, so the call is right whatever the fit does. Restricted to the loci where they differ,
the minor is 70/70 correct at 3:1 and 53/70 at 9:1. The 19:1 numbers - 0/47, a column carried
entirely by the shared-allele loci - come from calls.tsv directly, since 19:1 never reaches a
figure or table here (RATIOS says why). outcomes_<who>.tsv breaks both out.

    python analysis/figures.py --calls analysis/results/calls.tsv --out analysis/figures/out
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

# status scale, good -> critical. these categories mean good/bad rather than identity, so they
# wear status tokens and not the categorical slots. warning and serious sit close on a light
# surface, which is why every segment carries its count: colour never has to carry it alone.
OUTCOMES = [
    ("correct", "correct", "#0ca30c"),
    ("poss", "unresolved, truth among alternatives", "#fab219"),
    ("absent", "unresolved, truth absent", "#ec835a"),
    ("wrong", "wrong", "#d03b3b"),
]

SURFACE = "#ffffff"
INK = "#0b0b0b"
INK_MUTED = "#898781"
AXIS = "#c3c2b7"
# blue sequential ramp, 0 to 6 mixtures failing. magnitude, so one hue light to dark; zero sits on
# the surface so a clean locus reads as blank rather than as a colour
FAIL_RAMP = ["#ffffff", "#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95"]
# 1:1 is left out because at a balanced mixture major and minor are not identifiable, so which
# contributor a call belongs to is arbitrary. 19:1 is left out because only four of its six
# pairings gave a ratio at all, so its denominator is not the same as the others'
RATIOS = ["3:1", "9:1"]
MIXTURES_PER_RATIO = 6

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK_MUTED,
        "ytick.color": INK,
        "svg.fonttype": "none",
    }
)


def outcome(row):
    if row["status"] == "correct":
        return "correct"
    if row["status"] == "wrong":
        return "wrong"
    return "poss" if str(row["truth_in_possibilities"]) == "1" else "absent"


def load(path):
    calls = pd.read_csv(path, sep="\t", dtype=str)
    calls = calls[calls["ratio"].isin(RATIOS)].copy()
    calls["outcome"] = calls.apply(outcome, axis=1)
    calls["panel"] = calls["chromosome"].map(lambda c: "Y" if c == "chrY" else "autosomal")
    # a locus where both men carry the same allele is called right whatever the fit does, so the
    # Y panel needs this on hand to be read honestly. 44 percent of Y loci, against 6 autosomal
    pairs = calls.pivot_table(
        index=["mixture", "locus"], columns="contributor", values="truth", aggfunc="first"
    )
    shared = {k for k, row in pairs.iterrows() if row.get("major") == row.get("minor")}
    calls["shared_allele"] = [
        (m, ell) in shared for m, ell in zip(calls["mixture"], calls["locus"], strict=True)
    ]
    return calls


def counts(calls, who, panel):
    rows = calls[(calls["contributor"] == who) & (calls["panel"] == panel)]
    table = (
        rows.groupby(["ratio", "outcome"])
        .size()
        .unstack(fill_value=0)
        .reindex(RATIOS, fill_value=0)
    )
    for key, _label, _hex in OUTCOMES:
        if key not in table:
            table[key] = 0
    return table[[key for key, _l, _h in OUTCOMES]].fillna(0).astype(int)


def panel(ax, table, title):
    total = table.sum(axis=1)
    share = table.div(total.replace(0, 1), axis=0) * 100
    y = range(len(table))
    left = pd.Series(0.0, index=table.index)
    gap = 0.6  # the surface gap between segments, in axis units

    for key, label, colour in OUTCOMES:
        width = share[key]
        # a category with no calls has to draw nothing. width - gap on a zero width is negative,
        # and barh renders that backwards from the running left edge, so an outcome that never
        # happened painted a thin sliver at the far end and read as a call the run never made.
        # the gap also cannot eat more than half a real segment, or one locus out of 126 comes
        # out fainter than the phantom did
        drawn = [0.0 if w <= 0 else max(w - gap, w / 2) for w in width]
        ax.barh(y, drawn, left=left, height=0.62, color=colour, label=label, zorder=3)
        for i, (w, l0) in enumerate(zip(width, left, strict=True)):
            n = table[key].iloc[i]
            # only label inside a segment when it fits, otherwise the text is clipped
            if n and w >= 11:
                ax.text(
                    l0 + w / 2,
                    i,
                    str(n),
                    ha="center",
                    va="center",
                    fontsize=8.5,
                    color="#ffffff" if key != "poss" else INK,
                    zorder=4,
                )
        left = left + width

    ax.set_yticks(list(y))
    # n is the same in both panels, 21 autosomal and 21 Y loci per mixture, so it rides the tick
    ax.set_yticklabels([f"{r}\nn={total.loc[r]}" for r in table.index], fontsize=9.5)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 50, 100])
    ax.set_xticklabels(["0", "50", "100%"], fontsize=9)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color(AXIS)
    ax.spines["bottom"].set_linewidth(0.8)
    ax.tick_params(length=0)
    ax.set_title(title, fontsize=10, loc="left", color=INK, pad=8)


def failures(calls, who, panel_name):
    """Per locus, how many of the six mixtures at each ratio lost the truth.

    Only wrong and truth-absent count. An unresolved call that still holds the truth among its
    alternatives has not lost anything - the fit declined to pin it, which is a different failure
    and one a reader should not be invited to read as an error.
    """
    rows = calls[(calls["contributor"] == who) & (calls["panel"] == panel_name)]
    grid = (
        rows[rows["outcome"].isin(("wrong", "absent"))]
        .groupby(["locus", "ratio"])
        .size()
        .unstack(fill_value=0)
        .reindex(columns=RATIOS, fill_value=0)
    )
    if grid.empty:
        return grid
    grid = grid.fillna(0).astype(int)
    grid = grid[grid.sum(axis=1) > 0]  # a locus that never missed does not earn a row
    return grid.loc[grid.sum(axis=1).sort_values(ascending=False).index]


def failure_grid(ax, grid, title):
    ax.set_title(title, fontsize=9.5, loc="left", color=INK, pad=6)
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(False)
    if grid.empty:
        ax.text(0, 0, "no locus lost the truth", fontsize=9, color=INK_MUTED, va="top")
        ax.set_xlim(0, 1)
        ax.set_ylim(1, 0)
        return
    ax.set_xlim(-3.4, len(RATIOS))
    ax.set_ylim(len(grid), -1)
    for j, ratio in enumerate(RATIOS):
        ax.text(j + 0.5, -0.45, ratio, ha="center", fontsize=8.5, color=INK_MUTED)
    for i, locus in enumerate(grid.index):
        ax.text(-3.3, i + 0.5, locus, ha="left", va="center", fontsize=8, color=INK)
        for j, ratio in enumerate(RATIOS):
            n = int(grid.loc[locus, ratio])
            ax.add_patch(
                plt.Rectangle(
                    (j + 0.04, i + 0.06), 0.92, 0.88, facecolor=FAIL_RAMP[n], edgecolor="none"
                )
            )
            ax.text(
                j + 0.5,
                i + 0.5,
                str(n),
                ha="center",
                va="center",
                fontsize=7.5,
                color=INK_MUTED if n == 0 else ("#ffffff" if n >= 4 else INK),
            )


HEADER_IN = 1.25  # title and legend band, in inches
BARS_IN = 2.1
GAP_IN = 0.8  # between the bars and the grid: the bars' tick labels and the grid's title live here
ROW_IN = 0.26


def draw(tables, grids, who, out_path):
    # every band is a fixed number of inches. the grid below runs from 2 rows to 18 depending on
    # the contributor, and matplotlib measures both the header offset and hspace against the axes
    # height, so a fraction tuned on the tall figure closes up to nothing on the short one - which
    # is how the grid title ended up sitting on the bars' tick labels
    depth = max((len(g) for g in grids.values()), default=1)
    grid_in = ROW_IN * (depth + 1)  # + 1 for the ratio header row the grid draws above y=0
    height = HEADER_IN + BARS_IN + GAP_IN + grid_in
    fig = plt.figure(figsize=(11.5, height))
    gs = fig.add_gridspec(
        2,
        2,
        height_ratios=[BARS_IN, grid_in],
        top=1 - HEADER_IN / height,
        hspace=2 * GAP_IN / (BARS_IN + grid_in),
        wspace=0.12,
    )
    axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])]
    axes[1].sharey(axes[0])
    for ax, (name, table) in zip(axes, tables.items(), strict=True):
        panel(ax, table, name)
    axes[0].invert_yaxis()  # once only: the axes are shared, so inverting both would cancel
    axes[0].set_ylabel("mixture ratio", fontsize=10)

    for col, (name, grid) in enumerate(grids.items()):
        failure_grid(
            fig.add_subplot(gs[1, col]),
            grid,
            f"{name} - truth lost (wrong or absent), of {MIXTURES_PER_RATIO} per ratio",
        )

    fig.text(
        0.004,
        1 - 0.22 / height,
        f"{who.capitalize()} contributor - call outcomes by mixture ratio",
        fontsize=12,
        va="top",
        ha="left",
    )
    fig.legend(
        *axes[0].get_legend_handles_labels(),
        loc="upper left",
        bbox_to_anchor=(0.004, 1 - 0.52 / height),
        ncol=4,
        frameon=False,
        fontsize=8.5,
        handlelength=1.1,
        handleheight=1.1,
        columnspacing=1.4,
    )
    fig.savefig(out_path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(out_path.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(prog="figures", description="build the report figures")
    parser.add_argument("--calls", default="analysis/results/calls.tsv")
    parser.add_argument("--out", default="analysis/figures/out")
    args = parser.parse_args()

    calls = load(args.calls)
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    # clear first: a run that now misses nothing would otherwise leave the previous run's table
    # sitting there looking current
    for pattern in ("missed_*.tsv", "truth_lost_*.tsv"):
        for stale in out_dir.glob(pattern):
            stale.unlink()

    for who in ("major", "minor"):
        tables = {name: counts(calls, who, name) for name in ("autosomal", "Y")}
        grids = {name: failures(calls, who, name) for name in ("autosomal", "Y")}
        draw(tables, grids, who, out_dir / f"outcomes_{who}")
        for name, grid in grids.items():
            if not grid.empty:
                grid.to_csv(out_dir / f"truth_lost_{who}_{name}.tsv", sep="\t")
        # the table view, so no number lives only inside a mark. the Y rows are given again
        # restricted to the loci where the two men differ, since the rest are right for free
        views = []
        for name, table in tables.items():
            views.append(table.assign(n=table.sum(axis=1), panel=name, loci="all"))
            if name == "Y":
                distinct = counts(calls[~calls["shared_allele"]], who, name)
                views.append(
                    distinct.assign(n=distinct.sum(axis=1), panel=name, loci="alleles differ")
                )
        combined = pd.concat(views)
        combined.to_csv(out_dir / f"outcomes_{who}.tsv", sep="\t")
        print(f"\n{who}:")
        print(combined.to_string())
        print(f"  -> {out_dir}/outcomes_{who}.png / .pdf / .tsv")


if __name__ == "__main__":
    main()
