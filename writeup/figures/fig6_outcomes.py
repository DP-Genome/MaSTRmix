"""Figure 6. Call outcomes, four ways, per contributor.

A call is correct, wrong, or not called. Not-called splits by whether the truth was still among the
genotypes the fit was choosing between, which is the distinction binary scoring cannot make.
"""

import matplotlib.pyplot as plt
import pandas as pd
from common import MIXTURES_PER_RATIO, RATIOS, bare, load_calls, parser, save
from palette import DIVERGING, INK, INK_MUTED, SEQUENTIAL, SURFACE

OUTCOMES = [
    ("correct", "correct", DIVERGING[0]),
    ("poss", "not called, truth among alternatives", DIVERGING[1]),
    ("absent", "not called, truth absent", DIVERGING[2]),
    ("wrong", "wrong", DIVERGING[3]),
]


def counts(calls, who, panel):
    rows = calls[(calls["contributor"] == who) & (calls["panel"] == panel)]
    t = rows.groupby(["ratio", "outcome"]).size().unstack(fill_value=0).reindex(RATIOS, fill_value=0)
    for key, _l, _c in OUTCOMES:
        if key not in t:
            t[key] = 0
    return t[[k for k, _l, _c in OUTCOMES]].fillna(0).astype(int)


def lost(calls, who, panel):
    """Per locus, mixtures where the truth was lost - wrong or absent. Not-called-but-held is not."""
    rows = calls[(calls["contributor"] == who) & (calls["panel"] == panel)]
    g = (
        rows[rows["outcome"].isin(("wrong", "absent"))]
        .groupby(["locus", "ratio"])
        .size()
        .unstack(fill_value=0)
        .reindex(columns=RATIOS, fill_value=0)
    )
    if g.empty:
        return g
    g = g.fillna(0).astype(int)
    g = g[g.sum(axis=1) > 0]
    return g.loc[g.sum(axis=1).sort_values(ascending=False).index]


def bars(ax, table):
    total = table.sum(axis=1)
    share = table.div(total.replace(0, 1), axis=0) * 100
    left = pd.Series(0.0, index=table.index)
    gap = 0.6
    for key, label, colour in OUTCOMES:
        w = share[key]
        # a zero-count outcome must draw nothing; w - gap would go negative and render backwards
        drawn = [0.0 if x <= 0 else max(x - gap, x / 2) for x in w]
        ax.barh(range(len(table)), drawn, left=left, height=0.6, color=colour, label=label, zorder=3)
        for i, (x, l0) in enumerate(zip(w, left, strict=True)):
            n = table[key].iloc[i]
            if n and x >= 11:
                ax.text(
                    l0 + x / 2, i, str(n), ha="center", va="center", fontsize=8,
                    color=SURFACE if key in (0, 3) or colour in (DIVERGING[0], DIVERGING[3]) else INK,
                    zorder=4,
                )
        left = left + w
    ax.set_yticks(range(len(table)))
    ax.set_yticklabels([f"{r}\nn={total.loc[r]}" for r in table.index], fontsize=8.5)
    ax.set_xlim(0, 100)
    ax.set_xticks([0, 50, 100])
    ax.set_xticklabels(["0", "50", "100%"], fontsize=8)
    bare(ax)


def grid(ax, g):
    ax.set_xticks([])
    ax.set_yticks([])
    bare(ax, keep=())
    if g.empty:
        ax.text(0, 0, "none", fontsize=8, color=INK_MUTED, va="top")
        ax.set_xlim(0, 1)
        ax.set_ylim(1, 0)
        return
    ax.set_xlim(-3.4, len(RATIOS))
    ax.set_ylim(len(g), -1)
    for j, r in enumerate(RATIOS):
        ax.text(j + 0.5, -0.45, r, ha="center", fontsize=8, color=INK_MUTED)
    for i, locus in enumerate(g.index):
        ax.text(-3.3, i + 0.5, locus, ha="left", va="center", fontsize=7.5, color=INK)
        for j, r in enumerate(RATIOS):
            n = int(g.loc[locus, r])
            ax.add_patch(
                plt.Rectangle((j + 0.04, i + 0.08), 0.92, 0.84,
                              facecolor=SEQUENTIAL[n], edgecolor="none")
            )
            ax.text(j + 0.5, i + 0.5, str(n), ha="center", va="center", fontsize=7,
                    color=INK_MUTED if n == 0 else (SURFACE if n >= 4 else INK))


def draw(calls, who, out_dir):
    tables = {p: counts(calls, who, p) for p in ("autosomal", "Y")}
    grids = {p: lost(calls, who, p) for p in ("autosomal", "Y")}
    depth = max((len(g) for g in grids.values()), default=1)
    header, bars_in, gap_in, row_in = 0.55, 1.7, 0.75, 0.24
    grid_in = row_in * (depth + 1)
    h = header + bars_in + gap_in + grid_in
    fig = plt.figure(figsize=(9.6, h))
    gs = fig.add_gridspec(2, 2, height_ratios=[bars_in, grid_in], top=1 - header / h,
                          hspace=2 * gap_in / (bars_in + grid_in), wspace=0.1)
    axes = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])]
    axes[1].sharey(axes[0])
    for ax, (name, t) in zip(axes, tables.items(), strict=True):
        bars(ax, t)
        ax.set_title(name, fontsize=9, loc="left", color=INK, pad=6)
    axes[0].invert_yaxis()
    for col, (name, g) in enumerate(grids.items()):
        gx = fig.add_subplot(gs[1, col])
        grid(gx, g)
        gx.set_title(f"truth lost, of {MIXTURES_PER_RATIO}", fontsize=8, loc="left",
                     color=INK_MUTED, pad=5)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper left",
               bbox_to_anchor=(0.004, 1 - 0.06 / h), ncol=4, fontsize=8,
               handlelength=1.0, handleheight=1.0, columnspacing=1.3)
    save(fig, out_dir, f"fig6_outcomes_{who}")


if __name__ == "__main__":
    args = parser(__doc__).parse_args()
    calls = load_calls(args.calls)
    for who in ("major", "minor"):
        draw(calls, who, args.out)
