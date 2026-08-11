"""Figure 5. The 3:1 gain, per sample pairing.

One line per ordered pairing, correct autosomal minor genotypes on length alone against the same
fit given the molecule axes. Ratios are never pooled; this is the 3:1 cell only.
"""

import matplotlib.pyplot as plt
from common import bare, load_calls, parser, save
from palette import CATEGORICAL, INK

RATIO = "3:1"


def per_pairing(calls):
    sel = calls[
        (calls["ratio"] == RATIO)
        & (calls["contributor"] == "minor")
        & (calls["panel"] == "autosomal")
    ]
    out = []
    for mix, g in sel.groupby("mixture"):
        out.append(
            {
                "mixture": mix,
                "pair": g["pair"].iloc[0],
                "length": int((g["length_only_status"] == "correct").sum()),
                "molecule": int((g["status"] == "correct").sum()),
                "n": len(g),
            }
        )
    return sorted(out, key=lambda r: r["molecule"] - r["length"])


def draw(rows, out_dir):
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    # pairings that land on the same count would print their labels on top of each other
    taken = {}
    for r in rows:
        gain = r["molecule"] - r["length"]
        colour = CATEGORICAL["blue"] if gain > 0 else CATEGORICAL["orange"]
        ax.plot([0, 1], [r["length"], r["molecule"]], color=colour, lw=1.8, zorder=2,
                marker="o", markersize=6, markerfacecolor=colour, markeredgecolor="white",
                markeredgewidth=1.2)
        k = r["molecule"]
        nth = taken.get(k, 0)
        taken[k] = nth + 1
        ax.annotate(f"{r['pair']}  {gain:+d}", (1, k), textcoords="offset points",
                    xytext=(10, -3 + nth * 11), fontsize=8, color=INK)
    ax.set_xlim(-0.08, 1.55)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["length only", "molecule"], fontsize=9)
    ax.set_ylabel(f"correct minor genotypes, of {rows[0]['n']}", fontsize=9)
    ax.grid(True, axis="y", lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    bare(ax, keep=("left",))
    save(fig, out_dir, "fig5_pairings")


if __name__ == "__main__":
    args = parser(__doc__).parse_args()
    rows = per_pairing(load_calls(args.calls))
    for r in rows:
        print(f"  {r['mixture']:8} {r['pair']:5} {r['length']:3} -> {r['molecule']:3} "
              f"({r['molecule'] - r['length']:+d})")
    draw(rows, args.out)
