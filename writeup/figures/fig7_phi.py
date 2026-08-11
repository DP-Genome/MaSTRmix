"""Figure 7. The ratio estimator, not the ratio, predicts failure.

Each scored mixture, its estimated mixture ratio against the true one, coloured by which estimator
supplied it and sized by how many autosomal minor calls came back wrong.
"""

import matplotlib.pyplot as plt
import pandas as pd
from common import bare, parser, save
from palette import AXIS, CATEGORICAL, INK, INK_MUTED

SOURCE_COLOUR = {
    "Y": CATEGORICAL["blue"],
    "autosomal": CATEGORICAL["orange"],
    "balanced": CATEGORICAL["aqua"],
}


def per_mixture(calls):
    rows = []
    for mix, g in calls.groupby("mixture"):
        auto_minor = g[(g["contributor"] == "minor") & (g["panel"] == "autosomal")]
        rows.append(
            {
                "mixture": mix,
                "ratio": g["ratio"].iloc[0],
                "source": g["phi_source"].iloc[0],
                "phi_called": float(g["phi_called"].iloc[0]),
                "phi_truth": float(g["phi_truth"].iloc[0]),
                "wrong": int((auto_minor["status"] == "wrong").sum()),
                "n": len(auto_minor),
            }
        )
    return pd.DataFrame(rows)


def draw(df, out_dir):
    fig, ax = plt.subplots(figsize=(5.4, 4.4))
    lo, hi = 0.45, 1.0
    ax.plot([lo, hi], [lo, hi], color=AXIS, lw=1.0, zorder=1)
    for source, g in df.groupby("source"):
        ax.scatter(
            g["phi_truth"], g["phi_called"],
            s=40 + 9 * g["wrong"], color=SOURCE_COLOUR.get(source, INK_MUTED),
            edgecolor="white", linewidth=1.2, alpha=0.9, zorder=3, label=source,
        )
    # the one mixture at 9:1 whose Y estimator did not fire, beside five that it did
    ctrl = df[(df["ratio"] == "9:1") & (df["source"] == "autosomal")]
    for _, r in ctrl.iterrows():
        ax.annotate(r["mixture"], (r["phi_truth"], r["phi_called"]),
                    textcoords="offset points", xytext=(9, -3), fontsize=8, color=INK)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_xlabel("true major share", fontsize=9)
    ax.set_ylabel("estimated major share", fontsize=9)
    ax.set_aspect("equal")
    ax.grid(True, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    bare(ax, keep=("bottom", "left"))
    ax.legend(fontsize=8, loc="upper left", title="estimator", title_fontsize=8)
    save(fig, out_dir, "fig7_phi_by_source")


if __name__ == "__main__":
    args = parser(__doc__).parse_args()
    from common import load_calls

    calls = load_calls(args.calls, ratios=None)  # every scored mixture, 1:1 and 19:1 included
    df = per_mixture(calls)
    print(df.sort_values(["ratio", "mixture"]).to_string(index=False))
    draw(df, args.out)
