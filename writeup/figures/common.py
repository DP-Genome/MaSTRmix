"""Shared setup for the report figures.

Every figure script takes the same options, so pointing the set at a different run is one flag:

    python fig6_outcomes.py --calls /path/to/other/calls.tsv --out /path/to/figures

Titles are deliberately absent. Captions go in the report, not in the image.
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from palette import AXIS, GRID, INK, INK_MUTED, SURFACE  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
DEFAULT_CALLS = REPO / "analysis" / "results" / "calls.tsv"
DEFAULT_RUNS = REPO / "output" / "runs"
DEFAULT_MIXTURES = REPO / "input" / "mixtures"
DEFAULT_OUT = Path(__file__).resolve().parent / "out"

RATIOS = ["3:1", "9:1"]
MIXTURES_PER_RATIO = 6

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
        "font.size": 9,
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": AXIS,
        "axes.linewidth": 0.8,
        "xtick.color": INK_MUTED,
        "ytick.color": INK_MUTED,
        "xtick.labelcolor": INK,
        "ytick.labelcolor": INK,
        "grid.color": GRID,
        "grid.linewidth": 0.8,
        "legend.frameon": False,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
    }
)


def parser(description):
    p = argparse.ArgumentParser(description=description)
    p.add_argument("--calls", default=str(DEFAULT_CALLS), help="scored calls table")
    p.add_argument("--runs", default=str(DEFAULT_RUNS), help="dir of finished run dirs")
    p.add_argument("--mixtures", default=str(DEFAULT_MIXTURES), help="dir of built mixtures")
    p.add_argument("--out", default=str(DEFAULT_OUT), help="where the figures go")
    return p


def load_calls(path, ratios=RATIOS):
    """The scored table, restricted to the ratios the report uses, with outcome derived."""
    calls = pd.read_csv(path, sep="\t", dtype=str)
    if ratios:
        calls = calls[calls["ratio"].isin(ratios)].copy()
    calls["panel"] = calls["chromosome"].map(lambda c: "Y" if c == "chrY" else "autosomal")
    calls["outcome"] = calls.apply(
        lambda r: "correct"
        if r["status"] == "correct"
        else "wrong"
        if r["status"] == "wrong"
        else ("poss" if str(r["truth_in_possibilities"]) == "1" else "absent"),
        axis=1,
    )
    return calls


def bare(ax, keep=("bottom",)):
    """Strip the frame down to the spines that carry meaning."""
    for side in ("top", "right", "bottom", "left"):
        ax.spines[side].set_visible(side in keep)
    ax.tick_params(length=0)


def save(fig, out_dir, name):
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  -> {out}/{name}.png / .pdf")
