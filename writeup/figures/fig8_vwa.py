"""Figure 8. vWA: the two stutter-invariant axes at one locus.

(a) The flanking SNP axis. Every catalogued site above the MAF floor, placed by distance from the
    repeat edge and coloured by minor allele frequency. The extent of the sequenced amplicon is
    marked, because a site outside it cannot be read no matter how informative it is.

(b) The block structure axis, inside the repeat. Three catalogued alleles share CE 15 at vWA and
    differ only in how the blocks are arranged. Read counts are real, from the run given by
    --mixture. At vWA in these samples CE 15 carries no true allele, so what is drawn is stutter
    from the CE 16 parent, and that is the point worth showing: one parent throws its n-1 product
    into two distinct block vectors, which is why the peel walks the block lattice and not the
    number line.

    python fig8_vwa.py [--mixture C3_T1] [--locus VWA]
"""

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from common import bare, parser, save
from matplotlib.patches import Rectangle
from palette import AXIS, CATEGORICAL, INK, INK_MUTED, SEQUENTIAL, SURFACE

# MAF bands, low to high. one hue, darker is commoner, since this is magnitude and not identity
BANDS = [(0.05, 0.20), (0.20, 0.40), (0.40, 1.01)]
BAND_COLOUR = [SEQUENTIAL[2], SEQUENTIAL[4], SEQUENTIAL[6]]
BAND_LABEL = ["0.05 - 0.2", "0.2 - 0.4", "0.4 and above"]

# the reachability classes that lie inside the amplicon as sequenced
IN_AMPLICON = {"current_amplicon"}
WINDOW = 700  # bp either side of the repeat edge to draw


def band(maf):
    for i, (lo, hi) in enumerate(BANDS):
        if lo <= maf < hi:
            return i
    return 0


def repeat_span(db_bed, locus):
    for line in open(db_bed):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) >= 4 and f[3].upper() == locus.upper():
            return int(f[1]), int(f[2])
    raise SystemExit(f"{locus} not in {db_bed}")


def panel_sites(panel_path, locus, span, min_maf=0.05):
    out, seen = [], set()
    for r in csv.DictReader(open(panel_path), delimiter="\t"):
        if r["locus"].upper() != locus.upper():
            continue
        pos = int(r["pos_hg38"])
        if span[0] < pos <= span[1] or pos in seen:
            continue
        if float(r["MAF_global"]) < min_maf:
            continue
        seen.add(pos)
        out.append(r)
    return sorted(out, key=lambda r: int(r["pos_hg38"]))


def informative_positions(runs_dir, locus):
    found = set()
    for p in Path(runs_dir).glob("*/informative_snps.tsv"):
        for r in csv.DictReader(open(p), delimiter="\t"):
            if r["locus"].upper() == locus.upper():
                found.add(int(r["pos"]))
    return found


def draw_map(ax, sites, span, informative, label_top=2):
    edge_lo, edge_hi = -(span[1] - span[0]) / 2, (span[1] - span[0]) / 2
    centre = (span[0] + span[1]) / 2

    ax.axhline(0, color="#eef1f5", lw=16, zorder=1, solid_capstyle="butt")
    amp = [int(r["pos_hg38"]) - centre for r in sites if r["reachability"] in IN_AMPLICON]
    if amp:
        lo, hi = min(min(amp), edge_lo), max(max(amp), edge_hi)
        ax.add_patch(Rectangle((lo, -0.34), hi - lo, 0.68, facecolor="#f6f8fb",
                               edgecolor=AXIS, lw=0.8, ls=(0, (3, 2)), zorder=0))
        # under the bar, not over it: the top-MAF callouts occupy the space above
        ax.text((lo + hi) / 2, -0.62, "sequenced amplicon", ha="center", va="top", fontsize=7.5,
                color=INK_MUTED)

    ax.add_patch(Rectangle((edge_lo, -0.30), edge_hi - edge_lo, 0.60,
                           facecolor=CATEGORICAL["blue"], edgecolor="none", zorder=4))
    ax.text(0, 0.40, "STR", ha="center", va="bottom", fontsize=8,
            color=CATEGORICAL["blue"], fontweight="bold")

    ranked = sorted(sites, key=lambda r: -float(r["MAF_global"]))
    top = {int(r["pos_hg38"]) for r in ranked[:label_top]}
    for r in sites:
        d = int(r["pos_hg38"]) - centre
        maf = float(r["MAF_global"])
        pos = int(r["pos_hg38"])
        h = 0.30 if pos in top else 0.22
        ax.plot([d, d], [-h, h], color=BAND_COLOUR[band(maf)], lw=2.2 if pos in top else 1.6,
                solid_capstyle="butt", zorder=5)
    # the two highest-MAF sites are called out by frequency alone. neither carries an rsid in this
    # panel, and naming that in the figure would say more about the panel than about the locus
    for rank, r in enumerate(ranked[:label_top]):
        d = int(r["pos_hg38"]) - centre
        ax.annotate(f"MAF {float(r['MAF_global']):.2f}", (d, 0.30),
                    textcoords="offset points", xytext=(0, 26 if rank == 0 else 8),
                    ha="center", fontsize=7.5, color=INK,
                    arrowprops=dict(arrowstyle="-", color=AXIS, lw=0.7, shrinkA=1, shrinkB=1))

    ax.set_xlim(-WINDOW, WINDOW)
    ax.set_ylim(-0.85, 1.15)
    ax.set_yticks([])
    ax.set_xlabel("(bp)", fontsize=8.5, color=INK_MUTED)
    ax.tick_params(labelsize=8)
    bare(ax, keep=("bottom",))


def draw_blocks(ax, rows, ce):
    """One horizontal block diagram per allele sharing a CE, with its read count."""
    unit_colour = {}
    order = [CATEGORICAL["blue"], CATEGORICAL["orange"], CATEGORICAL["aqua"]]
    for _m, blocks, _n in rows:
        for unit, _c in blocks:
            unit_colour.setdefault(unit, order[len(unit_colour) % len(order)])

    for i, (motif_text, blocks, _n) in enumerate(rows):
        y = len(rows) - 1 - i
        x = 0
        for unit, count in blocks:
            ax.add_patch(Rectangle((x, y - 0.28), count, 0.56, facecolor=unit_colour[unit],
                                   edgecolor=SURFACE, lw=1.4, zorder=3))
            if count >= 2:
                ax.text(x + count / 2, y, f"{unit}", ha="center", va="center", fontsize=6.5,
                        color=SURFACE, zorder=4)
            x += count
        ax.text(x + 0.4, y, motif_text, ha="left", va="center", fontsize=7.5, color=INK,
                family="monospace")

    # no legend: every block carries its unit name, so a key would repeat what the bars already say
    ax.set_xlim(-0.6, 30)
    ax.set_ylim(-0.55, len(rows) - 0.45)
    ax.set_yticks([])
    ax.set_xticks([])
    bare(ax, keep=())


def main():
    p = parser(__doc__)
    p.add_argument("--locus", default="VWA")
    p.add_argument("--mixture", default="C3_T1")
    p.add_argument("--ce", type=float, default=15.0)
    p.add_argument("--alleles", type=int, default=2,
                   help="how many of the alleles at that CE to draw, commonest first")
    p.add_argument("--db-bed", default=None)
    p.add_argument("--panel", default=None)
    args = p.parse_args()

    from common import REPO

    db_bed = args.db_bed or str(REPO / "assets" / "database" / "DB.bed")
    panel = args.panel or str(REPO / "assets" / "panels" / "final_panel_hg38.tsv")

    span = repeat_span(db_bed, args.locus)
    sites = panel_sites(panel, args.locus, span)
    inf = informative_positions(args.runs, args.locus)
    print(f"{args.locus}: repeat {span[1] - span[0]} bp, {len(sites)} panel sites above MAF floor, "
          f"{len(inf)} ever informative")
    for r in sorted(sites, key=lambda r: -float(r['MAF_global']))[:2]:
        name = r["rsid"] if r["rsid"] not in (".", "") else "unnamed"
        print(f"  top MAF: {name:10} MAF {float(r['MAF_global']):.3f}  "
              f"dist {r['dist_to_STR_bp']:>6} bp  {r['reachability']}")

    # the package is not installed, so reach it through the repo root the same way score_runs does
    sys.path.insert(0, str(REPO))
    from mixmastr import motif

    mol = pd.read_csv(Path(args.runs) / args.mixture / "molecules.tsv", sep="\t")
    at_ce = mol[(mol["locus"] == args.locus) & (mol["CE"] == args.ce)]
    grouped = at_ce.groupby("motif")["n_reads"].sum().sort_values(ascending=False)
    rows = [(m, motif.parse(m), int(n)) for m, n in grouped.items()][: args.alleles]
    print(f"  {args.mixture} CE {args.ce:g}: {len(rows)} distinct block vectors")
    for m, _b, n in rows:
        print(f"    {n:>6,}  {m}")

    fig = plt.figure(figsize=(9.6, 4.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 0.55], hspace=0.55)
    ax0 = fig.add_subplot(gs[0])
    draw_map(ax0, sites, span, inf)
    ax0.text(-0.055, 1.10, "a", transform=ax0.transAxes, fontsize=11, fontweight="bold")
    ax1 = fig.add_subplot(gs[1])
    draw_blocks(ax1, rows, args.ce)
    ax1.text(-0.055, 1.06, "b", transform=ax1.transAxes, fontsize=11, fontweight="bold")

    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c) for c in BAND_COLOUR]
    fig.legend(handles, BAND_LABEL, loc="upper right",
               bbox_to_anchor=(0.99, 1.02), ncol=4, fontsize=7.5, handlelength=1.0,
               columnspacing=1.2, title="minor allele frequency", title_fontsize=7.5)
    save(fig, args.out, f"fig8_{args.locus.lower()}_axes")


if __name__ == "__main__":
    main()
