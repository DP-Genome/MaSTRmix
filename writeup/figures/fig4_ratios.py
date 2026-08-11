"""Figure 4. Delivered mixture ratio against nominal, before and after the read-counting fix.

The delivered ratio is measured, not assumed: every mixture carries a read group per contributor,
so counting mapped primary records by read group gives the fraction each donor actually supplied.

The "before" arm is derived rather than re-measured, because the mixtures were rebuilt and the
faulty ones no longer exist. It follows from the defect exactly. The builder divided a target
expressed in reads by a count of alignment records, and samtools view -s keeps or drops all records
sharing a read name, so a component was delivered at

    want x (primary reads / total records)

for its own pooled BAM. Both counts are read off the pooled BAMs on disk, so the derivation is
reproducible and carries no hard-coded numbers.
"""

import subprocess
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from common import bare, parser, save
from palette import AXIS, CATEGORICAL


def sh(cmd):
    return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout


def pooled_factors(pooled_dir):
    """primary reads / all records, per sample. The factor the builder silently applied."""
    out = {}
    for d in sorted(Path(pooled_dir).iterdir()):
        bam = d / "genome.bam"
        if not bam.exists():
            continue
        primary = int(sh(["samtools", "view", "-c", "-F", "0x904", str(bam)]).strip())
        records = sum(
            int(line.split("\t")[2])
            for line in sh(["samtools", "idxstats", str(bam)]).splitlines()
            if len(line.split("\t")) >= 3
        )
        out[d.name] = primary / records
    return out


def delivered(mixtures_dir, cache):
    """Measured minor share per mixture, from read groups. Cached, since it walks every BAM."""
    if Path(cache).exists():
        return pd.read_csv(cache, sep="\t")
    rows = []
    for d in sorted(Path(mixtures_dir).iterdir()):
        bam = d / "genome.bam"
        if not bam.exists():
            continue
        counts = {}
        for line in sh(["samtools", "view", "-F", "0x904", str(bam)]).splitlines():
            for field in line.split("\t"):
                if field.startswith("RG:Z:"):
                    counts[field[5:]] = counts.get(field[5:], 0) + 1
                    break
        total = sum(counts.values())
        rows.append({"mixture": d.name, **{f"n_{k}": v for k, v in counts.items()},
                     "total": total,
                     "minor_share": min(counts.values()) / total})
    df = pd.DataFrame(rows)
    Path(cache).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(cache, sep="\t", index=False)
    return df


def nominal(mixture):
    left, right = mixture.split("_")
    a, b = int(left[1:]), int(right[1:])
    return min(a, b) / (a + b)


def draw(df, out_dir):
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    lim = 0.55
    ax.plot([0, lim], [0, lim], color=AXIS, lw=1.0, zorder=1)
    ax.scatter(df["nominal"], df["before"], s=46, color=CATEGORICAL["orange"],
               edgecolor="white", linewidth=1.1, zorder=3, label="before fix (derived)")
    ax.scatter(df["nominal"], df["minor_share"], s=46, color=CATEGORICAL["blue"],
               edgecolor="white", linewidth=1.1, zorder=4, label="after fix (measured)")
    ax.set_xlim(0, lim)
    ax.set_ylim(0, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("nominal minor fraction", fontsize=9)
    ax.set_ylabel("delivered minor fraction", fontsize=9)
    ax.grid(True, lw=0.8, zorder=0)
    ax.set_axisbelow(True)
    bare(ax, keep=("bottom", "left"))
    ax.legend(fontsize=8, loc="upper left")
    save(fig, out_dir, "fig4_delivered_ratio")


if __name__ == "__main__":
    p = parser(__doc__)
    p.add_argument("--pooled", default=None, help="dir of per-sample pools (default <mixtures>/../pooled)")
    args = p.parse_args()
    pooled = args.pooled or str(Path(args.mixtures).parent / "pooled")
    factors = pooled_factors(pooled)
    print("primary/record factor per sample:",
          {k: round(v, 4) for k, v in factors.items()})
    df = delivered(args.mixtures, Path(args.out) / "delivered_ratios.tsv")
    df["nominal"] = df["mixture"].map(nominal)
    # derive what the faulty builder delivered: each side scaled by its own factor, renormalised
    def before(row):
        left, right = row["mixture"].split("_")
        (sa, ra), (sb, rb) = (left[0], int(left[1:])), (right[0], int(right[1:]))
        wa, wb = ra * factors[sa], rb * factors[sb]
        return min(wa, wb) / (wa + wb)
    df["before"] = df.apply(before, axis=1)
    df["err_before"] = df["before"] - df["nominal"]
    df["err_after"] = df["minor_share"] - df["nominal"]
    print(df[["mixture", "nominal", "before", "minor_share", "err_before", "err_after"]]
          .sort_values("nominal").to_string(index=False))
    print(f"\nworst |error| before {df['err_before'].abs().max():.4f}, "
          f"after {df['err_after'].abs().max():.4f}")
    draw(df, args.out)
