"""Build the stutter table with loci pooled by repeat unit length.

The other calibrator measures every locus on its own observations. That is the right thing when a
locus has enough of them, but it leaves PENTAD with no row at all - all three reference samples
are heterozygous one repeat apart there, so nothing is measurable. The single-source table also
has no n+1 bin for DYS393, which the per-locus calibrator now fills by borrowing a pooled
median; grouping is an alternative answer to the same hole.

Slippage tracks the repeat unit far more than it tracks the locus: on this data the trinucleotides
average 0.235, the tetranucleotides 0.109 and the pentanucleotides 0.043, with the panel's one
hexanucleotide a group of its own. So pooling every observation from loci that share a unit length
gives a locus with thin or missing data a number from the right neighbourhood instead of no
number, or a global average that would be roughly three times too high for a pentanucleotide.

Writes one row per locus, each carrying its group's value, so the table drops straight into the
pipeline in place of the per-locus one. In these rows n_obs is the number of loci pooled, not the
number of observations, because the spread beside it is pooled across those loci. Every locus takes the group's number, including the ones
with a perfectly good measurement of their own - that is the point, since the question this
answers is what pooling costs, not how to build the best table. It costs a lot at a locus whose
own ratio is far from its group's: TH01 measures 0.0118 and its group says 0.111, and peeling
TH01 with the grouped table folds a 200-read minor allele into the major that the per-locus
table keeps. Use calibrate.py for a table to actually run with.

    python -m mastrmix.sample_analysis.calibrate_grouped --single-source assets/single_source/combined_summary_sup5.2.tsv
"""

import argparse
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mode, stdev

from mastrmix import loci, motif
from mastrmix.sample_analysis.calibrate import (
    MIN_GAP,
    _load_histograms,
    _load_profiles,
    _match_barcodes,
    _pooled,
    _rate,
    observations,
)
from mastrmix.sample_analysis.stutter import LocusStutter, StutterModel


def calibrate_grouped(
    single_source_path,
    stutter_out,
    truth_dir="assets/truth",
    loci_dir="assets/database/loci",
    min_gap=MIN_GAP,
    samples=None,
):
    """Pool the observations by repeat unit length and write one row per locus.
    Returns (n_loci, n_groups)."""
    histograms = _load_histograms(single_source_path)
    profiles = _load_profiles(truth_dir, samples)
    barcodes = _match_barcodes(histograms, profiles)
    seen = observations(histograms, profiles, barcodes, min_gap)

    lengths = unit_lengths(loci_dir)
    pooled_minus = defaultdict(list)
    pooled_plus = defaultdict(list)
    per_locus = defaultdict(list)  # unit -> [(locus's n-1 fractions, its n+1 fractions), ...]
    for locus, (minus, plus) in seen.items():
        unit = lengths.get(locus)
        if unit is None:
            continue
        pooled_minus[unit] += minus
        pooled_plus[unit] += plus
        per_locus[unit].append((minus, plus))

    # one policy with the per-locus calibrator, one implementation: a direction nobody in the
    # group measured borrows the across-loci median and its spread through _rate, instead of
    # crashing on the minus side and asserting a certain zero on the plus side
    floor_minus = _pooled(seen, 0)
    floor_plus = _pooled(seen, 1)
    groups = {}
    for unit, minus in pooled_minus.items():
        plus = pooled_plus[unit]
        sr_minus, borrowed_sd_minus = _rate(minus, *floor_minus)
        sr_plus, borrowed_sd_plus = _rate(plus, *floor_plus)
        groups[unit] = LocusStutter(
            sr_minus=sr_minus,
            sr_plus=sr_plus,
            sd_minus=_pooled_sd(per_locus[unit], 0) if any(minus) else borrowed_sd_minus,
            sd_plus=_pooled_sd(per_locus[unit], 1) if any(plus) else borrowed_sd_plus,
            n_obs=len(per_locus[unit]),
        )

    # every locus in the catalogue gets its group's row, not only the ones with observations.
    # that is deliberate: it makes the table a clean measurement of what pooling does. it also
    # means a locus like PENTAD, which nothing can measure, ends up callable.
    ratios = {
        locus: groups[unit]
        for locus, unit in lengths.items()
        if unit in groups and not loci.is_excluded(locus)
    }
    # write-only: this model is serialized, never peels
    StutterModel(ratios, band=None).to_tsv(stutter_out)
    return len(ratios), len(groups)


def _pooled_sd(per_locus, direction):
    """Within-locus spread, pooled across the group.

    The spread the peel wants is how much one locus's ratio wobbles between measurements, because
    it sets the band deciding whether a peak is stutter or an allele. Taking the sd over every
    pooled observation measured something else: how far the loci sit from each other. TH01 at
    0.015 against FGA at 0.16 is a real difference between two loci, not noise in either, and
    feeding it in as noise makes the band far wider than the data warrants.

    So pool the variances instead, weighted by degrees of freedom, which is the usual estimator
    and leaves only the within-locus part.
    """
    numerator = 0.0
    degrees = 0
    for pair in per_locus:
        values = pair[direction]
        if len(values) > 1:
            numerator += (len(values) - 1) * stdev(values) ** 2
            degrees += len(values) - 1
    return (numerator / degrees) ** 0.5 if degrees else 0.0


def unit_lengths(loci_dir):
    """{locus: repeat unit length in bp}, read off the catalogue motifs.

    A locus can spell more than one unit - D12S391 has AGAT and AGAC - but they are the same
    length, so each allele votes once and the locus takes the modal vote.

    The vote is the unit of the block holding that allele's longest run. Counting every repeating
    block instead made DYS19 a dinucleotide: it carries three short [TA] blocks against two [TCTA]
    ones, so the pairs outvoted the repeat the locus is actually named for, and it ended up in a
    group of its own.
    """
    lengths = {}
    for path in sorted(Path(loci_dir).glob("*_Structure_Variant.tsv")):
        seen = []
        for line in path.read_text().splitlines()[1:]:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4 or fields[0] == "Locus":
                continue
            blocks = motif.parse(fields[1])
            if blocks:
                longest = max(count for _unit, count in blocks)
                seen.append(len(next(unit for unit, count in blocks if count == longest)))
        if seen:
            lengths[path.name.replace("_Structure_Variant.tsv", "")] = mode(seen)
    return lengths


def main():
    parser = argparse.ArgumentParser(
        prog="mastrmix-calibrate-grouped",
        description="build the stutter table with loci pooled by repeat unit length",
    )
    parser.add_argument(
        "--single-source",
        required=True,
        help="single-source read-count table (Barcode, Locus, CE_Number, RawCounts, ...)",
    )
    parser.add_argument("--stutter-out", default="config/stutter_ratios_grouped.tsv")
    parser.add_argument("--truth", default="assets/truth", help="dir of per-sample truth profiles")
    parser.add_argument("--loci", default="assets/database/loci", help="dir of the locus catalogue")
    parser.add_argument(
        "--min-gap",
        type=int,
        default=MIN_GAP,
        help="min repeats between two heterozygous alleles to measure either",
    )
    parser.add_argument(
        "--samples",
        help="comma-separated reference samples to calibrate on; default is all of them",
    )
    args = parser.parse_args()

    source = Path(args.single_source)
    if not source.exists():
        print(f"single-source table not found: {source}", file=sys.stderr)
        sys.exit(1)

    samples = [s.strip() for s in args.samples.split(",")] if args.samples else None
    Path(args.stutter_out).parent.mkdir(parents=True, exist_ok=True)
    n_loci, n_groups = calibrate_grouped(
        source, args.stutter_out, args.truth, args.loci, args.min_gap, samples
    )
    print(f"{n_loci} loci over {n_groups} unit-length groups -> {args.stutter_out}")


if __name__ == "__main__":
    main()
