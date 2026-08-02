"""Build the stutter table as a line through LUS rather than one ratio per locus.

The other two calibrators both hand a locus a single number. That number has to serve every allele
at the locus, and at the compound loci the alleles are not alike: TH01 carries LUS 9, 8 and 6
within one repeat of each other, and VWA has an LUS 4 allele two repeats from an LUS 11 one. What
stutter tracks is the longest uninterrupted run, so a locus-keyed ratio is averaging over the very
thing that drives it.

So the ratio is fitted against LUS instead, one line per repeat unit length, since a trinucleotide
slips far more per repeat than a pentanucleotide does. Each locus still gets a row - the table stays
locus-keyed, which is what the pipeline loads - but the row carries the line, and stutter.py reads
it at each peak's own LUS. The plain ratios stay in the row as the fallback for a read whose motif
didn't parse and so has no LUS.

    python -m mixmastr.calibrate_lus --single-source assets/single_source/combined_summary_sup5.2.tsv

Wants the Motif_Resolved column, which is where the structure of each peak comes from.
"""

import argparse
import sys
from collections import defaultdict
from pathlib import Path
from statistics import fmean, stdev

from mixmastr import loci, motif
from mixmastr.calibrate import (
    MIN_GAP,
    _load_histograms,
    _load_profiles,
    _match_barcodes,
    _parents,
)
from mixmastr.calibrate_grouped import unit_lengths
from mixmastr.stutter import LocusStutter, LusLine, StutterModel

MOTIF_COLUMN = "Motif_Resolved"


def calibrate_lus(
    single_source_path,
    stutter_out,
    truth_dir="assets/truth",
    loci_dir="assets/database/loci",
    min_gap=MIN_GAP,
):
    """Fit sr against LUS per unit length and write one row per locus. Returns (n_loci, n_lines)."""
    seen = observations(single_source_path, truth_dir, min_gap)
    lengths = unit_lengths(loci_dir)

    pooled = defaultdict(list)
    for locus, records in seen.items():
        if locus in lengths:
            pooled[lengths[locus]] += records

    lines, spreads = {}, {}
    for unit, records in pooled.items():
        line = _fit(records)
        if line is None:
            continue
        lines[unit] = line
        spreads[unit] = _residual_spread(records, line)

    ratios = {}
    for locus, unit in lengths.items():
        if locus in loci.EXCLUDE:
            continue
        records = seen.get(locus)
        line = lines.get(unit)
        if line is None:
            # no line for this unit length - DYS448 is the only hexanucleotide and every allele it
            # was measured on carries the same LUS, so there is nothing to fit a slope through.
            # fall back to the locus's own mean rather than dropping it, which would take the
            # locus out of the run altogether.
            if not records:
                continue
            ratios[locus] = LocusStutter(
                sr_minus=fmean([r[1] for r in records]),
                sr_plus=fmean([r[2] for r in records]),
                sd_minus=stdev([r[1] for r in records]) if len(records) > 1 else 0.0,
                sd_plus=stdev([r[2] for r in records]) if len(records) > 1 else 0.0,
                n_obs=len(records),
            )
            continue
        # the plain ratios are only reached when a peak has no LUS, so read the line at whatever
        # LUS this locus's alleles actually carried
        stretch = fmean([r[0] for r in records]) if records else _catalogue_lus(loci_dir, locus)
        sd_minus, sd_plus = spreads[unit]
        ratios[locus] = LocusStutter(
            sr_minus=line.minus(stretch),
            sr_plus=line.plus(stretch),
            sd_minus=sd_minus,
            sd_plus=sd_plus,
            n_obs=len(records or ()),
            line=line,
        )
    StutterModel(ratios).to_tsv(stutter_out)
    return len(ratios), len(lines)


def observations(single_source_path, truth_dir="assets/truth", min_gap=MIN_GAP):
    """{locus: [(lus, n-1 fraction, n+1 fraction), ...]} measured against known alleles.

    Same parent rule as the per-locus calibrator - a Y locus is haploid, a homozygote gives one
    clean parent, a heterozygote gives two if they sit far enough apart - but the parent's peak is
    taken at one structure rather than pooled over the CE, because that is where the LUS is.
    """
    histograms = _load_histograms(single_source_path)
    profiles = _load_profiles(truth_dir)
    barcodes = _match_barcodes(histograms, profiles)
    structures = _load_structures(single_source_path)

    seen = defaultdict(list)
    for (barcode, locus), histogram in structures.items():
        sample = barcodes.get(barcode)
        if sample is None or locus in loci.EXCLUDE:
            continue
        genotype = profiles[sample].get(locus.upper())
        if not genotype:
            continue
        for parent_ce in _parents(genotype, locus, min_gap):
            here = {key: reads for key, reads in histogram.items() if key[0] == parent_ce}
            if not here:
                continue
            (_ce, structure), parent = max(here.items(), key=lambda kv: kv[1])
            blocks = motif.parse(structure)
            if parent <= 0 or not blocks:
                continue
            stretch = max(count for _unit, count in blocks)
            minus = sum(r for (ce, _m), r in histogram.items() if ce == round(parent_ce - 1.0, 1))
            plus = sum(r for (ce, _m), r in histogram.items() if ce == round(parent_ce + 1.0, 1))
            seen[locus].append((stretch, minus / parent, plus / parent))
    return dict(seen)


def _fit(records):
    """Least squares through (LUS, ratio) for both directions, or None if LUS never varies."""
    xs = [r[0] for r in records]
    if len(set(xs)) < 2:
        return None
    mean_x = fmean(xs)
    spread_x = sum((x - mean_x) ** 2 for x in xs)
    coefficients = []
    for column in (1, 2):
        ys = [r[column] for r in records]
        mean_y = fmean(ys)
        slope = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys, strict=True)) / spread_x
        coefficients += [slope, mean_y - slope * mean_x]
    return LusLine(*coefficients)


def _residual_spread(records, line):
    """How far the observations sit off the line, which is the band the peel opens."""
    out = []
    for column, predict in ((1, line.minus), (2, line.plus)):
        residuals = [r[column] - predict(r[0]) for r in records]
        out.append(stdev(residuals) if len(residuals) > 1 else 0.0)
    return tuple(out)


def _catalogue_lus(loci_dir, locus):
    """Mean LUS over a locus's catalogue alleles, for a locus nothing was measured at."""
    path = Path(loci_dir) / f"{locus}_Structure_Variant.tsv"
    values = []
    for line in path.read_text().splitlines()[1:]:
        fields = line.split("\t")
        if len(fields) < 2 or fields[0] == "Locus":
            continue
        blocks = motif.parse(fields[1])
        if blocks:
            values.append(max(count for _unit, count in blocks))
    return fmean(values) if values else 0.0


def _load_structures(path):
    """single-source table -> {(barcode, locus): {(ce, structure): reads}}."""
    out = defaultdict(lambda: defaultdict(float))
    with open(path) as handle:
        col = {name: i for i, name in enumerate(handle.readline().rstrip("\n").split("\t"))}
        if MOTIF_COLUMN not in col:
            raise SystemExit(f"{path} has no {MOTIF_COLUMN} column")
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            try:
                ce = round(float(fields[col["CE_Number"]]), 1)
                reads = float(fields[col["RawCounts"]])
            except (ValueError, IndexError):
                continue
            structure = fields[col[MOTIF_COLUMN]]
            if structure:
                out[(fields[col["Barcode"]], fields[col["Locus"]])][(ce, structure)] += reads
    return out


def main():
    parser = argparse.ArgumentParser(
        prog="mixmastr-calibrate-lus",
        description="build the stutter table as a line through LUS per repeat unit length",
    )
    parser.add_argument(
        "--single-source",
        default="assets/single_source/combined_summary_sup5.2.tsv",
        help="single-source read-count table, with a Motif_Resolved column",
    )
    parser.add_argument("--stutter-out", default="config/stutter_ratios_lus.tsv")
    parser.add_argument("--truth", default="assets/truth", help="dir of per-sample truth profiles")
    parser.add_argument("--loci", default="assets/database/loci", help="dir of the locus catalogue")
    parser.add_argument(
        "--min-gap",
        type=int,
        default=MIN_GAP,
        help="min repeats between two heterozygous alleles to measure either",
    )
    args = parser.parse_args()

    source = Path(args.single_source)
    if not source.exists():
        print(f"single-source table not found: {source}", file=sys.stderr)
        sys.exit(1)

    n_loci, n_lines = calibrate_lus(source, args.stutter_out, args.truth, args.loci, args.min_gap)
    print(f"{n_loci} loci over {n_lines} unit-length lines -> {args.stutter_out}")


if __name__ == "__main__":
    main()
