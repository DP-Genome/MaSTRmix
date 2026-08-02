"""Build the per-locus reference tables (stutter + amplification) from the single-source data.

This is a one-off step you run BEFORE the pipeline, not per sample. The single-source barcodes -
each a known single contributor - are where I *measure* the two per-locus tables the pipeline can't
guess: how big each locus's PCR stutter is, and what share of a run's reads each locus normally
carries. Neither changes from one mixture to the next, so calibration lives here, on its own, and
the pipeline only ever loads what this writes.

    python -m mixmastr.calibrate --single-source assets/single_source/combined_summary_sup5.2.tsv

Writes config/stutter_ratios.tsv and config/locus_amplification.tsv (override with the --*-out flags).
The stutter model and the amplification baseline objects themselves live in stutter.py and qc.py -
this file owns the *measuring*; those files own *loading and applying* what's measured.
"""

import argparse
import sys
from collections import defaultdict
from pathlib import Path
from statistics import fmean, pstdev, quantiles

from mixmastr.config import Config
from mixmastr.qc import AmplificationBaseline
from mixmastr.stutter import LocusStutter, StutterModel

# stutter-calibration settings (only the measuring uses these; peeling's own knobs live in stutter.py)


def calibrate(single_source_path, stutter_out, amplification_out, config):
    """Calibrate both reference tables from one single-source table and write them out.
    Returns (n_stutter_loci, n_amplification_loci) so callers can report what was built."""
    # load the read-count histograms once and hand them to both calibrations
    histograms = _load_histograms(single_source_path)

    stutter = _calibrate_stutter(histograms, config)
    stutter.to_tsv(stutter_out)

    amplification = _calibrate_amplification(histograms)
    amplification.to_tsv(amplification_out)

    return len(stutter.ratios), len(amplification.shares)


def _calibrate_stutter(histograms, config):
    """Measure each locus's n-1/n+1 stutter ratios (and their spread) from the single-source
    histograms, and return a StutterModel. Only isolated clean alleles are used, so a neighbour's
    own stutter can't pollute the reading."""
    minus = defaultdict(list)
    plus = defaultdict(list)
    for (_barcode, locus), histogram in histograms.items():
        for allele in _isolated_alleles(histogram, config):
            parent = histogram[allele]
            if parent <= 0:
                continue  # can't take a ratio against an empty parent
            minus[locus].append(histogram.get(round(allele - 1.0, 1), 0.0) / parent)
            plus[locus].append(histogram.get(round(allele + 1.0, 1), 0.0) / parent)
    ratios = {}
    for locus in minus:
        if not minus[locus]:
            continue
        ratios[locus] = LocusStutter(
            sr_minus=fmean(minus[locus]),
            sr_plus=fmean(plus[locus]),
            sd_minus=pstdev(minus[locus]) if len(minus[locus]) > 1 else 0.0,
            sd_plus=pstdev(plus[locus]) if len(plus[locus]) > 1 else 0.0,
            n_obs=len(minus[locus]),
        )
    return StutterModel(ratios)


def _calibrate_amplification(histograms):
    """Measure each locus's expected share of a run's reads from the single-source histograms, as
    the interquartile mean across barcodes, and return an AmplificationBaseline."""
    per_locus = defaultdict(float)
    per_barcode = defaultdict(float)
    for (barcode, locus), histogram in histograms.items():
        reads = sum(histogram.values())
        per_locus[(barcode, locus)] += reads
        per_barcode[barcode] += reads
    shares = defaultdict(list)
    for (barcode, locus), reads in per_locus.items():
        if per_barcode[barcode] > 0:
            shares[locus].append(reads / per_barcode[barcode])
    return AmplificationBaseline(
        {locus: _interquartile_mean(values) for locus, values in shares.items() if values}
    )


def _interquartile_mean(values):
    # mean of the middle 50%: drop the low and high quartiles, average the rest. more robust to
    # an odd barcode than the plain mean, and uses more of the data than the median. falls back
    # to the plain mean when there are too few points to form quartiles.
    values = sorted(values)
    if len(values) < 4:
        return fmean(values)
    q1, q3 = quantiles(values, n=4)[0], quantiles(values, n=4)[2]
    trimmed = [v for v in values if q1 <= v <= q3]
    return fmean(trimmed) if trimmed else fmean(values)


def _load_histograms(path):
    """single-source table -> {(barcode, locus): {ce: reads}}, using RawCounts."""
    histograms = defaultdict(lambda: defaultdict(float))
    with open(path) as handle:
        col = {name: i for i, name in enumerate(handle.readline().rstrip("\n").split("\t"))}
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            try:
                ce = round(float(fields[col["CE_Number"]]), 1)
                reads = float(fields[col["RawCounts"]])
            except (ValueError, IndexError, KeyError):
                continue  # skip a row that is missing a column or has a bad number
            barcode = fields[col["Barcode"]]
            locus = fields[col["Locus"]]
            histograms[(barcode, locus)][ce] += reads
    return histograms


def _isolated_alleles(histogram, config):
    """Alleles whose stutter I can measure cleanly: a peak at least config.allele_fraction of the
    tallest, with no other allele within config.isolation repeats that would spill into its
    neighbours and spoil the ratio."""
    if not histogram:
        return []
    peak = max(histogram.values())
    alleles = [ce for ce, reads in histogram.items() if reads >= config.allele_fraction * peak]
    return [
        n for n in alleles if not any(a != n and abs(a - n) <= config.isolation for a in alleles)
    ]


def main():
    parser = argparse.ArgumentParser(
        prog="mixmastr-calibrate",
        description="build the stutter and amplification reference tables from single-source data",
    )
    parser.add_argument(
        "--single-source",
        default="assets/single_source/combined_summary_sup5.2.tsv",
        help="single-source read-count table (Barcode, Locus, CE_Number, RawCounts, ...)",
    )
    parser.add_argument("--stutter-out", default="config/stutter_ratios.tsv")
    parser.add_argument("--amplification-out", default="config/locus_amplification.tsv")
    parser.add_argument("--config", default="config/default.toml")
    args = parser.parse_args()

    source = Path(args.single_source)
    if not source.exists():
        print(f"single-source table not found: {source}", file=sys.stderr)
        sys.exit(1)

    try:
        config = Config.from_toml(args.config)
    except (ValueError, KeyError, OSError) as error:
        print(f"bad config file {args.config}: {error}", file=sys.stderr)
        sys.exit(1)

    n_stutter, n_amp = calibrate(source, args.stutter_out, args.amplification_out, config)
    print(f"stutter ratios for {n_stutter} loci -> {args.stutter_out}")
    print(f"amplification shares for {n_amp} loci -> {args.amplification_out}")


if __name__ == "__main__":
    main()
