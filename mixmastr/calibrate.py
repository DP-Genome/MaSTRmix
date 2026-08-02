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
from statistics import fmean, quantiles, stdev

from mixmastr import loci
from mixmastr.io import load_truth
from mixmastr.qc import AmplificationBaseline
from mixmastr.stutter import LocusStutter, StutterModel

# the combined file is the pipeline's; calibration wants one profile per known sample
COMBINED = "truth_profiles.tsv"

# two heterozygous alleles closer than this are each sitting in the other's stutter, so neither
# can be measured against. a calibration setting, not a pipeline one - the pipeline never reads it.
MIN_GAP = 2


def calibrate(
    single_source_path,
    stutter_out,
    amplification_out,
    truth_dir="assets/truth",
    min_gap=MIN_GAP,
    samples=None,
):
    """Calibrate both reference tables from one single-source table and write them out.
    Returns (n_stutter_loci, n_amplification_loci) so callers can report what was built.

    `samples` restricts which reference profiles are used. Left alone it uses every profile in the
    truth dir. Naming a subset is how you calibrate on people who are not in the mixture you then
    score, which is the only way to find out whether the numbers transfer.
    """
    # load the read-count histograms once and hand them to both calibrations
    histograms = _load_histograms(single_source_path)
    profiles = _load_profiles(truth_dir, samples)
    barcodes = _match_barcodes(histograms, profiles)

    stutter = _calibrate_stutter(histograms, profiles, barcodes, min_gap)
    stutter.to_tsv(stutter_out)

    amplification = _calibrate_amplification(histograms, barcodes)
    amplification.to_tsv(amplification_out)

    return len(stutter.ratios), len(amplification.shares)


def observations(histograms, profiles, barcodes, min_gap=MIN_GAP):
    """{locus: (n-1 fractions, n+1 fractions)} measured against known alleles.

    These are known samples, so the allele a peak belongs to is looked up rather than guessed.
    Guessing it from peak heights is what broke DYS481: its stutter runs near 0.45 of the parent,
    so the n-1 peak read as a second allele, the pair looked un-isolated and was thrown out. Six
    of nine barcodes went, and they were the six with the highest ratios, which left a ratio that
    was too low, a spread that was too tight, and an n that was too small - all from one cause.
    """
    minus = defaultdict(list)
    plus = defaultdict(list)
    for (barcode, locus), histogram in histograms.items():
        sample = barcodes.get(barcode)
        if sample is None or locus in loci.EXCLUDE:
            continue
        genotype = profiles[sample].get(locus.upper())
        if not genotype:
            continue
        for parent_ce in _parents(genotype, locus, min_gap):
            parent = histogram.get(parent_ce, 0.0)
            if parent <= 0:
                continue  # can't take a ratio against an empty parent
            minus[locus].append(histogram.get(round(parent_ce - 1.0, 1), 0.0) / parent)
            plus[locus].append(histogram.get(round(parent_ce + 1.0, 1), 0.0) / parent)
    return {locus: (minus[locus], plus[locus]) for locus in minus}


def _calibrate_stutter(histograms, profiles, barcodes, min_gap):
    """Each locus measured on its own observations and nothing else."""
    ratios = {}
    for locus, (minus, plus) in observations(histograms, profiles, barcodes, min_gap).items():
        if not minus:
            continue
        ratios[locus] = LocusStutter(
            sr_minus=fmean(minus),
            sr_plus=fmean(plus),
            sd_minus=stdev(minus) if len(minus) > 1 else 0.0,
            sd_plus=stdev(plus) if len(plus) > 1 else 0.0,
            n_obs=len(minus),
        )
    return StutterModel(ratios)


def _parents(genotype, locus, min_gap):
    """The alleles at this locus whose stutter can be read off cleanly.

    A man carries one Y, so whatever else is at a Y locus is stutter and the allele is usable on
    its own. On an autosome a homozygote gives one clean parent and a heterozygote gives two, but
    only when the two sit far enough apart that neither is standing in the other's stutter.
    """
    a, b = genotype
    if loci.is_y(locus):
        return [a]
    if a == b:
        return [a]
    return [a, b] if abs(a - b) >= min_gap else []


def _calibrate_amplification(histograms, barcodes=None):
    """Measure each locus's expected share of a run's reads from the single-source histograms, as
    the interquartile mean across barcodes, and return an AmplificationBaseline.

    `barcodes` limits it to the ones that matched a profile being calibrated on. It has to follow
    the same restriction the stutter does: holding a person out of the stutter while still reading
    their libraries here would leave the calibration partly measured on the people being scored.
    """
    per_locus = defaultdict(float)
    per_barcode = defaultdict(float)
    for (barcode, locus), histogram in histograms.items():
        if barcodes is not None and barcode not in barcodes:
            continue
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


def _load_profiles(truth_dir, samples=None):
    """{sample: {LOCUS: [a1, a2]}} for every per-sample profile beside the combined one.

    `samples` keeps only the named ones. A barcode is matched to a profile by agreement, so
    dropping a profile here drops that person's barcodes from the calibration too - naming a
    subset is all it takes to hold the rest out.
    """
    wanted = set(samples) if samples else None
    profiles = {
        path.stem: load_truth(path)
        for path in sorted(Path(truth_dir).glob("*.tsv"))
        if path.name != COMBINED and (wanted is None or path.stem in wanted)
    }
    missing = sorted(wanted - set(profiles)) if wanted else []
    if missing:
        raise ValueError(f"no truth profile in {truth_dir} for {missing}")
    return profiles


def _match_barcodes(histograms, profiles):
    """{barcode: sample} by asking which profile each barcode's autosomal calls agree with.

    Inferred rather than declared so a new barcode doesn't need a mapping file kept in step, but
    it is reported, and a barcode that matches nothing is left out of the stutter calibration.
    """
    matched = {}
    for barcode in sorted({b for b, _locus in histograms}):
        scores = dict.fromkeys(profiles, 0)
        for (this, locus), histogram in histograms.items():
            if this != barcode or not loci.is_autosomal(locus) or locus in loci.EXCLUDE:
                continue
            called = _top_alleles(histogram)
            for sample, profile in profiles.items():
                if profile.get(locus.upper()) == called:
                    scores[sample] += 1
        best = max(scores, key=scores.get)
        # a real match agrees nearly everywhere; chance agreement is a couple of loci
        if scores[best] >= 0.8 * sum(
            1 for (b, locus) in histograms if b == barcode and loci.is_autosomal(locus)
        ):
            matched[barcode] = best
    return matched


def _top_alleles(histogram):
    # the two tallest peaks well clear of stutter, written the way a profile writes them
    if not histogram:
        return []
    peak = max(histogram.values())
    keep = sorted(
        (ce for ce, reads in histogram.items() if reads >= 0.25 * peak),
        key=lambda ce: -histogram[ce],
    )[:2]
    return sorted(keep) * 2 if len(keep) == 1 else sorted(keep)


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
    parser.add_argument("--truth", default="assets/truth", help="dir of per-sample truth profiles")
    parser.add_argument(
        "--min-gap",
        type=int,
        default=MIN_GAP,
        help="min repeats between two heterozygous alleles to measure either",
    )
    parser.add_argument(
        "--samples",
        help="comma-separated reference samples to calibrate on; default is all of them. "
        "name a subset to hold the others out",
    )
    args = parser.parse_args()

    source = Path(args.single_source)
    if not source.exists():
        print(f"single-source table not found: {source}", file=sys.stderr)
        sys.exit(1)

    samples = [s.strip() for s in args.samples.split(",")] if args.samples else None
    n_stutter, n_amp = calibrate(
        source, args.stutter_out, args.amplification_out, args.truth, args.min_gap, samples
    )
    if samples:
        print(f"calibrated on {', '.join(samples)} only")
    print(f"stutter ratios for {n_stutter} loci -> {args.stutter_out}")
    print(f"amplification shares for {n_amp} loci -> {args.amplification_out}")


if __name__ == "__main__":
    main()
