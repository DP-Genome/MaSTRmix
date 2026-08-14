"""Build the per-locus reference tables (stutter + amplification) from the single-source data.

This is a one-off step you run BEFORE the pipeline, not per sample. The single-source barcodes -
each a known single contributor - are where the two per-locus tables get measured, the ones the pipeline cannot
guess: how big each locus's PCR stutter is, and what share of a run's reads each locus normally
carries. Neither changes from one mixture to the next, so calibration lives here, on its own, and
the pipeline only ever loads what this writes.

    python -m mastrmix.sample_analysis.calibrate --single-source assets/single_source/combined_summary_sup5.2.tsv

Writes config/stutter_ratios.tsv and config/locus_amplification.tsv (override with the --*-out flags).
The model objects themselves live in stutter.py and qc.py: calibration is measured here, and
those files load and apply it.
"""

import argparse
import sys
from collections import defaultdict
from pathlib import Path
from statistics import fmean, median, quantiles, stdev

from mastrmix import loci
from mastrmix.io import load_truth
from mastrmix.sample_analysis.qc import AmplificationBaseline
from mastrmix.sample_analysis.stutter import LocusStutter, StutterModel

# the combined file is the pipeline's; calibration wants one profile per known sample. excluded
# by filename and nothing else: renamed, it loads as a duplicate of one person's profile, ties
# all of that person's barcodes in the rival test, and silently costs them.
COMBINED = "truth_profiles.tsv"

# a peak has to clear both of these to count as an allele when matching a barcode to a profile
PEAK_FRACTION = 0.25
MIN_PEAK_READS = 30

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
    Returns (n_stutter_loci, n_amplification_loci, barcode map). The mapping is inferred rather
    than declared, so main prints it.

    `samples` restricts which reference profiles are used. Left alone it uses every profile in the
    truth dir. Naming a subset holds the others out of both tables; _calibrate_amplification
    says why they move together.
    """
    # load the read-count histograms once and hand them to both calibrations
    histograms = _load_histograms(single_source_path)
    profiles = _load_profiles(truth_dir, samples)
    barcodes = _match_barcodes(histograms, profiles)

    if not barcodes:
        raise RuntimeError(
            f"no barcode in {single_source_path} matched any profile in {truth_dir}; "
            "the tables would be empty"
        )
    stutter = _calibrate_stutter(histograms, profiles, barcodes, min_gap)
    stutter.to_tsv(stutter_out)

    amplification = _calibrate_amplification(histograms, barcodes)
    amplification.to_tsv(amplification_out)

    return len(stutter.ratios), len(amplification.shares), barcodes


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
        if sample is None or loci.is_excluded(locus):
            continue
        genotype = profiles[sample].get(locus.upper())
        if not genotype:
            continue
        parents = _parents(genotype, locus, min_gap)
        for parent_ce in parents:
            parent = histogram.get(parent_ce, 0.0)
            if parent <= 0:
                continue  # can't take a ratio against an empty parent
            back, forward = _clean_directions(parent_ce, parents)
            if back:
                minus[locus].append(histogram.get(round(parent_ce - 1.0, 1), 0.0) / parent)
            if forward:
                plus[locus].append(histogram.get(round(parent_ce + 1.0, 1), 0.0) / parent)
    return {locus: (minus[locus], plus[locus]) for locus in set(minus) | set(plus)}


def _clean_directions(parent_ce, parents):
    """(measure n-1, measure n+1) for this parent, given the other allele at the locus.

    Two alleles exactly two repeats apart share a bin: the upper one's n-1 and the lower one's n+1
    are the same peak, so whichever direction is read there gets both alleles' stutter and comes
    out about twice its true size. It is only that one bin, so rather than throw the pair away
    (which loses D19S433 and D3S1358 outright) each allele gives up the direction that points at
    the other and keeps the one that nothing else lands in.
    """
    for other in parents:
        # rounded like every bin lookup here: 33.2 - 31.2 is 2.0000000000000036 in floats, and
        # exact equality read that real D21S11 pair as "not two apart"
        if round(abs(other - parent_ce), 1) == 2.0:
            return (other > parent_ce, other < parent_ce)
    return (True, True)


def _calibrate_stutter(histograms, profiles, barcodes, min_gap):
    """Each locus measured on its own observations and nothing else."""
    seen = observations(histograms, profiles, barcodes, min_gap)
    floor_minus = _pooled(seen, 0)
    floor_plus = _pooled(seen, 1)

    ratios = {}
    for locus, (minus, plus) in seen.items():
        if not minus and not plus:
            continue
        sr_minus, sd_minus = _rate(minus, *floor_minus)
        sr_plus, sd_plus = _rate(plus, *floor_plus)
        ratios[locus] = LocusStutter(
            sr_minus=sr_minus,
            sr_plus=sr_plus,
            sd_minus=sd_minus,
            sd_plus=sd_plus,
            n_obs=len(minus) + len(plus),
        )
    return StutterModel(ratios, band=None)  # write-only: this model is serialized, never peels


def _rate(fractions, floor, spread):
    """The measured (ratio, sd), or the pooled pair when this locus never saw that direction.

    A locus whose observations are every one of them zero is not a locus with no stutter, it is a
    locus whose bin is missing from the table - DYS393 has nine such observations. Writing 0.0
    there is an assertion of certainty: the peel's band becomes 0, nothing in that direction is
    ever explained, and the first stutter read is promoted to a real allele. At a single-source
    homozygote that invents a second allele, and on a Y locus it inflates the male count.

    The spread borrows with the ratio, for the same reason: the sd of those all-zero observations
    is 0.0, and a borrowed mean applied with zero width is the same assertion of certainty one
    field over - the peel's band collapses and a peak one read above the borrowed expectation
    is promoted.
    """
    if fractions and any(fractions):
        return fmean(fractions), stdev(fractions) if len(fractions) > 1 else 0.0
    return floor, spread


def _pooled(seen, direction):
    # (median rate, median sd) over the loci that did measure this direction, so a locus with a
    # hole in its data borrows a plausible number, with a plausible width, instead of claiming
    # a certain zero
    rates = [fmean(pair[direction]) for pair in seen.values() if any(pair[direction])]
    spreads = [
        stdev(pair[direction])
        for pair in seen.values()
        if any(pair[direction]) and len(pair[direction]) > 1
    ]
    return (median(rates) if rates else 0.0, median(spreads) if spreads else 0.0)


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
    return [a, b] if round(abs(a - b), 1) >= min_gap else []


def _calibrate_amplification(histograms, barcodes=None):
    """Measure each locus's expected share of a run's reads from the single-source histograms, as
    the interquartile mean across barcodes, and return an AmplificationBaseline.

    `barcodes` limits it to the ones that matched a profile being calibrated on. It has to follow
    the same restriction the stutter does: holding a person out of the stutter while still reading
    their libraries here would leave the calibration partly measured on the people being scored.

    An excluded locus is left out of the denominator as well as the rows. classify drops it before
    the pipeline ever counts depth, so counting its reads here made every share smaller than the
    one the pipeline computes from the same run.
    """
    per_locus = defaultdict(float)
    per_barcode = defaultdict(float)
    for (barcode, locus), histogram in histograms.items():
        if barcodes is not None and barcode not in barcodes:
            continue
        if loci.is_excluded(locus):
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
    dropping a profile here drops that person's barcodes from the calibration too.
    """
    wanted = set(samples) if samples else None
    profiles = {}
    for path in sorted(Path(truth_dir).glob("*.tsv")):
        if path.name == COMBINED or (wanted is not None and path.stem not in wanted):
            continue
        loaded = load_truth(path)
        # a per-sample profile is two alleles per locus. the combined table is many columns wide
        # and load_truth reads only the first two, so it would come back looking like a person
        # under any other filename.
        if loaded:
            profiles[path.stem] = loaded
    missing = sorted(wanted - set(profiles)) if wanted else []
    if missing:
        raise ValueError(f"no truth profile in {truth_dir} for {missing}")
    return profiles


def _match_barcodes(histograms, profiles):
    """{barcode: sample} by asking which profile each barcode's autosomal calls agree with.

    Inferred rather than declared so a new barcode does not need a mapping file kept in step.
    main prints what it worked out, and a barcode that matches nothing is left out.
    """
    if not profiles:
        raise RuntimeError("no reference profiles to match barcodes against")
    matched = {}
    for barcode in sorted({b for b, _locus in histograms}):
        scores = dict.fromkeys(profiles, 0)
        scored = dict.fromkeys(profiles, 0)
        for (this, locus), histogram in histograms.items():
            if this != barcode or not loci.is_autosomal(locus) or loci.is_excluded(locus):
                continue
            called = _top_alleles(histogram)
            for sample, profile in profiles.items():
                if not profile.get(locus.upper()):
                    continue  # this profile says nothing here, so it cannot agree or disagree
                scored[sample] += 1
                if profile[locus.upper()] == called:
                    scores[sample] += 1
        best = max(scores, key=scores.get)
        rivals = [scores[s] for s in scores if s != best]
        # how many autosomal, non-excluded loci this barcode produced - the loci the scoring
        # loop walks. the profile has to cover a decent share of them, or a profile naming one
        # locus matches on one agreement. relative rather than an absolute count, so nothing
        # here assumes how big a panel is.
        available = len(
            {
                locus
                for (b, locus) in histograms
                if b == barcode and loci.is_autosomal(locus) and not loci.is_excluded(locus)
            }
        )
        # judged on the loci both cover, not on the whole panel: counting every panel locus meant
        # a profile missing a fifth of it could never clear the bar, and both tables came out
        # empty. the coverage and rival tests stop a thin profile matching on one lucky locus.
        covers = scored[best] >= 0.5 * available
        agrees = scored[best] and scores[best] >= 0.8 * scored[best]
        if covers and agrees and (not rivals or scores[best] > max(rivals)):
            matched[barcode] = best
    return matched


def _top_alleles(histogram):
    """The two tallest peaks, written the way a profile writes them.

    A fraction alone decides this on very little: across the shipped barcodes the lowest second
    peak kept is 0.268 of the tallest and the highest rejected is 0.248, so the rule sits inside
    a 0.02 band and a slightly different sample moves loci across it. A peak also has to have
    reads behind it, which is what stops a thin locus turning a handful of stutter reads into a
    second allele and a homozygote into a heterozygote.
    """
    if not histogram:
        return []
    peak = max(histogram.values())
    keep = sorted(
        (
            ce
            for ce, reads in histogram.items()
            if reads >= PEAK_FRACTION * peak and reads >= MIN_PEAK_READS
        ),
        key=lambda ce: -histogram[ce],
    )[:2]
    return sorted(keep) * 2 if len(keep) == 1 else sorted(keep)


def _load_histograms(path):
    """single-source table -> {(barcode, locus): {ce: reads}}, using RawCounts."""
    histograms = defaultdict(lambda: defaultdict(float))
    with open(path) as handle:
        col = {name: i for i, name in enumerate(handle.readline().rstrip("\n").split("\t"))}
        needed = ["Barcode", "Locus", "CE_Number", "RawCounts"]
        missing = [name for name in needed if name not in col]
        if missing:
            # the per-row try used to swallow the KeyError, so a table with different headers
            # calibrated on nothing and the run reported success with two empty files
            raise RuntimeError(f"{path}: no column named {missing}, found {sorted(col)}")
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
        prog="mastrmix-calibrate",
        description="build the stutter and amplification reference tables from single-source data",
    )
    parser.add_argument(
        "--single-source",
        required=True,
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
    for target in (args.stutter_out, args.amplification_out):
        Path(target).parent.mkdir(parents=True, exist_ok=True)
    n_stutter, n_amp, barcodes = calibrate(
        source, args.stutter_out, args.amplification_out, args.truth, args.min_gap, samples
    )
    if samples:
        print(f"calibrated on {', '.join(samples)} only")
    for barcode, sample in sorted(barcodes.items()):
        print(f"  {barcode} -> {sample}")
    print(f"stutter ratios for {n_stutter} loci -> {args.stutter_out}")
    print(f"amplification shares for {n_amp} loci -> {args.amplification_out}")


if __name__ == "__main__":
    main()
