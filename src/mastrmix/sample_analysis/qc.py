"""contributor count, sex, and mixture ratio for one sample."""

import math
import os
import random
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations_with_replacement
from pathlib import Path
from statistics import median, quantiles

import pysam

from mastrmix import loci
from mastrmix.sample_analysis.peaks import call_alleles

# amelogenin amplicon, X vs Y homolog - the read counts give us the sex dosage. these are the
# hg38 windows and they are only the fallback: load_amelogenin reads them from an asset so a
# different genome build does not need a code change.
AMELX = ("chrX", 11_296_000, 11_297_500)
AMELY = ("chrY", 6_869_000, 6_870_500)


def load_amelogenin(path):
    """(x window, y window) from a 4-column bed naming AMELX and AMELY."""
    windows = {}
    for line in Path(path).read_text().splitlines():
        fields = line.split("\t")
        if line.startswith("#") or len(fields) < 4:
            continue
        windows[fields[3].upper()] = (fields[0], int(fields[1]), int(fields[2]))
    missing = {"AMELX", "AMELY"} - set(windows)
    if missing:
        raise RuntimeError(f"{path}: no window for {sorted(missing)}")
    return windows["AMELX"], windows["AMELY"]


# how much the misfit has to move across the phi grid before the fit is believed. below this the
# surface is flat and the loci simply do not discriminate.
FLAT = 1e-9

# how qc picks phi for a two-person mix, config.ratio_priority:
#   "Y"           - the haploid Y ratio when it applies (two men, no female), else the depth fit
#   "informative" - the flank-SNP (autosomal informative) ratio first, else the depth fit; Y is not run
# the flank-SNP ratio is biased by zygosity and ONT SNP error, so "Y" is the default; switch to
# "informative" to lead with the molecule-method signal instead.


@dataclass
class SampleQC:
    n_contributors: int
    n_males: int
    n_females: int
    phi: float | None  # major share, None when there's no ratio to give
    ci: tuple  # how much phi moved across loci. the flank-SNP ratio has none and repeats its point
    ratio_source: str  # Y / informative / autosomal / balanced / single-source / unsupported / none
    y_ratio: float | None
    informative_ratio: float | None
    depth_ratio: float | None


class AmplificationBaseline:
    """Expected per-locus share of a run's reads, calibrated once from the single-source samples
    by calibrate.py.

    Amplification is not uniform across loci: some markers reproducibly take a much smaller share
    than others. So a locus that failed to amplify is caught by comparing its share in this run
    against its own calibrated share, not against the other loci.
    """

    def __init__(self, shares):
        self.shares = shares  # {locus: expected share of a run's total reads}

    @classmethod
    def from_tsv(cls, path):
        shares = {}
        with open(path) as handle:
            if not handle.readline():
                return cls({})  # an empty file, which next() would have turned into StopIteration
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 2:
                    continue
                try:
                    shares[fields[0]] = float(fields[1])
                except ValueError:
                    continue
        return cls(shares)

    def to_tsv(self, path):
        with open(path, "w") as out:
            out.write("locus\texpected_share\n")
            for locus in sorted(self.shares):
                out.write(f"{locus}\t{self.shares[locus]:.6f}\n")

    def dropouts(self, sample, min_fraction):
        """Loci that came in below min_fraction of their own expected share - the amplification
        failed for them, so they shouldn't be called.

        The denominator counts only loci the baseline knows, because that is the set the expected
        shares were measured over. Dividing by every locus in the sample compared a share taken
        over one set against a baseline taken over another, and the mismatch scaled with how many
        extra loci the run happened to carry.
        """
        total = sum(depth for locus, depth in sample.depth.items() if locus in self.shares)
        if total <= 0:
            return set()
        failed = set()
        for locus, depth in sample.depth.items():
            expected = self.shares.get(locus)
            if expected is not None and depth / total < min_fraction * expected:
                failed.add(locus)
        return failed


def qc(sample, model, config, amelogenin=None):
    # how many real alleles the best-resolved locus of each type shows (peeled, noise-guarded)
    autosomal_alleles = _count(sample, model, loci.is_autosomal, config.noise, config)
    n_males = _count(sample, model, loci.is_y, config.ratio_floor, config)

    # two diploid people show at most four alleles at a locus, so people = ceil(alleles / 2); more
    # than four means more than two contributors, which we can't split (caught as unsupported below)
    n_contributors = max(math.ceil(autosomal_alleles / 2), n_males)

    # sex: two distinct Y alleles are two men, so there's no room for a female; only when the Y
    # can't prove a second male (<= 1 Y allele) does amelogenin get to speak. it speaks both
    # ways: a share under the cutoff flags a woman, and a male-saturated share assigns the
    # unexplained contributor as male - two men on one paternal line share their whole Y
    # haplotype, and the old female default called them a man and a woman. with no dosage at
    # all the surplus still defaults female.
    female = all_male = False
    if n_males < 2 and amelogenin and sum(amelogenin):
        female = _male_fraction(amelogenin) < config.female_cutoff
        all_male = not female
    if all_male:
        n_males, n_females = max(n_contributors, n_males), 0
    else:
        n_females = max(n_contributors - n_males, 1 if female else 0)
    # a female amelogenin can flag one that the allele counts did not imply, and then the three
    # numbers contradict each other: 1 contributor, 1 male, 1 female went into the manifest and
    # the run was called single-source. nobody is fewer people than the people counted.
    n_contributors = max(n_contributors, n_males + n_females)

    # a ratio only means something for two people - one is a single source, three+ we can't split
    y = inf = depth = phi = None
    y_ci, y_n = (0.0, 0.0), 0
    ci = (0.0, 0.0)
    source = "single-source" if n_contributors == 1 else "unsupported"
    if n_contributors == 2:
        inf = _informative_ratio(sample, model, config)
        depth = _autosomal_depth_ratio(sample, model, config)
        # the Y ratio only runs for two men with no female, and only when Y leads
        if config.ratio_priority == "Y" and n_males == 2 and n_females == 0:
            y, y_ci, y_n = _y_ratio(sample, model, config)

        if config.ratio_priority == "informative" and inf is not None:
            phi, ci, source = inf, (inf, inf), "informative"  # no interval: a median of shares
        elif y is not None and y_n >= config.min_y_loci:
            phi, ci, source = y, y_ci, "Y"
        elif depth is not None:
            phi, ci, source = depth, _depth_interval(sample, model, config, depth), "autosomal"
        else:
            source = "none"
        # near 1:1 the Y ratio runs high (we always take the taller peak as the major), so use
        # the depth fit there and just flag it as balanced. only when the depth fit actually said
        # something - relabelling on a fit that carries no information turned a skewed mixture
        # into a 50/50 split.
        if phi is not None and depth is not None and abs(phi - 0.5) < config.balanced:
            phi, ci, source = depth, _depth_interval(sample, model, config, depth), "balanced"

    return SampleQC(n_contributors, n_males, n_females, phi, ci, source, y, inf, depth)


def _count(sample, model, keep, floor, config):
    # biggest peeled-chromosome count seen at min_loci_agree+ loci, so one noisy locus can't
    # push the number up by itself
    seen = Counter()
    for locus in sample.molecules:
        if keep(locus):
            seen[len(call_alleles(sample, locus, model, floor))] += 1
    good = [n for n, count in seen.items() if count >= config.min_loci_agree]
    if good:
        return max(good)
    # nothing reached the agreement floor. falling back to max(seen) let one locus set the count
    # on its own, which is the thing the floor is there to stop, so take the most common count
    # instead and let it be wrong quietly rather than wrong loudly.
    return seen.most_common(1)[0][0] if seen else 0


def _y_ratio(sample, model, config):
    # Y is haploid, so a locus with two peaks is two men who differ there. take the taller
    # peak's share, drop outliers with the IQR fence, weight by depth.
    shares = []
    for locus in sample.molecules:
        if not loci.is_y(locus):
            continue
        peaks = call_alleles(sample, locus, model, config.ratio_floor)
        if len(peaks) == 2:
            tall, short = sorted(peaks, key=lambda a: -a.reads)
            shares.append((tall.reads / (tall.reads + short.reads), sample.depth[locus]))
    if not shares:
        return None, (0.0, 0.0), 0
    values = sorted(s for s, _ in shares)
    if len(values) >= 4:
        q1, q3 = quantiles(values, n=4)[0], quantiles(values, n=4)[2]
        iqr = q3 - q1
        shares = [(s, d) for s, d in shares if q1 - 1.5 * iqr <= s <= q3 + 1.5 * iqr]
    kept = [s for s, _ in shares]
    weights = [d for _s, d in shares]
    total = sum(weights)
    phi = sum(s * d for s, d in shares) / total
    # the interval has to be built the way phi was. it used the population sd over the loci,
    # unweighted, against a mean that is depth-weighted: two different quantities. the weighted
    # sample variance with an effective sample size makes both express the same thing, which is
    # how much this varies from locus to locus.
    margin = 0.0
    if len(kept) > 1:
        effective = total**2 / sum(d * d for d in weights)
        spread = sum(d * (s - phi) ** 2 for s, d in shares) / total
        margin = 1.96 * (spread * effective / max(effective - 1, 1)) ** 0.5 / effective**0.5
    return phi, (phi - margin, phi + margin), len(kept)


def _informative_ratio(sample, model, config):
    # the flank-SNP ratio: split a shared allele by its flank SNP and take the leading share.
    # biased by zygosity and ONT SNP errors, so it's a cross-check by default.
    shares = []
    for locus in sample.molecules:
        if loci.is_y(locus) or not sample.is_informative(locus):
            continue
        depth = sample.depth[locus]
        by_allele = defaultdict(lambda: defaultdict(float))
        for (snp, _klass, allele, ce), reads in model.resolve(
            sample.molecules[locus], locus
        ).items():
            if loci.concrete(snp):
                by_allele[(allele, ce)][snp] += reads
        for snp_reads in by_allele.values():
            if sum(snp_reads.values()) < config.noise * depth:
                continue
            top = sorted(snp_reads.values(), reverse=True)
            if len(top) >= 2 and top[1] >= config.anchor * depth:
                shares.append(top[0] / (top[0] + top[1]))
    # a median of one is that one observation, and with ratio_priority "informative" it would set
    # phi for the whole sample. two is the least that can disagree, so it is the floor. not a
    # config knob: there is nothing to tune between "one" and "more than one".
    if len(shares) < 2:
        return None
    return median(shares)


GRID = [0.50 + 0.005 * i for i in range(101)]


def _locus_misfits(sample, model, config):
    """One misfit curve over the phi grid per fitted locus.

    Each locus's curve is independent of the others, so the fit is the argmin of their sum, and
    the interval can resample the curves with multiplicity instead of refitting from scratch.
    """
    curves = []
    for locus in sample.molecules:
        if not loci.is_autosomal(locus):
            continue
        pooled = defaultdict(float)
        for a in call_alleles(sample, locus, model, config.noise):
            pooled[a.ce] += a.reads
        if len(pooled) < 2:
            continue
        alleles = sorted(pooled)
        depth = sum(pooled.values())
        obs = {a: pooled[a] / depth for a in pooled}
        curve = []
        for phi in GRID:
            best = None
            for g1 in combinations_with_replacement(alleles, 2):
                for g2 in combinations_with_replacement(alleles, 2):
                    err = sum(
                        (obs[a] - phi * g1.count(a) / 2 - (1 - phi) * g2.count(a) / 2) ** 2
                        for a in pooled
                    )
                    if best is None or err < best:
                        best = err
            curve.append(best)
        curves.append(curve)
    return curves


def _phi_from_curves(curves, weights=None):
    if not curves:
        return None
    weights = weights or [1] * len(curves)
    scores = [
        sum(w * curve[i] for w, curve in zip(weights, curves, strict=True))
        for i in range(len(GRID))
    ]
    # a flat surface means the loci here cannot tell one ratio from another: every genotype pair
    # the search allows fits every phi equally well. min() would still return the first grid point
    # and hand back 0.5, which reads as "balanced" when it means "no information", and a genuinely
    # skewed mixture then gets split down the middle. say nothing instead.
    if max(scores) - min(scores) < FLAT:
        return None
    return GRID[scores.index(min(scores))]


def _autosomal_depth_ratio(sample, model, config):
    # fallback for when Y can't do it (a female in the mix, or the men share too many alleles).
    # grid-search phi and let each locus pick its best pair of genotypes. unlike the SNP split
    # this handles homozygotes, since a homozygote is one allele at phi, not two at phi/2.
    return _phi_from_curves(_locus_misfits(sample, model, config))


BOOTSTRAP_DRAWS = 200


def _depth_interval(sample, model, config, point):
    """A percentile interval for the autosomal fit, by resampling the loci it was fitted on.

    The fit is a grid search over a misfit sum, not a likelihood, so there is no threshold to read
    an interval off the surface. Resampling the loci says the same thing the Y interval says -
    how much the estimate moves when the loci change - without assuming a distribution. A draw
    picks loci with replacement, and a locus drawn twice counts twice: the misfit curves are
    summed under the draw's multiplicities, so a draw is a true resample and not a subset.
    Reported as (point, point) when there is nothing to resample.
    """
    curves = _locus_misfits(sample, model, config)
    if len(curves) < 3:
        return (point, point)
    seeded = random.Random(0)  # fixed, so a rerun of the same sample gives the same interval
    draws = []
    for _ in range(BOOTSTRAP_DRAWS):
        counts = Counter(seeded.choices(range(len(curves)), k=len(curves)))
        value = _phi_from_curves([curves[i] for i in counts], list(counts.values()))
        if value is not None:
            draws.append(value)
    if len(draws) < 20:
        return (point, point)
    draws.sort()
    low = draws[int(0.025 * (len(draws) - 1))]
    high = draws[int(0.975 * (len(draws) - 1))]
    return (low, high)


def _male_fraction(amelogenin):
    # each male gives 1 X + 1 Y, each female 2 X + 0 Y, so X:Y = (2 - m):m  ->  m = 2Y / (X + Y)
    x, y = amelogenin
    return 2 * y / (x + y)


def amelogenin_counts(bam_path, min_mapq, windows=(AMELX, AMELY)):
    # count reads on the amelogenin X and Y amplicons in the genome bam. the X:Y dosage is what
    # tells us the sex makeup (each man is 1X + 1Y, each woman 2X + 0Y).
    if not os.path.exists(bam_path):
        raise RuntimeError(f"bam not found: {bam_path}")

    with pysam.AlignmentFile(bam_path, "rb") as bam:
        if not bam.has_index():
            # fetch() needs a .bai index; say so plainly instead of letting pysam throw
            raise RuntimeError(f"bam has no index; run: samtools index {bam_path}")
        counts = []
        for chrom, start, end in windows:
            if chrom not in bam.references:
                # counting a missing contig as zero made every sample look female: with no chrY
                # the Y count is 0, the male fraction is 0, and the female flag fires on a man
                raise RuntimeError(
                    f"{bam_path} has no {chrom} contig, so the sex dosage cannot be read"
                )
            n = 0
            for read in bam.fetch(chrom, start, end):
                if read.is_secondary or read.is_supplementary:
                    continue
                if read.mapping_quality >= min_mapq:
                    n += 1
            counts.append(n)
    return tuple(counts)


def qc_from_bam(sample, model, config, bam_path, amelogenin_bed=None):
    # read the amelogenin sex dosage off the bam. if the bed or the bam lets us down (missing
    # file, no AMELX row, a coordinate that is not a number) losing the whole run over it would
    # be worse, so we warn and carry on without the sex check - qc() already copes with
    # amelogenin=None.
    try:
        windows = load_amelogenin(amelogenin_bed) if amelogenin_bed else (AMELX, AMELY)
        amelogenin = amelogenin_counts(bam_path, config.amel_min_mapq, windows)
    except (RuntimeError, OSError, ValueError) as error:
        print(f"warning: could not read the amelogenin dosage: {error}", file=sys.stderr)
        print("  carrying on without the sex check", file=sys.stderr)
        amelogenin = None
    return qc(sample, model, config, amelogenin=amelogenin)
