"""score a genotype split by how likely the reads are, rather than by squared error.

the dosage fit works on shares, so it never sees a read count - multiply every count by 50 and
the profiles come out identical. here the same split is scored as a forward model:

  dose      each person holds phi (or 1 - phi) of the dna spread over their chromosome copies
  stutter   a molecule of allele a is seen at a with probability 1 - sr_minus - sr_plus and one
            repeat away otherwise, over the same block lattice the peel walks
  counts    the reads are a multinomial draw, so log L = sum of n * log p

nothing is subtracted first, so a small peak can be part stutter and part real allele instead of
having to be one or the other before the fit runs.

NOT IN USE YET - deconvolve.SCORER still says "sse". scored against truth on the three skewed
mixtures this ranks the true minor genotype first 90 times out of 120 against the sum of squares'
98, and adding background, an n-2 tail or a stutter rescale didn't close it. the sum of squares
only looks at eight peeled atoms so unmodelled junk can't reach it, while this is scored on
everything and gets dragged around by structure the model doesn't have (the D18S51 .2 ladder, for
one). it needs a real noise component before it can replace what's there.

concentration None is a plain multinomial, which is far too sure of itself at these depths; a
finite value gives the dirichlet-multinomial and lets the counts scatter.
"""

import math

from mixmastr import motif
from mixmastr.stutter import neighbours

# reads the model doesn't try to explain: alignment junk, locus artefacts, a contributor we
# aren't fitting. without it a single unexplained read makes a split infinitely unlikely.
BACKGROUND = 0.001


def _step(identity, direction):
    """The identities one repeat away, as (identity, weight) pairs.

    Stutter keeps its parent's haplotype and block pattern, so only the counts move.
    """
    snp, klass, allele, ce = identity
    blocks = motif.parse(allele)
    if not blocks:
        return [((snp, klass, allele, round(float(ce) + direction, 1)), 1.0)]
    out = []
    for moved, weight in neighbours(tuple(blocks), direction):
        out.append(((snp, klass, motif.allele(list(moved)), float(motif.repeats(moved))), weight))
    return out


def transfer(identity, stutter):
    """Where a molecule of this allele is actually seen: {identity: probability}, summing to 1."""
    # a badly calibrated locus can have the two ratios summing past 1, which would leave the
    # allele a negative chance of being seen as itself. scale them down together instead.
    leaving = stutter.sr_minus + stutter.sr_plus
    shrink = min(1.0, 0.99 / leaving) if leaving > 0.99 else 1.0
    minus, plus = stutter.sr_minus * shrink, stutter.sr_plus * shrink
    spread = {identity: 1.0 - minus - plus}
    for direction, ratio in ((-1, minus), (1, plus)):
        targets = _step(identity, direction)
        total = sum(weight for _key, weight in targets)
        if total <= 0:
            spread[identity] = spread.get(identity, 0.0) + ratio  # nowhere to go, it stays put
            continue
        for key, weight in targets:
            spread[key] = spread.get(key, 0.0) + ratio * weight / total
    return spread


class LocusModel:
    """The forward model for one locus, built once so every split reuses it.

    observed is {identity: reads} straight off molecules.tsv - raw, not peeled. candidates are the
    identities allowed to be real alleles.
    """

    def __init__(self, observed, candidates, stutter, background=BACKGROUND):
        self.identities = sorted(observed)
        self.counts = [observed[key] for key in self.identities]
        self.total = sum(self.counts)
        self.background = background
        index = {key: i for i, key in enumerate(self.identities)}
        # column per candidate: where its molecules land. anything landing outside what we
        # observed is dropped and the column renormalised, since we can only score what we saw.
        self.columns = []
        for candidate in candidates:
            column = [0.0] * len(self.identities)
            spread = transfer(candidate, stutter) if stutter else {candidate: 1.0}
            for key, probability in spread.items():
                if key in index:
                    column[index[key]] += probability
            mass = sum(column)
            self.columns.append([v / mass for v in column] if mass > 0 else column)

    def expected(self, doses):
        """Predicted proportion at each observed identity, given a dose per candidate."""
        predicted = [0.0] * len(self.identities)
        for dose, column in zip(doses, self.columns, strict=True):
            if dose:
                for i, probability in enumerate(column):
                    predicted[i] += dose * probability
        # spread the background evenly over everything we saw, so no identity is impossible
        floor = self.background / len(self.identities)
        return [(1.0 - self.background) * p + floor for p in predicted]

    def loglik(self, doses, concentration=None):
        """log P(counts | doses). Multinomial, or dirichlet-multinomial when concentration is set."""
        predicted = self.expected(doses)
        if concentration is None:
            return sum(n * math.log(p) for n, p in zip(self.counts, predicted, strict=True) if n)
        # dirichlet-multinomial: the counts are allowed to scatter more than a multinomial would
        alpha = [concentration * p for p in predicted]
        total_alpha = sum(alpha)
        out = math.lgamma(total_alpha) - math.lgamma(total_alpha + self.total)
        for n, a in zip(self.counts, alpha, strict=True):
            out += math.lgamma(a + n) - math.lgamma(a)
        return out
