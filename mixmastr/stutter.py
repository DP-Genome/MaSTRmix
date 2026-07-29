"""Per-locus stutter model: load the calibrated ratios, then peel stutter back into its parent
allele before anything downstream sees the peaks.
"""

from collections import defaultdict
from dataclasses import dataclass

# how many stutter standard deviations above the expected level a small peak has to be
# before I treat it as a real allele rather than a taller neighbour's stutter
STUTTER_BAND_SD = 2.0


@dataclass
class LocusStutter:
    """Calibrated stutter for one locus: the mean n-1/n+1 ratios and their spread."""

    sr_minus: float
    sr_plus: float
    sd_minus: float
    sd_plus: float
    n_obs: int


class StutterModel:
    """Holds a LocusStutter per locus and knows how to peel a locus histogram."""

    def __init__(self, ratios):
        self.ratios = ratios

    def __contains__(self, locus):
        return locus in self.ratios

    def is_calibrated(self, locus):
        # with no row _peel can't do anything, so the stutter peaks stay in and the fit reads them
        # as alleles - at a homozygote that comes out as a minor made of the major's n-1. run.py
        # checks this and skips the locus.
        return locus in self.ratios

    def __getitem__(self, locus):
        return self.ratios[locus]

    @classmethod
    def from_tsv(cls, path):
        ratios = {}
        with open(path) as handle:
            next(handle)  # skip the header row
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 6:
                    continue  # blank or half-written line, just skip it
                locus, sm, sp, dm, dp, n = fields
                try:
                    ratios[locus] = LocusStutter(float(sm), float(sp), float(dm), float(dp), int(n))
                except ValueError:
                    # a non-numeric field means the row is junk, don't let it kill the load
                    continue
        return cls(ratios)

    def to_tsv(self, path):
        with open(path, "w") as out:
            out.write("locus\tsr_minus\tsr_plus\tsd_minus\tsd_plus\tn_obs\n")
            for locus in sorted(self.ratios):
                s = self.ratios[locus]
                out.write(
                    f"{locus}\t{s.sr_minus:.4f}\t{s.sr_plus:.4f}\t"
                    f"{s.sd_minus:.4f}\t{s.sd_plus:.4f}\t{s.n_obs}\n"
                )

    def resolve(self, molecules, locus):
        """Peel stutter inside each (SNP, structure) branch of a locus.

        molecules is [(snp, structure, ce, reads), ...] for one locus. this is the molecule
        method in action: stutter keeps the flank haplotype and structure of the allele it
        came from, so it can only fold back into a peak that shares BOTH. that stops a minor
        contributor's real allele from being eaten by a major's stutter just because they
        happen to be the same length.
        """
        branches = defaultdict(lambda: defaultdict(float))
        for snp, structure, ce, reads in molecules:
            branches[(snp, structure)][ce] += reads
        alleles = {}
        for (snp, structure), histogram in branches.items():
            for ce, reads in self._peel(histogram, locus).items():
                alleles[(snp, structure, ce)] = reads
        return alleles

    def _peel(self, histogram, locus):
        """Fold stutter into its parent allele in two single passes, so nothing re-peels.

        Pass 1 classifies each peak tallest-first: a peak is a real allele unless the reads it
        has are already explained by the stutter a taller *real* neighbour one repeat away throws
        onto it. Pass 2 lets each real allele reclaim the stutter it threw onto BOTH neighbours -
        co-alleles included, since stutter lands on a neighbour whether or not that neighbour is
        itself a real allele, and peeling it there keeps a heterozygote balanced. A stutter peak is never a parent, so a peak two
        steps from a real allele is only touched if the peak between them is itself a real allele
        (that is the n-2 leak the old tallest-first loop had).

        Nothing gets thrown away either: a peak that isn't a real allele gives all its reads back
        to the allele it came from, so the branch comes out with the same total it went in with.
        The fit downstream predicts shares that add up to 1, so reads dropped here would just turn
        into error it can't account for.
        """
        stutter = self.ratios.get(locus)
        if stutter is None:
            return dict(histogram)

        # pass 1: which peaks are real alleles, and which are just a taller allele's stutter?
        real = set()
        for ce in sorted(histogram, key=histogram.get, reverse=True):
            height = histogram[ce]
            above, below = round(ce + 1.0, 1), round(ce - 1.0, 1)
            explained = 0.0
            if above in real and histogram[above] > height:  # its n-1 stutter lands on ce
                explained += (stutter.sr_minus + STUTTER_BAND_SD * stutter.sd_minus) * histogram[
                    above
                ]
            if below in real and histogram[below] > height:  # its n+1 stutter lands on ce
                explained += (stutter.sr_plus + STUTTER_BAND_SD * stutter.sd_plus) * histogram[
                    below
                ]
            if height > explained:
                real.add(ce)

        # pass 2a: each real allele reclaims the stutter it threw onto a real co-allele. stutter
        # lands on a neighbour whether or not that neighbour is a real allele too, and peeling it
        # there is what keeps a heterozygote balanced. only real alleles get a turn, so a stutter
        # peak never seeds stutter of its own (no n-2 leak).
        counts = dict(histogram)
        for allele in sorted(real, key=lambda ce: (histogram[ce], ce), reverse=True):
            height = histogram[allele]
            for step, ratio in ((-1.0, stutter.sr_minus), (1.0, stutter.sr_plus)):
                neighbour = round(allele + step, 1)
                if neighbour in real and neighbour in counts:
                    moved = min(ratio * height, counts[neighbour])  # clamp so we can't go negative
                    counts[neighbour] -= moved
                    counts[allele] += moved

        # pass 2b: whatever is left on a peak that isn't a real allele is stutter, so give the
        # whole thing back, split by how much each neighbour was expected to throw. pass 1 only
        # rejects a peak when a taller real neighbour explains it, so there's always somewhere
        # to put it.
        for ce in sorted(counts):
            if ce in real:
                continue
            residue = counts[ce]
            # a real allele one step below throws its n+1 stutter up onto ce, one step above
            # throws its n-1 stutter down onto it
            claims = {}
            for step, ratio in ((1.0, stutter.sr_minus), (-1.0, stutter.sr_plus)):
                parent = round(ce + step, 1)
                if parent in real:
                    claims[parent] = ratio * histogram[parent]
            if not claims:
                real.add(ce)  # nothing to hand it to, so keep it rather than lose the reads
                continue
            total = sum(claims.values())
            if total <= 0:
                claims = {parent: 1.0 for parent in claims}  # both ratios zero, just split evenly
                total = float(len(claims))
            for parent, weight in claims.items():
                counts[parent] += residue * weight / total
            counts[ce] = 0.0
        return {ce: counts[ce] for ce in real}
