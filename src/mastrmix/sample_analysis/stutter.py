"""Per-locus stutter model: load the calibrated ratios, then peel stutter back into its parent
allele before anything downstream sees the peaks.
"""

from collections import defaultdict
from dataclasses import dataclass

from mastrmix import motif
from mastrmix.io import BadInput


def _order(key):
    # a sort key that works for both kinds of peak, so ties break the same way every run
    return str(key)


def neighbours(key, step):
    """The peaks one repeat away from this one, as (peak, weight) pairs.

    A block vector moves on the lattice - any one block gains or loses a repeat - so a compound
    repeat has several products in each direction, weighted by block length. A bare CE just moves
    by one, which is what the tool did everywhere before the motif was kept, and is still what
    happens for a read whose motif didn't parse.
    """
    if isinstance(key, tuple):
        blocks, ce = key
        moved = motif.neighbours(list(blocks), step)
        return [((vector, round(ce + step, 1)), weight) for vector, weight in moved]
    return [(round(key + step, 1), 1.0)]


@dataclass
class LocusStutter:
    """Calibrated stutter for one locus: the mean n-1/n+1 ratios and their spread."""

    sr_minus: float
    sr_plus: float
    sd_minus: float
    sd_plus: float
    # observations behind the row, both directions together. the grouped calibrator writes the
    # number of loci pooled here instead, and says so in its own docstring
    n_obs: int


class StutterModel:
    """Holds a LocusStutter per locus and knows how to peel a locus histogram."""

    def __init__(self, ratios, band):
        self.ratios = ratios
        # how many stutter SDs above the expected level a small peak has to sit before we take it
        # as a real allele rather than a taller neighbour's stutter. config.stutter_band_sd - no
        # default here on purpose, the config supplies it. band=None marks a write-only model
        # (the calibrators serialize one, nothing ever peels through it).
        self.band = band

    def is_calibrated(self, locus):
        # run.py drops a locus with no row rather than call it unpeeled
        return locus in self.ratios

    COLUMNS = ("locus", "sr_minus", "sr_plus", "sd_minus", "sd_plus", "n_obs")

    @classmethod
    def from_tsv(cls, path, band):
        ratios = {}
        with open(path) as handle:
            header = handle.readline()  # an empty file loads as an empty model, like the baseline
            if header and tuple(header.rstrip("\n").split("\t")) != cls.COLUMNS:
                # a reordered header would load the sds as ratios and peel quietly wrong
                want = "\t".join(cls.COLUMNS)
                raise BadInput(f"{path}: header is {header.rstrip()!r}, want {want!r}")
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
        return cls(ratios, band)

    def to_tsv(self, path):
        with open(path, "w") as out:
            out.write("\t".join(self.COLUMNS) + "\n")
            for locus in sorted(self.ratios):
                s = self.ratios[locus]
                out.write(
                    f"{locus}\t{s.sr_minus:.4f}\t{s.sr_plus:.4f}\t"
                    f"{s.sd_minus:.4f}\t{s.sd_plus:.4f}\t{s.n_obs}\n"
                )

    def resolve(self, molecules, locus, ledger=None):
        """Peel stutter inside each (SNP haplotype, structure class) branch of a locus.

        molecules is [(snp, structure_class, allele, ce, reads), ...] for one locus. this is the
        molecule method in action: stutter keeps the flank haplotype and the block pattern of the
        allele it came from, so it can only fold back into a peak sharing both. that stops a
        minor contributor's real allele from being eaten by a major's stutter just because they
        happen to be the same length.

        Inside a branch the peaks are block vectors, not lengths, so two alleles of the same
        length but different block counts stay apart - which is the whole reason for keeping the
        motif. Where the motif didn't parse we fall back to peeling on CE, the fallback
        neighbours() describes.

        pass a list as `ledger` and each residue a non-allele peak hands back comes as
        (branch, from_identity, to_identity, reads) - which peak gave reads to which allele. the
        reclaim between real co-alleles is not recorded, so a rebalanced heterozygote can leave
        the ledger empty. the pipeline never asks for it; it is here for tracing where a locus's
        reads went.
        """
        branches = defaultdict(lambda: defaultdict(float))
        keys = {}
        for snp, klass, allele, ce, reads in molecules:
            blocks = motif.parse(allele)
            # the length belongs in the key as well as the blocks. two catalogue contigs can spell
            # the same block vector at different CE - D19S433 does at 13.2 and 14 - and keying on
            # blocks alone merged them, so the locus's biggest peak was reported under whichever
            # CE the last molecule row happened to carry.
            key = (tuple(blocks), round(float(ce), 1)) if blocks else round(float(ce), 1)
            branches[(snp, klass)][key] += reads
            keys[(snp, klass, key)] = (allele, ce)
        alleles = {}
        for (snp, klass), histogram in branches.items():
            moves = [] if ledger is not None else None
            for key, reads in self._peel(histogram, locus, moves).items():
                allele, ce = keys[(snp, klass, key)]
                alleles[(snp, klass, allele, ce)] = reads
            for source, target, moved in moves or ():
                ledger.append(
                    ((snp, klass), keys[(snp, klass, source)], keys[(snp, klass, target)], moved)
                )
        return alleles

    def _peel(self, histogram, locus, moves=None):
        """Fold stutter into its parent allele in two passes, so nothing is peeled twice.

        Pass 1 goes tallest first and calls a peak a real allele unless a taller neighbour one
        repeat away already explains the reads it holds - an allele by its stutter, a rejected
        peak by the cascade of its own. Pass 2 lets each real allele take
        back the stutter it threw onto its neighbours, co-alleles included, since stutter lands
        on a neighbour whether or not that neighbour is an allele too, and peeling it there is
        what keeps a heterozygote balanced.

        The peel must conserve reads: a peak that is not an allele hands all of them back.
        """
        stutter = self.ratios.get(locus)
        if stutter is None:
            return dict(histogram)

        # the parent's stutter for that direction, split over the products that were seen rather
        # than over the whole lattice, so a lone observed product takes all of it. spreading it
        # over every lattice neighbour instead measures worse: 186 extra atoms on the shipped
        # samples and a 110-read phantom allele at D21S11.
        def thrown(parent, step, ratio):
            targets = [(key, w) for key, w in neighbours(parent, step) if key in histogram]
            total = sum(w for _key, w in targets)
            if total <= 0:
                return {}
            return {key: ratio * histogram[parent] * w / total for key, w in targets}

        # pass 1: which peaks are real alleles, and which are just a taller allele's stutter?
        real = set()
        for key in sorted(histogram, key=lambda k: (histogram[k], _order(k)), reverse=True):
            height = histogram[key]
            explained = 0.0
            # a parent one step ABOVE throws its n-1 stutter down here; one step BELOW throws n+1
            for step, ratio, spread in (
                (1, stutter.sr_minus, stutter.sd_minus),
                (-1, stutter.sr_plus, stutter.sd_plus),
            ):
                for parent, _w in neighbours(key, step):
                    # any taller peak explains, allele or not: a rejected peak is all stutter,
                    # and stutter re-amplifies and slips again, so its n-2 cascade runs at the
                    # same ratio. taller means already classified, tallest first. .get, because
                    # a bare lookup would write the unobserved parent into the defaultdict and
                    # thrown() would start splitting over phantom products
                    if histogram.get(parent, 0.0) > height:
                        band = ratio + self.band * spread
                        explained += thrown(parent, -step, band).get(key, 0.0)
            if height > explained:
                real.add(key)

        # pass 2a: each real allele reclaims the stutter it threw onto a real co-allele - the
        # docstring's heterozygote case. only real alleles get a turn here.
        counts = dict(histogram)
        for allele in sorted(real, key=lambda k: (histogram[k], _order(k)), reverse=True):
            for step, ratio in ((-1, stutter.sr_minus), (1, stutter.sr_plus)):
                for neighbour, amount in thrown(allele, step, ratio).items():
                    if neighbour in real:
                        moved = min(amount, counts[neighbour])  # clamp so we can't go negative
                        counts[neighbour] -= moved
                        counts[allele] += moved

        # pass 2b: whatever is left on a peak that isn't a real allele is stutter, so give the
        # whole thing back, split by how much each claimant was expected to throw. shortest peaks
        # go first, so a cascade drains up its chain one step at a time until an allele takes
        # the lot.
        rejected = (k for k in counts if k not in real)
        for key in sorted(rejected, key=lambda k: (histogram[k], _order(k))):
            residue = counts[key]
            claims = {}
            for step, ratio in ((1, stutter.sr_minus), (-1, stutter.sr_plus)):
                for parent, _w in neighbours(key, step):
                    # a taller rejected parent is a valid claimant too - the chain hands the
                    # reads one step up rather than stranding them here
                    if parent in real or histogram.get(parent, 0.0) > histogram[key]:
                        claims[parent] = claims.get(parent, 0.0) + thrown(parent, -step, ratio).get(
                            key, 0.0
                        )
            if not claims:
                real.add(key)  # nothing to hand it to, so keep it rather than lose the reads
                continue
            total = sum(claims.values())
            if total <= 0:
                claims = {parent: 1.0 for parent in claims}  # both ratios zero, just split evenly
                total = float(len(claims))
            for parent, weight in claims.items():
                share = residue * weight / total
                counts[parent] += share
                if moves is not None and share:
                    moves.append((key, parent, share))
            counts[key] = 0.0
        return {key: counts[key] for key in real}
