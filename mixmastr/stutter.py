"""Per-locus stutter model: load the calibrated ratios, then peel stutter back into its parent
allele before anything downstream sees the peaks.
"""

from collections import defaultdict
from dataclasses import dataclass, replace

from mixmastr import motif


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
        return motif.neighbours(list(key), step)
    return [(round(key + step, 1), 1.0)]


def lus(key):
    """The longest uninterrupted stretch of a peak, or None if the peak is a bare CE.

    The largest block count, the same way the catalogue records it. A read whose motif didn't
    parse is only a length, so there is nothing to measure and the caller falls back to the
    locus's own ratio.
    """
    if not isinstance(key, tuple):
        return None
    return max((count for _unit, count in key), default=None)


@dataclass
class LusLine:
    """sr = intercept + slope * LUS, fitted over the loci that share a repeat unit length.

    Clamped at zero: the line is fitted rather than constrained, so it dips slightly below zero
    under the shortest LUS anyone measured. calibrate_lus.py is where it is fitted and why.
    """

    slope_minus: float
    intercept_minus: float
    slope_plus: float
    intercept_plus: float

    def minus(self, stretch):
        return max(0.0, self.intercept_minus + self.slope_minus * stretch)

    def plus(self, stretch):
        return max(0.0, self.intercept_plus + self.slope_plus * stretch)


@dataclass
class LocusStutter:
    """Calibrated stutter for one locus: the mean n-1/n+1 ratios and their spread.

    `line` is set when the table carries an LUS fit, and then the ratios above are only the
    fallback for a peak whose motif didn't parse.
    """

    sr_minus: float
    sr_plus: float
    sd_minus: float
    sd_plus: float
    n_obs: int
    line: LusLine = None


class StutterModel:
    """Holds a LocusStutter per locus and knows how to peel a locus histogram."""

    def __init__(self, ratios, band=2.0):
        self.ratios = ratios
        # how many stutter SDs above the expected level a small peak has to sit before I treat it
        # as a real allele rather than a taller neighbour's stutter. config.stutter_band_sd.
        self.band = band

    def __contains__(self, locus):
        return locus in self.ratios

    def is_calibrated(self, locus):
        # with no row _peel can't do anything, so the stutter peaks stay in and the fit reads them
        # as alleles - at a homozygote that comes out as a minor made of the major's n-1. run.py
        # checks this and skips the locus.
        return locus in self.ratios

    def __getitem__(self, locus):
        return self.ratios[locus]

    def at(self, locus, key):
        """The stutter this peak throws: the locus row, or its LUS line read at this peak's LUS.

        Stutter is a property of the allele that sheds it, so every caller asks about the *parent*
        peak, never the peak receiving the reads.
        """
        stutter = self.ratios.get(locus)
        if stutter is None or stutter.line is None:
            return stutter
        stretch = lus(key)
        if stretch is None:
            return stutter  # a bare CE has no LUS, so the locus ratio is all there is
        return replace(
            stutter,
            sr_minus=stutter.line.minus(stretch),
            sr_plus=stutter.line.plus(stretch),
        )

    @classmethod
    def from_tsv(cls, path, band=2.0):
        ratios = {}
        with open(path) as handle:
            next(handle)  # skip the header row
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) not in (6, 10):
                    continue  # blank or half-written line, just skip it
                locus, sm, sp, dm, dp, n = fields[:6]
                try:
                    fit = LusLine(*(float(x) for x in fields[6:])) if len(fields) == 10 else None
                    ratios[locus] = LocusStutter(
                        float(sm), float(sp), float(dm), float(dp), int(n), fit
                    )
                except ValueError:
                    # a non-numeric field means the row is junk, don't let it kill the load
                    continue
        return cls(ratios, band)

    def to_tsv(self, path):
        # the LUS columns only appear when something was fitted, so a plain per-locus table keeps
        # the six-column shape it has always had
        fitted = any(s.line is not None for s in self.ratios.values())
        extra = ["lus_slope_minus", "lus_intercept_minus", "lus_slope_plus", "lus_intercept_plus"]
        with open(path, "w") as out:
            header = ["locus", "sr_minus", "sr_plus", "sd_minus", "sd_plus", "n_obs"]
            out.write("\t".join(header + (extra if fitted else [])) + "\n")
            for locus in sorted(self.ratios):
                s = self.ratios[locus]
                row = [
                    locus,
                    f"{s.sr_minus:.4f}",
                    f"{s.sr_plus:.4f}",
                    f"{s.sd_minus:.4f}",
                    f"{s.sd_plus:.4f}",
                    str(s.n_obs),
                ]
                if fitted:
                    f = s.line or LusLine(0.0, s.sr_minus, 0.0, s.sr_plus)
                    row += [
                        f"{f.slope_minus:.6f}",
                        f"{f.intercept_minus:.6f}",
                        f"{f.slope_plus:.6f}",
                        f"{f.intercept_plus:.6f}",
                    ]
                out.write("\t".join(row) + "\n")

    def resolve(self, molecules, locus, ledger=None):
        """Peel stutter inside each (SNP haplotype, structure class) branch of a locus.

        molecules is [(snp, structure_class, allele, ce, reads), ...] for one locus. this is the
        molecule method in action: stutter keeps the flank haplotype and the block pattern of the
        allele it came from, so it can only fold back into a peak that shares BOTH. that stops a
        minor contributor's real allele from being eaten by a major's stutter just because they
        happen to be the same length.

        Inside a branch the peaks are block vectors, not lengths, so two alleles of the same
        length but different block counts stay apart - which is the whole reason for keeping the
        motif. Where the motif didn't parse we fall back to peeling on CE, which is what the
        tool did everywhere before.

        pass a list as `ledger` and every move comes back as
        (branch, from_identity, to_identity, reads) - which peak gave reads to which allele.
        """
        branches = defaultdict(lambda: defaultdict(float))
        keys = {}
        for snp, klass, allele, ce, reads in molecules:
            blocks = motif.parse(allele)
            key = tuple(blocks) if blocks else round(float(ce), 1)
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

        A peak is whatever `neighbours` says is one repeat away - a block vector when the motif
        parsed, a CE otherwise. A compound repeat can lose its repeat in more than one block, so
        an allele's stutter is split over several products rather than landing on one, weighted
        by block length.
        """
        stutter = self.ratios.get(locus)
        if stutter is None:
            return dict(histogram)

        # what one peak throws onto another: the parent's stutter for that direction, times this
        # neighbour's share of it. with a single neighbour the share is 1 and this is the old
        # scalar behaviour.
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
            for step in (1, -1):
                for parent, _w in neighbours(key, step):
                    if parent in real and histogram[parent] > height:
                        at = self.at(locus, parent)
                        ratio, spread = (
                            (at.sr_minus, at.sd_minus) if step == 1 else (at.sr_plus, at.sd_plus)
                        )
                        band = ratio + self.band * spread
                        explained += thrown(parent, -step, band).get(key, 0.0)
            if height > explained:
                real.add(key)

        # pass 2a: each real allele reclaims the stutter it threw onto a real co-allele. stutter
        # lands on a neighbour whether or not that neighbour is a real allele too, and peeling it
        # there is what keeps a heterozygote balanced. only real alleles get a turn, so a stutter
        # peak never seeds stutter of its own (no n-2 leak).
        counts = dict(histogram)
        for allele in sorted(real, key=lambda k: (histogram[k], _order(k)), reverse=True):
            at = self.at(locus, allele)
            for step, ratio in ((-1, at.sr_minus), (1, at.sr_plus)):
                for neighbour, amount in thrown(allele, step, ratio).items():
                    if neighbour in real:
                        moved = min(amount, counts[neighbour])  # clamp so we can't go negative
                        counts[neighbour] -= moved
                        counts[allele] += moved

        # pass 2b: whatever is left on a peak that isn't a real allele is stutter, so give the
        # whole thing back, split by how much each neighbour was expected to throw. pass 1 only
        # rejects a peak when a taller real neighbour explains it, so there's always somewhere
        # to put it.
        for key in sorted(counts, key=_order):
            if key in real:
                continue
            residue = counts[key]
            claims = {}
            for step in (1, -1):
                for parent, _w in neighbours(key, step):
                    if parent in real:
                        at = self.at(locus, parent)
                        ratio = at.sr_minus if step == 1 else at.sr_plus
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
