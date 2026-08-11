"""Deconvolution: share each locus's molecules out between the two contributors.

Every read carries a full identity - (flank-SNP haplotype, repeat block counts, CE length) -
and the stutter peel leaves clean atoms keyed by that identity. Two diploid people have at most
four real alleles between them; everything else at a locus is low-depth noise. So the whole job
is: keep the top few atoms by depth (the candidate alleles - two people make at most four), then
hand them out between a major contributor (share phi of the reads) and a minor (share 1 - phi) by matching each atom's
depth to whole chromosome copies.

One major chromosome is worth phi/2 of the locus depth, one minor chromosome (1 - phi)/2, and a
shared allele is simply an atom that takes a copy from both people. The split whose predicted
depths best fit what we actually saw is the answer. All three identity axes and the mixture
ratio are used together in one step - no separate path per axis, so the artefacts that came from
reading one axis at a time are gone.
"""

from itertools import combinations_with_replacement

from mastrmix import loci


class LocusFit:
    """One locus solved once: the candidates, the winning split, and both near-tie sets.

    Four output files are read off a locus - the two profiles, possibilities and assignments -
    and each used to work all of this out for itself, so the same peel and the same enumeration
    ran four times per locus and a change had to be made in four places.
    """

    def __init__(self, locus, candidates, ploidies, phi, tolerance):
        self.locus = locus
        self.candidates = candidates
        self.phi = phi
        self.residual, self.major_slots, self.minor_slots = _best_split(candidates, ploidies, phi)
        self.plausible = {
            who: _plausible(candidates, ploidies, phi, who, tolerance) for who in ("major", "minor")
        }
        self._ploidies = ploidies
        self._tolerance = tolerance

    def slots(self, who):
        return self.major_slots if who == "major" else self.minor_slots

    def genotype(self, who):
        # a genotype is the CE lengths of its chromosome copies
        return sorted(self.candidates[k][0][3] for k in self.slots(who))

    def status(self, who):
        plausible = self.plausible[who]
        if plausible == [()]:
            # unreachable today: the empty genotype only arises from the mixed male/female
            # ploidy pair, where it always ties with the man's allele and reads "unresolved"
            return "not applicable"
        return "unresolved" if len(plausible) > 1 else "resolved"

    def identities(self, who):
        """(snp, block counts, ce) per chromosome copy, in the order the profile writes them.

        Blank where the fit did not pin the identity: the status is decided on CE alone, so two
        splits agreeing on length but differing on haplotype or blocks both count as the same
        genotype, and the winner is whichever _best_split reached first.
        """
        ordered = sorted(self.slots(who), key=lambda k: self.candidates[k][0][3])
        chosen = [
            (self.candidates[k][0][0], self.candidates[k][0][2], self.candidates[k][0][3])
            for k in ordered
        ]
        return _pinned(self.candidates, self._ploidies, self.phi, who, chosen, self._tolerance)

    def assignment_rows(self):
        """(contributor, identity, share of the kept atoms' depth) per chromosome copy, for
        assignments.tsv."""
        rows = []
        for who in ("major", "minor"):
            for k in self.slots(who):
                identity, share = self.candidates[k]
                rows.append((who, identity, share))
        return rows

    def possibility_rows(self, major_genotype):
        """(contributor, genotype, reason) for every near-tie, or [] when neither side was one.

        Minor reasons are read against `major_genotype`, so on a major near-tie the reference is
        itself just the tie _best_split reached first.
        """
        rows = [("major", g, _zygosity(g)) for g in self.plausible["major"]]
        rows += [("minor", g, _reason(g, major_genotype)) for g in self.plausible["minor"]]
        if len(self.plausible["major"]) > 1 or len(self.plausible["minor"]) > 1:
            return rows
        return []


class Deconvolution:
    """Every locus in a sample, fitted once, with each output read off the same fits."""

    def __init__(self, sample, model, config, phi, n_males=2, n_females=0):
        self.phi = _clamp(phi)
        self.fits = {}
        for locus in sample.molecules:
            candidates = candidate_alleles(sample, model, config, locus)
            ploidies = _ploidy_options(locus, n_males, n_females)
            if candidates and ploidies:
                self.fits[locus] = LocusFit(locus, candidates, ploidies, self.phi, config.tolerance)

    def profiles(self):
        """(major, minor, major status, minor status), each keyed by locus."""
        major = {locus: fit.genotype("major") for locus, fit in self.fits.items()}
        minor = {locus: fit.genotype("minor") for locus, fit in self.fits.items()}
        major_method = {locus: fit.status("major") for locus, fit in self.fits.items()}
        minor_method = {locus: fit.status("minor") for locus, fit in self.fits.items()}
        return major, minor, major_method, minor_method

    def possibilities(self):
        out = {}
        for locus, fit in self.fits.items():
            rows = fit.possibility_rows(fit.genotype("major"))
            if rows:
                out[locus] = rows
        return out

    def assignments(self):
        return {locus: fit.assignment_rows() for locus, fit in self.fits.items()}

    def identities(self):
        return {
            locus: {who: fit.identities(who) for who in ("major", "minor")}
            for locus, fit in self.fits.items()
        }


# each wrapper below builds a fresh Deconvolution and reads a single output off it, so a caller
# wanting several outputs refits every locus per call - run.py holds one Deconvolution instead
def deconvolve(sample, model, config, phi, n_males=2, n_females=0):
    """Return four dicts keyed by locus: the major profile, the minor profile, and a per-contributor
    call status for each ("resolved", or "unresolved" when a near-tie means the fit can't uniquely
    pin that contributor's genotype). Autosomal loci give each contributor two alleles. Y loci go by
    the sex makeup qc worked out, since only a man has a Y to call."""
    return Deconvolution(sample, model, config, phi, n_males, n_females).profiles()


def possibilities(sample, model, config, phi, major, n_males=2, n_females=0):
    """Both contributors' near-ties, keyed by locus, as (contributor, genotype, reason) rows."""
    return Deconvolution(sample, model, config, phi, n_males, n_females).possibilities()


def assignments(sample, model, config, phi, n_males=2, n_females=0):
    """Which molecule each called allele came from: {locus: [(contributor, identity, share)]}."""
    return Deconvolution(sample, model, config, phi, n_males, n_females).assignments()


def called_identities(sample, model, config, phi, n_males=2, n_females=0):
    """{locus: {"major": [(snp, structure, ce), ...], "minor": [...]}}, in the profile's order."""
    return Deconvolution(sample, model, config, phi, n_males, n_females).identities()


def candidate_alleles(sample, model, config, locus):
    """The peeled atoms with the most reads at this locus (top config.max_candidates), each as an
    ((snp, structure class, motif, ce) identity, share of the kept atoms' depth) pair, biggest
    first. Two people make at most four real alleles, so the top few atoms are the real ones and
    the rest is stutter or noise - no depth threshold needed, the count of people is the cutoff."""
    if sample.depth.get(locus, 0) <= 0:
        return []
    atoms = model.resolve(sample.molecules[locus], locus)
    ordered = sorted(atoms.items(), key=lambda kv: (-kv[1], kv[0]))[: config.max_candidates]
    # divide by what the fit is actually given, not by every atom the peel produced. the split it
    # scores against predicts shares adding to 1, so dividing by the untruncated total left the
    # observed vector short by whatever the discarded tail held - 7% at D21S11, 5% at FGA - and
    # the fit wore that as residual at exactly the loci with the busiest stutter tails.
    kept = sum(reads for _identity, reads in ordered)
    if kept <= 0:
        return []
    return [(identity, reads / kept) for identity, reads in ordered]


def _pinned(candidates, ploidies, phi, which, chosen, tolerance):
    """`chosen`, with any copy blanked whose identity the fit did not actually pin.

    The status is decided on CE alone, so two splits that agree on length but differ on the
    haplotype or the block counts both count as the same genotype and the locus reads resolved.
    _best_split then reports whichever it reached first. At C1_P1 VWA the major's CE 16 copy is
    [TAGA]12_[CAGA]3 in one within-tolerance split and [TAGA]11_[CAGA]4 in another, and the
    profile printed one of them as though it were established. Blank the ones that move.
    """
    rivals = []
    for _ploidy, major_slots, minor_slots, residual in _all_splits(candidates, ploidies, phi):
        slots = major_slots if which == "major" else minor_slots
        ordered = sorted(slots, key=lambda k: candidates[k][0][3])
        rivals.append(
            (
                residual,
                tuple(candidates[k][0][3] for k in ordered),
                [(candidates[k][0][0], candidates[k][0][2]) for k in ordered],
            )
        )
    if not rivals:
        return chosen
    best = min(residual for residual, _ce, _identity in rivals)
    lengths = tuple(ce for _snp, _structure, ce in chosen)
    agreeing = [
        identity
        for residual, ce, identity in rivals
        if residual <= best + tolerance and ce == lengths
    ]
    out = []
    for index, (snp, structure, ce) in enumerate(chosen):
        pinned = {identity[index] for identity in agreeing if index < len(identity)}
        out.append((snp, structure, ce) if len(pinned) == 1 else (".", ".", ce))
    return out


def _clamp(phi):
    # if the ratio estimate failed upstream, assume a balanced mix so we still produce something;
    # keep it off the 0/1 edges so a chromosome copy never has zero or negative expected depth
    if phi is None:
        phi = 0.5
    return min(max(phi, 0.01), 0.99)


def _ploidy_options(locus, n_males, n_females):
    """The (major copies, minor copies) assignments worth fitting at this locus.

    On an autosome both people are diploid. On a Y it depends who is in the mixture: two men carry
    one Y each, but with a man and a woman only one of them has a Y and every read here is his. qc
    doesn't say whether that man is the major or the minor, so we offer both and let the fit pick.
    """
    if not loci.is_y(locus):
        return [(2, 2)]
    if n_males >= 2:
        return [(1, 1)]
    if n_males == 1 and n_females >= 1:
        # the two are algebraically identical - both predict the whole locus on one atom - so the
        # fit cannot choose and every Y locus here comes back unresolved. that is the right answer
        # to "whose Y is this" without amelogenin being asked a second time.
        return [(1, 0), (0, 1)]
    return []  # no Y to call: two women, or a lone male the caller should not have got this far with


def _plausible(candidates, ploidies, phi, which, tolerance):
    # the genotypes for the `which` ("major" / "minor") contributor whose split residual is within
    # tolerance of the best - more than one means the fit can't uniquely pin that contributor
    scored = []
    for _ploidy, major_slots, minor_slots, residual in _all_splits(candidates, ploidies, phi):
        slots = major_slots if which == "major" else minor_slots
        scored.append((residual, tuple(sorted(candidates[k][0][3] for k in slots))))
    if not scored:
        return []
    best = min(residual for residual, _geno in scored)
    return sorted({geno for residual, geno in scored if residual <= best + tolerance})


def _best_split(candidates, ploidies, phi):
    # the split whose predicted depth per atom best matches what we saw, over every ploidy
    # assignment on offer. an exact tie goes to whichever came out of the loop first; the caller
    # calls that "unresolved", which blanks the profile, though the winner's atoms still reach
    # assignments.tsv with only the method column to flag them.
    best = None
    for ploidy, major_slots, minor_slots, residual in _all_splits(candidates, ploidies, phi):
        if best is None or residual < best[0]:
            best = (residual, major_slots, minor_slots, ploidy)
    return best[0], best[1], best[2]


def _all_splits(candidates, ploidies, phi):
    for ploidy in ploidies:
        yield from ((ploidy, *split) for split in _score_splits(candidates, ploidy, phi))


def _score_splits(candidates, ploidy, phi):
    # every way to hand the major its chromosome copies and the minor its own, each with its
    # sum-of-squares fit against the observed shares. combinations_with_replacement lets either
    # person put both copies on one atom (homozygous) or on two (heterozygous), so all het/hom
    # combinations are already in the search - the dosage equation covers them.
    major_ploidy, minor_ploidy = ploidy
    # what one copy is worth as a share of this locus's depth. the major holds phi of the sample's
    # DNA and the minor 1 - phi, but the reads here are shared out by how many copies each of them
    # actually has at this locus, so a lone man's single Y accounts for all of it, not phi of it.
    denominator = phi * major_ploidy + (1 - phi) * minor_ploidy
    if denominator <= 0:
        return
    major_copy = phi / denominator
    minor_copy = (1 - phi) / denominator
    n = len(candidates)
    index = range(n)
    for major_slots in combinations_with_replacement(index, major_ploidy):
        for minor_slots in combinations_with_replacement(index, minor_ploidy):
            predicted = [0.0] * n
            for k in major_slots:
                predicted[k] += major_copy
            for k in minor_slots:
                predicted[k] += minor_copy
            residual = sum((candidates[i][1] - predicted[i]) ** 2 for i in index)
            yield major_slots, minor_slots, residual


def _zygosity(genotype):
    # the major has no "other contributor" to be described against, so its alternatives are
    # labelled by shape alone
    if not genotype:
        return "no chromosome at this locus"
    if len(genotype) == 1:
        return "haploid"
    return "homozygous" if genotype[0] == genotype[1] else "heterozygous"


def _reason(genotype, major_alleles):
    # describe a candidate minor genotype: homozygous vs heterozygous, and how it sits against the
    # major - an allele "under major" coincides with a major allele, so it hides inside that peak
    # and only half its dose shows. that overlap is exactly what makes the minor hard to pin.
    alleles = list(genotype)
    if not alleles:  # a woman has no Y, so "no allele" is itself one of the things that fits
        return "no chromosome at this locus"
    if len(alleles) == 1:  # Y is haploid - a man carries one Y allele
        return "matches major Y" if alleles[0] in major_alleles else "other Y allele"
    a, b = alleles
    if a == b:
        return "homozygous minor"
    under = sum(1 for x in (a, b) if x in major_alleles)
    if under == 2:
        return "heterozygous, both alleles under major"
    if under == 1:
        return "heterozygous, one allele under major"
    return "heterozygous, distinct from major"
