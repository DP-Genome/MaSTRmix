"""Deconvolution: share each locus's molecules out between the two contributors.

Every read carries a full identity - (flank-SNP haplotype, STR structure variant, CE length) -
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

from mixmastr import loci

# two people make at most four real alleles at a locus, so the biggest few atoms are the real
# ones and everything smaller is stutter or noise. I keep the top handful (leaving room for a
# minor possibility or two) rather than pick an arbitrary depth threshold.
MAX_CANDIDATES = 8

# a genotype whose split fits within this residual of the best is a near-tie: the contributor
# can't be pinned to one genotype, so its call is reported "unresolved" rather than "resolved".
TOLERANCE = 0.015


def deconvolve(sample, model, phi):
    """Return four dicts keyed by locus: the major profile, the minor profile, and a per-contributor
    call status for each ("resolved", or "unresolved" when a near-tie means the fit can't uniquely
    pin that contributor's genotype). Autosomal loci get two alleles, Y loci get one (a man is
    haploid there)."""
    phi = _clamp(phi)
    major, minor, major_method, minor_method = {}, {}, {}, {}
    for locus in sample.molecules:
        call = _call_locus(sample, model, locus, phi)
        if call is not None:
            major[locus], minor[locus], major_method[locus], minor_method[locus] = call
    return major, minor, major_method, minor_method


def candidate_alleles(sample, model, locus):
    """The peeled atoms with the most reads at this locus (top MAX_CANDIDATES), each as
    ((snp, structure, ce) identity, share of locus depth), biggest first. Two contributors make
    at most four real alleles, so the top few atoms are the real ones and the rest is stutter or
    noise - no depth threshold needed, the count of people is the cutoff."""
    depth = sample.depth.get(locus, 0)
    if depth <= 0:
        return []
    atoms = model.resolve(sample.molecules[locus], locus)
    ordered = sorted(atoms.items(), key=lambda kv: -kv[1])[:MAX_CANDIDATES]
    return [(identity, reads / depth) for identity, reads in ordered]


def minor_possibilities(sample, model, phi, major):
    """For loci where more than one minor genotype fits about as well, list the plausible minor
    genotypes with a short reason. Loci with a single clearly-best minor are left out."""
    phi = _clamp(phi)
    result = {}
    for locus in major:
        options = _minor_alternatives(sample, model, locus, phi, major[locus])
        if options:
            result[locus] = options
    return result


def _clamp(phi):
    # if the ratio estimate failed upstream, assume a balanced mix so we still produce something;
    # keep it off the 0/1 edges so a chromosome copy never has zero or negative expected depth
    if phi is None:
        phi = 0.5
    return min(max(phi, 0.01), 0.99)


def _call_locus(sample, model, locus, phi):
    candidates = candidate_alleles(sample, model, locus)
    if not candidates:
        return None
    ploidy = 1 if loci.is_y(locus) else 2
    major_slots, minor_slots = _best_split(candidates, ploidy, phi)
    # a genotype is the CE lengths of its chromosome copies (CE is the third field of the identity)
    major_geno = sorted(candidates[k][0][2] for k in major_slots)
    minor_geno = sorted(candidates[k][0][2] for k in minor_slots)
    # each contributor is "resolved" only when its best genotype is the unique one within tolerance;
    # a near-tie (another genotype fits about as well) leaves that contributor "unresolved"
    major_method = _status(candidates, ploidy, phi, "major")
    minor_method = _status(candidates, ploidy, phi, "minor")
    return major_geno, minor_geno, major_method, minor_method


def _status(candidates, ploidy, phi, which):
    return "unresolved" if len(_plausible(candidates, ploidy, phi, which)) > 1 else "resolved"


def _plausible(candidates, ploidy, phi, which):
    # the genotypes for the `which` ("major" / "minor") contributor whose split residual is within
    # TOLERANCE of the best - more than one means the fit can't uniquely pin that contributor
    scored = []
    for major_slots, minor_slots, residual in _score_splits(candidates, ploidy, phi):
        slots = major_slots if which == "major" else minor_slots
        scored.append((residual, tuple(sorted(candidates[k][0][2] for k in slots))))
    best = min(residual for residual, _geno in scored)
    return sorted({geno for residual, geno in scored if residual <= best + TOLERANCE})


def _best_split(candidates, ploidy, phi):
    # give the major `ploidy` chromosome copies and the minor `ploidy`, spread over the candidate
    # atoms, and keep the split whose predicted depth per atom best matches what we saw. each
    # major copy adds phi/ploidy of the locus depth, each minor copy (1 - phi)/ploidy.
    best = None
    for major_slots, minor_slots, residual in _score_splits(candidates, ploidy, phi):
        if best is None or residual < best[0]:
            best = (residual, major_slots, minor_slots)
    return best[1], best[2]


def _score_splits(candidates, ploidy, phi):
    # every way to hand `ploidy` major copies and `ploidy` minor copies to the candidate atoms,
    # each with its sum-of-squares fit against the observed shares. combinations_with_replacement
    # lets either person put both copies on one atom (homozygous) or on two (heterozygous), so all
    # major/minor het/hom combinations are already in the search - the dosage equation covers them.
    major_copy = phi / ploidy
    minor_copy = (1 - phi) / ploidy
    n = len(candidates)
    index = range(n)
    for major_slots in combinations_with_replacement(index, ploidy):
        for minor_slots in combinations_with_replacement(index, ploidy):
            predicted = [0.0] * n
            for k in major_slots:
                predicted[k] += major_copy
            for k in minor_slots:
                predicted[k] += minor_copy
            residual = sum((candidates[i][1] - predicted[i]) ** 2 for i in index)
            yield major_slots, minor_slots, residual


def _minor_alternatives(sample, model, locus, phi, major_alleles):
    candidates = candidate_alleles(sample, model, locus)
    if not candidates:
        return None
    ploidy = 1 if loci.is_y(locus) else 2
    plausible = _plausible(candidates, ploidy, phi, "minor")
    if len(plausible) <= 1:
        return None  # one clear minor, nothing to flag
    return [(geno, _reason(geno, major_alleles)) for geno in plausible]


def _reason(genotype, major_alleles):
    # describe a candidate minor genotype: homozygous vs heterozygous, and how it sits against the
    # major - an allele "under major" coincides with a major allele, so it hides inside that peak
    # and only half its dose shows. that overlap is exactly what makes the minor hard to pin.
    alleles = list(genotype)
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
