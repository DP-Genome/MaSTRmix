"""cluster reads into (SNP haplotype, structure class, motif, CE) molecules per locus, and pick the
informative SNPs.

the SNP haplotype and the block pattern are stutter-invariant - stutter changes a block's count,
not the pattern - so within one (haplotype, class) branch the spread is the allele plus its own
stutter. the block counts ride along as the atom identity, which is what tells two people apart
at the same length. only the informative SNPs go into the haplotype.

a position a read doesn't have - "." not covered, "-" a deletion - is missing, not a value. it
used to go into the string as a character, so a read that agreed with every base it did see
still ended up in a branch of its own. now it gets shared over the haplotypes it could still be.
D7S820 was coming out with 25 haplotypes for two people, and the major's deletion shadow (8.5%
of the locus) was bigger than a real minor haplotype (2.0%).
"""

from collections import Counter, defaultdict

from mixmastr import motif


def phasing(pattern_rows, legend_rows, config):
    """(molecule_rows, informative_rows).

    molecule_rows:    (locus, snp_haplotype, structure_class, motif, CE, n_reads)
    informative_rows: (locus, index, pos, rsid, ref, alt)
    """
    reads = defaultdict(list)
    for _read_id, locus, ce, motif_text, _kind, pattern in pattern_rows:
        # the block pattern branches the peel, the block counts are the atom identity. the
        # catalogue's STRUCTURE_TYPE label used to stand in for both and could do neither.
        blocks = motif.parse(motif_text)
        klass = motif.structure_class(blocks) if blocks else motif.UNKNOWN
        allele = motif.allele(blocks) if blocks else motif.UNKNOWN
        reads[locus].append((ce, klass, allele, pattern))

    legend = defaultdict(dict)
    for locus, index, pos, rsid, ref, alt in legend_rows:
        legend[locus][int(index)] = (pos, rsid, ref, alt)

    molecule_rows, informative_rows = [], []
    for locus in sorted(reads):
        rows = reads[locus]
        informative = _informative_positions(rows, len(legend[locus]), config)
        for i in informative:
            pos, rsid, ref, alt = legend[locus][i]
            informative_rows.append((locus, i, pos, rsid, ref, alt))

        molecules = defaultdict(float)
        if not informative:
            for ce, klass, allele, _pattern in rows:
                molecules[(".", klass, allele, ce)] += 1.0
        else:
            observed = ["".join(pattern[i] for i in informative) for *_rest, pattern in rows]
            counts = Counter(observed)
            by_ce = Counter((hap, ce) for (ce, _k, _a, _p), hap in zip(rows, observed, strict=True))
            fallback = _assign(counts, config)
            weights = _assign_by_ce(counts, by_ce, config) or {}
            for (ce, klass, allele, _pattern), hap in zip(rows, observed, strict=True):
                share_of = weights.get((hap, ce)) or fallback[hap]
                for target, share in share_of.items():
                    molecules[(target, klass, allele, ce)] += share
        for (hap, klass, allele, ce), n in molecules.items():
            if n > 0:
                molecule_rows.append((locus, hap, klass, allele, ce, round(n, 4)))

    molecule_rows.sort(key=lambda r: (r[0], r[1], -r[5]))
    return molecule_rows, informative_rows


MISSING = ".-"


def _real_haplotypes(counts, config):
    # a haplotype is real if it was called outright on at least min_hap_support of the locus
    total = sum(counts.values())
    concrete = {h: n for h, n in counts.items() if not set(h) & set(MISSING)}
    return {h: n for h, n in concrete.items() if n >= config.min_hap_support * total}


def _targets(hap, real):
    """The real haplotypes a read could have come from."""
    out = [h for h in real if _compatible(hap, h)]
    if out:
        return out
    # a called base disagrees with every real haplotype, so it's a miscall rather than a gap.
    # put it with whichever it is closest to.
    nearest = min(_mismatches(hap, h) for h in real)
    return [h for h in real if _mismatches(hap, h) == nearest]


def _assign(counts, config):
    """observed haplotype -> {real haplotype: share of the read}.

    anything that isn't a real haplotype - a read with a gap, or the one-off string a wrong base
    call makes - is shared over the real ones it could have come from, by how much depth they hold.
    """
    real = _real_haplotypes(counts, config)
    if not real:
        return {h: {h: 1.0} for h in counts}  # nothing solid to fall back on, leave them alone
    weights = {}
    for hap in counts:
        if hap in real:
            weights[hap] = {hap: 1.0}
            continue
        targets = _targets(hap, real)
        mass = sum(real[h] for h in targets)
        weights[hap] = {h: real[h] / mass for h in targets}
    return weights


def _assign_by_ce(counts, by_ce, config):
    """(observed haplotype, CE) -> {real haplotype: share of the read}.

    Same idea as _assign, but a read is split by how the real haplotypes divide up AT ITS OWN
    LENGTH rather than across the whole locus. Length is evidence: at VWA the locus splits AACT
    90 / GTTC 10, but at CE14 - which is the minor's allele - it is 7 / 93. Splitting an
    ambiguous CE14 read by the locus-wide figure sends it the wrong way.

    Where a length has no real haplotype called outright, there is nothing to condition on and
    the locus-wide split is used instead.
    """
    real = _real_haplotypes(counts, config)
    if not real:
        return None
    weights = {}
    for hap, ce in by_ce:
        if hap in real:
            weights[(hap, ce)] = {hap: 1.0}
            continue
        targets = _targets(hap, real)
        here = {h: by_ce.get((h, ce), 0.0) for h in targets}
        mass = sum(here.values())
        if mass > 0:
            weights[(hap, ce)] = {h: n / mass for h, n in here.items() if n}
        else:
            whole = sum(real[h] for h in targets)
            weights[(hap, ce)] = {h: real[h] / whole for h in targets}
    return weights


def _compatible(observed, candidate):
    # a position the read doesn't have could have been anything, so it rules nothing out
    return all(
        seen in MISSING or seen == base for seen, base in zip(observed, candidate, strict=True)
    )


def _mismatches(observed, candidate):
    pairs = zip(observed, candidate, strict=True)
    return sum(1 for seen, base in pairs if seen not in MISSING and seen != base)


def _informative_positions(rows, n_positions, config):
    # a SNP is informative when both alleles appear and the minor holds >= min_minor of the
    # called bases. no coverage floor: the MAF filter upstream already keeps only real SNPs.
    informative = []
    for i in range(n_positions):
        counts = Counter(r[3][i] for r in rows if r[3][i] not in ".-")
        total = sum(counts.values())
        if total < 1 or len(counts) < 2:
            continue
        if sorted(counts.values())[-2] / total >= config.min_minor:
            informative.append(i)
    return informative
