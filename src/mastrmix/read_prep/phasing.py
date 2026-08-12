"""cluster reads into (SNP haplotype, structure class, motif, CE) molecules per locus, and pick the
informative SNPs.

the SNP haplotype and the block pattern are stutter-invariant, so within one (haplotype, class)
branch the spread is the allele plus its own stutter - motif.py explains the two keys. only the
informative SNPs go into the haplotype.

a position a read doesn't have - "." not covered, "-" a deletion - is missing, not a value. it
used to go into the string as a character, so a read that agreed with every base it did see
still ended up in a branch of its own, and D7S820 came out with 25 haplotypes for two people.

now a read is kept only when the bases it did see pin it to exactly one real haplotype. one
that is still ambiguous is dropped and counted rather than shared over the haplotypes it might
have come from, so the counts stay whole.
"""

from collections import Counter, defaultdict

from mastrmix import motif


def phasing(pattern_rows, legend_rows, config):
    """(molecule_rows, informative_rows, dropped).

    molecule_rows:    (locus, snp_haplotype, structure_class, motif, CE, n_reads)
    informative_rows: (locus, index, pos, rsid, ref, alt)
    ambiguous:        {locus: reads whose bases fit more than one real haplotype}
    discordant:       {locus: reads whose bases fit none - some base is a miscall}
    """
    ambiguous, discordant = Counter(), Counter()
    reads = defaultdict(list)
    unmapped = defaultdict(list)
    for _read_id, locus, ce, motif_text, _kind, pattern in pattern_rows:
        # one parse, two keys (motif.py says why). the catalogue's STRUCTURE_TYPE label used to
        # stand in for both and could do neither.
        blocks = motif.parse(motif_text)
        klass = motif.structure_class(blocks) if blocks else motif.UNKNOWN
        allele = motif.allele(blocks) if blocks else motif.UNKNOWN
        # a read with no length never reaches a call - io.load_molecules drops it - so it must not
        # get a say in which SNPs are informative or in whether a haplotype has enough support
        if str(ce) == "":
            unmapped[locus].append((ce, klass, allele, pattern))
            continue
        reads[locus].append((ce, klass, allele, pattern))

    legend = defaultdict(dict)
    for locus, index, pos, rsid, ref, alt in legend_rows:
        legend[locus][int(index)] = (pos, rsid, ref, alt)

    molecule_rows, informative_rows = [], []
    for locus in sorted(set(reads) | set(unmapped)):
        rows = reads[locus]
        informative = _informative_positions(rows, len(legend[locus]), config)
        for i in informative:
            pos, rsid, ref, alt = legend[locus][i]
            informative_rows.append((locus, i, pos, rsid, ref, alt))

        molecules = Counter()
        if not informative:
            for ce, klass, allele, _pattern in rows:
                molecules[(".", klass, allele, ce)] += 1
        else:
            observed = ["".join(pattern[i] for i in informative) for *_rest, pattern in rows]
            belongs = _assign(Counter(observed), config)
            for (ce, klass, allele, _pattern), hap in zip(rows, observed, strict=True):
                target = belongs[hap]
                if target == AMBIGUOUS:
                    ambiguous[locus] += 1
                    continue
                if target == DISCORDANT:
                    discordant[locus] += 1
                    continue
                molecules[(target, klass, allele, ce)] += 1
        for (hap, klass, allele, ce), n in molecules.items():
            molecule_rows.append((locus, hap, klass, allele, ce, n))
        # still written, aggregated the same way the mapped ones are, so the accounting adds up
        # against the reads that went in
        for (klass, allele, ce), n in Counter(
            (klass, allele, ce) for ce, klass, allele, _p in unmapped.get(locus, ())
        ).items():
            molecule_rows.append((locus, ".", klass, allele, ce, n))

    molecule_rows.sort(key=lambda r: (r[0], r[1], -r[5]))
    return molecule_rows, informative_rows, dict(ambiguous), dict(discordant)


MISSING = ".-"

# the two ways a read fails assignment. they mean different things - ambiguity is expected
# wherever the haplotypes agree at the positions a read covers, discordance measures miscalls -
# so they are counted apart. haplotype strings are bases and dots, so neither word collides.
AMBIGUOUS = "ambiguous"
DISCORDANT = "discordant"


def _real_haplotypes(counts, config):
    # a haplotype is real if it was called outright on at least min_hap_support of the locus
    total = sum(counts.values())
    concrete = {h: n for h, n in counts.items() if not set(h) & set(MISSING)}
    return {h: n for h, n in concrete.items() if n >= config.min_hap_support * total}


def _assign(counts, config):
    """observed haplotype -> the real haplotype it belongs to, or which way it failed.

    Kept only when the bases the read did see are compatible with exactly one real haplotype.
    Compatible with several means the evidence doesn't pin it (AMBIGUOUS); compatible with none
    means a base disagrees with every real haplotype, i.e. a miscall (DISCORDANT).
    """
    real = _real_haplotypes(counts, config)
    if not real:
        return {h: h for h in counts}  # nothing solid to judge against, keep them as they are
    out = {}
    for hap in counts:
        if hap in real:
            out[hap] = hap
            continue
        targets = [h for h in real if _compatible(hap, h)]
        out[hap] = targets[0] if len(targets) == 1 else AMBIGUOUS if targets else DISCORDANT
    return out


def _compatible(observed, candidate):
    # a position the read doesn't have could have been anything, so it rules nothing out
    return all(
        seen in MISSING or seen == base for seen, base in zip(observed, candidate, strict=True)
    )


def _informative_positions(rows, n_positions, config):
    # a SNP is informative when both alleles appear and the minor holds >= min_minor of the
    # called bases. no coverage floor: the MAF filter upstream already keeps only real SNPs.
    informative = []
    for i in range(n_positions):
        counts = Counter(r[3][i] for r in rows if r[3][i] not in MISSING)
        total = sum(counts.values())
        if len(counts) < 2:
            continue
        if sorted(counts.values())[-2] / total >= config.min_minor:
            informative.append(i)
    return informative
