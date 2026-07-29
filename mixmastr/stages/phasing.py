"""cluster reads into (SNP haplotype, structure, CE) molecules per locus, and pick the
informative SNPs.

the SNP haplotype and the structure are stutter-invariant (only CE moves), so within one
(haplotype, structure) branch the CE spread is the allele plus its stutter. only the informative
SNPs go into the haplotype; a read missing one keeps a "." there.
"""

from collections import Counter, defaultdict


def phasing(pattern_rows, legend_rows, config):
    """(molecule_rows, informative_rows).

    molecule_rows:    (locus, snp_haplotype, structure, CE, n_reads)
    informative_rows: (locus, index, pos, rsid, ref, alt)
    """
    reads = defaultdict(list)
    for _read_id, locus, ce, _motif, structure, pattern in pattern_rows:
        reads[locus].append((ce, structure, pattern))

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

        molecules = Counter()
        for ce, structure, pattern in rows:
            hap = "".join(pattern[i] for i in informative) if informative else "."
            molecules[(hap, structure, ce)] += 1
        for (hap, structure, ce), n in molecules.items():
            molecule_rows.append((locus, hap, structure, ce, n))

    molecule_rows.sort(key=lambda r: (r[0], r[1], -r[4]))
    return molecule_rows, informative_rows


def _informative_positions(rows, n_positions, config):
    # a SNP is informative when both alleles appear and the minor holds >= min_minor of the
    # called bases. no coverage floor: the MAF filter upstream already keeps only real SNPs.
    informative = []
    for i in range(n_positions):
        counts = Counter(r[2][i] for r in rows if r[2][i] not in ".-")
        total = sum(counts.values())
        if total < 1 or len(counts) < 2:
            continue
        if sorted(counts.values())[-2] / total >= config.min_minor:
            informative.append(i)
    return informative
