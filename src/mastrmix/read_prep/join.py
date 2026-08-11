"""join structure + flank SNPs into one identity row per read."""

from collections import defaultdict


def join(classify_rows, snp_rows):
    """one identity row per classified read: (locus, read_id, contig, CE, structure, n_snps, snps).

    rows are passed in directly rather than globbed for the "latest" run. a read that spans
    no panel SNP keeps an empty SNP field.
    """
    # structure call per read. a duplicated (locus, read_id) row collapses last-wins, which
    # classify's primary-only filter keeps off clean input
    struct = {}
    for locus, read_id, contig, ce, structure in classify_rows:
        struct[(locus.upper(), read_id)] = (locus, contig, ce, structure)

    # flank-SNP bases per read, as pos:base tokens (chrom/rsid/ref/alt aren't needed here)
    snps = defaultdict(list)
    for locus, read_id, _chrom, pos, _rsid, _ref, _alt, base in snp_rows:
        snps[(locus.upper(), read_id)].append(f"{pos}:{base}")

    rows = []
    for (locus_upper, read_id), (locus, contig, ce, structure) in struct.items():
        read_snps = snps.get((locus_upper, read_id), [])
        rows.append((locus, read_id, contig, ce, structure, len(read_snps), ";".join(read_snps)))
    return rows
