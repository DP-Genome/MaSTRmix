"""per-read base at each flanking SNP: pileup the whole-genome bam at every panel SNP that
sits outside its STR repeat.

two quality gates, and they only started being worth anything once phasing learned to treat a
missing position as missing. before that, dropping a low-quality base just moved the read from
one wrong haplotype to another - pysam leaves the position uncovered, patterns writes ".", and
that used to be its own branch. now the read is shared over the haplotypes it could still be, so
a dropped base costs nothing and removes a wrong call.
"""

import os

import pysam

from mixmastr import loci


def load_str_spans(db_bed):
    # locus -> (start, end) of the STR repeat, so we can skip SNPs inside it
    spans = {}
    with open(db_bed) as handle:
        for line in handle:
            chrom, start, end, locus = line.rstrip("\n").split("\t")[:4]
            spans[locus.upper()] = (int(start), int(end))
    return spans


def load_flank_snps(panel_path, spans, config):
    # panel SNPs kept as flanks only: outside the repeat, above the MAF floor, one per position
    snps, seen = [], set()
    with open(panel_path) as handle:
        col = {name: i for i, name in enumerate(handle.readline().rstrip("\n").split("\t"))}
        for line in handle:
            f = line.rstrip("\n").split("\t")
            locus = f[col["locus"]]
            chrom, pos = f[col["chr_hg38"]], f[col["pos_hg38"]]
            span = spans.get(locus.upper())
            in_str = span and span[0] <= int(pos) <= span[1]
            maf_ok = float(f[col["MAF_global"]]) >= config.min_maf
            if locus in loci.EXCLUDE or in_str or not maf_ok or (chrom, pos) in seen:
                continue
            seen.add((chrom, pos))
            snps.append((locus, chrom, int(pos), f[col["rsid"]], f[col["ref"]], f[col["alt"]]))
    return snps


def flank_snps(genome_bam, panel_path, db_bed, config):
    """one row per read at each flank SNP: (locus, read_id, chrom, pos, rsid, ref, alt, base)."""
    spans = load_str_spans(db_bed)
    snps = load_flank_snps(panel_path, spans, config)

    # this stage feeds the whole molecule method, so if the bam is missing or unindexed I want
    # a clear error rather than a cryptic pysam one - there's no sensible way to carry on here.
    if not os.path.exists(genome_bam):
        raise RuntimeError(f"genome bam not found: {genome_bam}")

    rows = []
    with pysam.AlignmentFile(genome_bam, "rb") as bam:
        if not bam.has_index():
            raise RuntimeError(f"genome bam has no index; run: samtools index {genome_bam}")
        for locus, chrom, pos, rsid, ref, alt in snps:
            if chrom not in bam.references:
                continue  # this SNP's contig isn't in the bam, skip it instead of crashing
            pileup = bam.pileup(
                chrom,
                pos - 1,
                pos,
                truncate=True,
                min_base_quality=config.min_baseq,
                max_depth=1_000_000,
            )
            for column in pileup:
                for pr in column.pileups:
                    read = pr.alignment
                    if read.is_secondary or read.is_supplementary:
                        continue
                    # a read that barely places here can't say anything about the haplotype. qc
                    # already holds amelogenin to AMEL_MIN_MAPQ and this stage held nothing.
                    if read.mapping_quality < config.min_mapq:
                        continue
                    if pr.is_del or pr.is_refskip:
                        base = "-"
                    else:
                        base = read.query_sequence[pr.query_position]
                    rows.append((locus, read.query_name, chrom, pos, rsid, ref, alt, base))
    return rows
