"""per-read base at each flanking SNP: pileup the whole-genome bam at every panel SNP that
sits outside its STR repeat.

two quality gates, both off by default. they do filter - Q20 drops 14% of the observations here
and MAPQ 20 another 0.6% - but every setting gives the same calls, because min_hap_support
absorbs the same reads downstream anyway. worth having for a run where the mapping is dirtier
than this one.
"""

import os

import pysam

from mixmastr import loci


def load_str_spans(db_bed):
    # locus -> (start, end) of the STR repeat, so we can skip SNPs inside it.
    # bed as written: start is 0-based, end is 1-based, so the repeat covers the 1-based
    # positions start+1 through end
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
            # pos is 1-based, the span's start is 0-based, so a SNP at pos == start sits one base
            # to the left of the repeat and is a flank. <= counted it as inside and dropped it
            in_str = span and span[0] < int(pos) <= span[1]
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
                    # already holds amelogenin to a mapping-quality floor and this stage held none.
                    if read.mapping_quality < config.min_mapq:
                        continue
                    if pr.is_del or pr.is_refskip:
                        base = "-"
                    else:
                        base = read.query_sequence[pr.query_position]
                    rows.append((locus, read.query_name, chrom, pos, rsid, ref, alt, base))
    return rows
