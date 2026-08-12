"""per-read base at each flanking SNP: pileup the whole-genome bam at every panel SNP that
sits outside its STR repeat.

two quality gates, both off by default. they do filter - Q20 drops 14% of the observations here
and MAPQ 20 another 0.6% - but every setting gives the same calls, because min_hap_support
absorbs the same reads downstream anyway. worth having for a run where the mapping is dirtier
than this one.
"""

import os
import sys

import pysam

from mastrmix import loci
from mastrmix.io import BadInput

# a panel does not have to spell its columns the way this one does. first match wins.
CHROM_COLUMNS = ("chr_hg38", "chrom", "chr", "chromosome")
POS_COLUMNS = ("pos_hg38", "pos", "position", "start")


def load_str_spans(db_bed):
    # locus -> (start, end) of the STR repeat, so we can skip SNPs inside it.
    # bed as written: start is 0-based, end is 1-based, so the repeat covers the 1-based
    # positions start+1 through end
    spans = {}
    with open(db_bed) as handle:
        for number, line in enumerate(handle, 1):
            fields = line.rstrip("\n").split("\t")
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            if len(fields) < 4:
                raise BadInput(f"{db_bed} line {number}: need 4 columns, got {len(fields)}")
            try:
                spans[fields[3].upper()] = (int(fields[1]), int(fields[2]))
            except ValueError as bad:
                raise BadInput(f"{db_bed} line {number}: {bad}") from bad
    if not spans:
        raise BadInput(f"{db_bed} defines no loci")
    return spans


def _column(col, names, path):
    for name in names:
        if name in col:
            return col[name]
    raise BadInput(f"{path}: no column named any of {names}, found {sorted(col)}")


def load_flank_snps(panel_path, spans, config):
    # panel SNPs kept as flanks only: outside the repeat, above the MAF floor, one entry per site
    snps, seen = [], {}
    missing_span = set()
    with open(panel_path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        col = {name: i for i, name in enumerate(header)}
        if "locus" not in col:
            raise BadInput(f"{panel_path}: no 'locus' column, found {sorted(col)}")
        chrom_at = _column(col, CHROM_COLUMNS, panel_path)
        pos_at = _column(col, POS_COLUMNS, panel_path)
        maf_at = col.get("MAF_global")
        if maf_at is None:
            raise BadInput(f"{panel_path}: no 'MAF_global' column, found {sorted(col)}")
        for line in handle:
            f = line.rstrip("\n").split("\t")
            locus = f[col["locus"]]
            chrom, pos = f[chrom_at], f[pos_at]
            span = spans.get(locus.upper())
            if span is None:
                # with no repeat coordinates there is no way to tell a flank from an in-repeat
                # site, and keeping them silently put STR-internal SNPs into the haplotype
                missing_span.add(locus)
                continue
            # pos is 1-based, the span's start is 0-based, so a SNP at pos == start sits one base
            # to the left of the repeat and is a flank. <= counted it as inside and dropped it
            in_str = span[0] < int(pos) <= span[1]
            maf_ok = float(f[maf_at]) >= config.min_maf
            if loci.is_excluded(locus) or in_str or not maf_ok:
                continue
            ref = f[col["ref"]] if "ref" in col else "."
            alt = f[col["alt"]] if "alt" in col else "."
            prior = seen.get((chrom, pos))
            if prior is not None:
                kept = snps[prior]
                # the panel writes a multi-allelic site as one row per alt, so a repeat of the
                # same site folds its alt into the kept row. a cross-locus repeat (the DYS389I/II
                # overlap) is a different claim on the position, and the first one keeps it
                same_site = kept[0] == locus and kept[4] == ref
                if same_site and alt != "." and alt not in kept[5].split(","):
                    snps[prior] = kept[:5] + (alt if kept[5] == "." else f"{kept[5]},{alt}",)
                continue
            seen[(chrom, pos)] = len(snps)
            snps.append(
                (locus, chrom, int(pos), f[col["rsid"]] if "rsid" in col else ".", ref, alt)
            )
    if missing_span:
        print(
            f"{len(missing_span)} panel loci have no row in the bed and were skipped: "
            f"{sorted(missing_span)[:5]}",
            file=sys.stderr,
        )
    return snps


def flank_snps(genome_bam, panel_path, db_bed, config):
    """one row per read at each flank SNP: (locus, read_id, chrom, pos, rsid, ref, alt, base)."""
    spans = load_str_spans(db_bed)
    snps = load_flank_snps(panel_path, spans, config)

    # this stage feeds the whole molecule method, so a missing or unindexed bam gets a clear
    # error rather than a cryptic pysam one - there's no sensible way to carry on here.
    if not os.path.exists(genome_bam):
        raise BadInput(f"genome bam not found: {genome_bam}")

    rows = []
    with pysam.AlignmentFile(genome_bam, "rb") as bam:
        if not bam.has_index():
            raise BadInput(f"genome bam has no index; run: samtools index {genome_bam}")
        absent = set()
        bam_references = bam.references
        for locus, chrom, pos, rsid, ref, alt in snps:
            if chrom not in bam_references:
                # a panel naming contigs "1" against a bam naming them "chr1" matches nothing, and
                # the whole SNP axis disappears without a word. count it and complain below.
                absent.add(chrom)
                continue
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
                    # pysam's default pileup flag_filter already drops secondary, duplicate and
                    # qc-fail reads; supplementary alignments are the one class it lets through
                    if read.is_supplementary:
                        continue
                    # a read that barely places here can't say anything about the haplotype. qc
                    # already holds amelogenin to a mapping-quality floor and this stage held none.
                    if read.mapping_quality < config.min_mapq:
                        continue
                    if pr.is_del or pr.is_refskip:
                        base = "-"
                    else:
                        base = read.query_sequence[pr.query_position]
                        # a base that is neither allele is a miscall, not a third allele. calling
                        # it missing costs that one position; leaving it in cost the whole read,
                        # because phasing drops a haplotype matching nothing. the shipped panels
                        # write a multi-allelic site as one row per alt; the split accepts a
                        # panel that joins its alts vcf style instead.
                        if ref != "." and base != ref and base not in alt.split(","):
                            base = "."
                    rows.append((locus, read.query_name, chrom, pos, rsid, ref, alt, base))
    if absent and len(absent) == len({chrom for _l, chrom, *_rest in snps}):
        raise BadInput(
            f"none of the panel's contigs are in {genome_bam} ({sorted(absent)[:3]} vs "
            f"{list(bam_references)[:3]}); the panel and the bam use different naming"
        )
    if absent:
        print(
            f"{len(absent)} panel contigs absent from the bam: {sorted(absent)[:5]}",
            file=sys.stderr,
        )
    return rows
