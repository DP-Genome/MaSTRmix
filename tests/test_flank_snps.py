"""Reading the flank SNPs: which panel sites count as flanks, and which reads get to speak.

The bam is built here rather than committed. It is a dozen reads over one made-up contig, which
is quicker to read than a binary fixture and cannot drift away from what the tests claim is in it.
"""

import pysam
import pytest

from mastrmix import loci
from mastrmix.read_prep.flank_snps import flank_snps, load_flank_snps, load_str_spans
from tests.conftest import default_config

# the repeat sits at bed 200-260, so in 1-based terms it covers 201 through 260
SPAN_START, SPAN_END = 200, 260
CONTIG, LENGTH = "chr1", 1000


def config(**overrides):
    return default_config(**overrides)


def bed(tmp_path, locus="AUT0"):
    path = tmp_path / "DB.bed"
    path.write_text(f"{CONTIG}\t{SPAN_START}\t{SPAN_END}\t{locus}\n")
    return str(path)


def panel(tmp_path, rows):
    """rows are (locus, pos, maf) - the columns load_flank_snps actually reads."""
    path = tmp_path / "panel.tsv"
    header = "locus\tchr_hg38\tpos_hg38\tMAF_global\trsid\tref\talt\n"
    body = "".join(f"{lo}\t{CONTIG}\t{pos}\t{maf}\trs{pos}\tA\tT\n" for lo, pos, maf in rows)
    path.write_text(header + body)
    return str(path)


def make_bam(tmp_path, reads, index=True, contig=CONTIG):
    """reads are (name, flag, start, cigar, sequence, mapq), with per-base qualities as an
    optional seventh field (Q40 throughout otherwise). Coordinate order is the caller's job."""
    path = tmp_path / "genome.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": LENGTH}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for name, flag, start, cigar, sequence, mapq, *quals in reads:
            record = pysam.AlignedSegment()
            record.query_name = name
            record.query_sequence = sequence
            record.flag = flag
            record.reference_id = 0
            record.reference_start = start
            record.mapping_quality = mapq
            record.cigartuples = cigar
            record.query_qualities = quals[0] if quals else [40] * len(sequence)
            out.write(record)
    if index:
        pysam.index(str(path))
    return str(path)


def spanning(name, base, flag=0, mapq=60, start=100):
    # 60 matched bases from 0-based 100, so the read covers 1-based 101 through 160. `base` lands
    # at 1-based 150.
    sequence = "A" * 49 + base + "A" * 10
    return (name, flag, start, [(0, len(sequence))], sequence, mapq)


def bases_at(rows, pos=150):
    return sorted(row[7] for row in rows if row[3] == pos)


# --- which panel sites count as flanks ---


def test_the_bed_span_is_read_as_written(tmp_path):
    assert load_str_spans(bed(tmp_path)) == {"AUT0": (SPAN_START, SPAN_END)}


def test_a_snp_on_the_base_before_the_repeat_is_a_flank(tmp_path):
    # bed starts are 0-based and pos is 1-based, so 1-based 200 is the base before a repeat that
    # starts at bed 200. counting it as inside dropped a usable SNP at D1S1656.
    spans = load_str_spans(bed(tmp_path))
    kept = load_flank_snps(panel(tmp_path, [("AUT0", SPAN_START, 0.3)]), spans, config())
    assert [snp[2] for snp in kept] == [SPAN_START]


def test_a_snp_on_the_first_repeat_base_is_inside(tmp_path):
    spans = load_str_spans(bed(tmp_path))
    assert load_flank_snps(panel(tmp_path, [("AUT0", SPAN_START + 1, 0.3)]), spans, config()) == []


def test_a_snp_on_the_last_repeat_base_is_inside(tmp_path):
    spans = load_str_spans(bed(tmp_path))
    assert load_flank_snps(panel(tmp_path, [("AUT0", SPAN_END, 0.3)]), spans, config()) == []


def test_a_snp_past_the_repeat_is_a_flank(tmp_path):
    spans = load_str_spans(bed(tmp_path))
    kept = load_flank_snps(panel(tmp_path, [("AUT0", SPAN_END + 1, 0.3)]), spans, config())
    assert [snp[2] for snp in kept] == [SPAN_END + 1]


def test_a_site_under_the_maf_floor_is_dropped(tmp_path):
    spans = load_str_spans(bed(tmp_path))
    rows = [("AUT0", 100, 0.3), ("AUT0", 110, 0.01)]
    kept = load_flank_snps(panel(tmp_path, rows), spans, config(min_maf=0.05))
    assert [snp[2] for snp in kept] == [100]


def test_a_position_listed_twice_is_only_taken_once(tmp_path):
    # the same row twice must not double the site or its alt - an alt joins only when it is new
    spans = load_str_spans(bed(tmp_path))
    rows = [("AUT0", 100, 0.3), ("AUT0", 100, 0.3)]
    kept = load_flank_snps(panel(tmp_path, rows), spans, config())
    assert [(snp[2], snp[5]) for snp in kept] == [(100, "T")]


def test_an_excluded_locus_contributes_nothing(tmp_path):
    spans = load_str_spans(bed(tmp_path))
    excluded = sorted(loci.EXCLUDE)[0]
    kept = load_flank_snps(panel(tmp_path, [(excluded, 100, 0.3)]), spans, config())
    assert kept == []


# --- which reads get to speak ---


def test_a_missing_bam_says_so_rather_than_failing_inside_pysam(tmp_path):
    with pytest.raises(RuntimeError, match="genome bam not found"):
        flank_snps(str(tmp_path / "nope.bam"), panel(tmp_path, []), bed(tmp_path), config())


def test_an_unindexed_bam_says_which_command_fixes_it(tmp_path):
    bam = make_bam(tmp_path, [spanning("r1", "T")], index=False)
    with pytest.raises(RuntimeError, match="samtools index"):
        flank_snps(bam, panel(tmp_path, [("AUT0", 150, 0.3)]), bed(tmp_path), config())


def test_each_read_reports_its_own_base(tmp_path):
    bam = make_bam(tmp_path, [spanning("r1", "T"), spanning("r2", "A"), spanning("r3", "T")])
    rows = flank_snps(bam, panel(tmp_path, [("AUT0", 150, 0.3)]), bed(tmp_path), config())
    assert bases_at(rows) == ["A", "T", "T"]


def test_secondary_and_supplementary_alignments_do_not_vote(tmp_path):
    # one read, one voice, or a read that maps twice counts twice toward the haplotype
    reads = [spanning("r1", "T"), spanning("r2", "A", flag=0x100), spanning("r3", "A", flag=0x800)]
    bam = make_bam(tmp_path, reads)
    rows = flank_snps(bam, panel(tmp_path, [("AUT0", 150, 0.3)]), bed(tmp_path), config())
    assert bases_at(rows) == ["T"]


def test_a_read_below_the_mapping_quality_floor_is_skipped(tmp_path):
    bam = make_bam(tmp_path, [spanning("r1", "T", mapq=60), spanning("r2", "A", mapq=5)])
    rows = flank_snps(
        bam, panel(tmp_path, [("AUT0", 150, 0.3)]), bed(tmp_path), config(min_mapq=20)
    )
    assert bases_at(rows) == ["T"]


def test_the_floor_is_off_by_default(tmp_path):
    # no override here - the claim is about the shipped default
    bam = make_bam(tmp_path, [spanning("r1", "T", mapq=60), spanning("r2", "A", mapq=5)])
    rows = flank_snps(bam, panel(tmp_path, [("AUT0", 150, 0.3)]), bed(tmp_path), config())
    assert bases_at(rows) == ["A", "T"]


def test_a_base_below_the_quality_floor_leaves_no_row_at_that_site(tmp_path):
    # pysam filters the base out of the column itself, so the read leaves no row here at all -
    # not a "." like a miscall or a "-" like a deletion, but the same as never covering the site
    low = ("r2", 0, 100, [(0, 60)], "A" * 60, 60, [40] * 49 + [5] + [40] * 10)
    bam = make_bam(tmp_path, [spanning("r1", "T"), low])
    rows = flank_snps(
        bam, panel(tmp_path, [("AUT0", 150, 0.3)]), bed(tmp_path), config(min_baseq=20)
    )
    assert bases_at(rows) == ["T"]


def test_a_deleted_base_is_recorded_as_a_deletion_not_a_call(tmp_path):
    # a deletion is missing data, and phasing treats it as such. reading it as a base would put
    # the read in a haplotype of its own.
    sequence = "A" * 59
    deleted = ("r1", 0, 100, [(0, 49), (2, 1), (0, 10)], sequence, 60)
    bam = make_bam(tmp_path, [deleted])
    rows = flank_snps(bam, panel(tmp_path, [("AUT0", 150, 0.3)]), bed(tmp_path), config())
    assert bases_at(rows) == ["-"]


def test_a_panel_that_shares_no_contig_with_the_bam_is_an_error(tmp_path):
    # a panel naming contigs "1" against a bam naming them "chr1" matches nothing, and the whole
    # SNP axis used to disappear with no message. one absent contig is normal; all of them is not.
    bam = make_bam(tmp_path, [spanning("r1", "T")], contig="chr9")
    with pytest.raises(RuntimeError, match="different naming"):
        flank_snps(bam, panel(tmp_path, [("AUT0", 150, 0.3)]), bed(tmp_path), config())


def test_a_base_that_is_neither_ref_nor_alt_is_recorded_as_missing(tmp_path):
    # a miscall is not a third allele. treating it as one cost the whole read downstream, because
    # phasing drops a haplotype that matches nothing real.
    bam = make_bam(tmp_path, [spanning("r1", "T"), spanning("r2", "G")])
    rows = flank_snps(bam, panel(tmp_path, [("AUT0", 150, 0.3)]), bed(tmp_path), config())
    assert bases_at(rows) == [".", "T"]


def test_a_panel_locus_with_no_bed_row_is_skipped_not_guessed(tmp_path):
    # with no repeat coordinates there is no way to tell a flank from an in-repeat site
    spans = load_str_spans(bed(tmp_path))
    kept = load_flank_snps(panel(tmp_path, [("NOSUCH", 100, 0.3)]), spans, config())
    assert kept == []


def test_a_real_alt_at_a_multi_allelic_site_is_kept(tmp_path):
    # only this synthetic panel exercises the comma split
    path = tmp_path / "panel.tsv"
    path.write_text(
        "locus\tchr_hg38\tpos_hg38\tMAF_global\trsid\tref\talt\n"
        f"AUT0\t{CONTIG}\t150\t0.3\trs150\tA\tT,G\n"
    )
    bam = make_bam(tmp_path, [spanning("r1", "T"), spanning("r2", "G"), spanning("r3", "C")])
    rows = flank_snps(bam, str(path), bed(tmp_path), config())
    assert bases_at(rows) == [".", "G", "T"]  # T and G are both real alts, C is the miscall


def test_a_multi_allelic_site_keeps_every_alt_that_clears_the_floor(tmp_path):
    # the shipped panel writes one row per alt. before the merge only the first row survived,
    # and a read carrying the second alt was recorded as a miscall
    path = tmp_path / "panel.tsv"
    path.write_text(
        "locus\tchr_hg38\tpos_hg38\tMAF_global\trsid\tref\talt\n"
        f"AUT0\t{CONTIG}\t150\t0.3\trs150\tA\tT\n"
        f"AUT0\t{CONTIG}\t150\t0.2\trs150\tA\tG\n"
    )
    snps = load_flank_snps(str(path), load_str_spans(bed(tmp_path)), config())
    assert [(s[0], s[2], s[5]) for s in snps] == [("AUT0", 150, "T,G")]
    bam = make_bam(tmp_path, [spanning("r1", "G")])
    assert bases_at(flank_snps(bam, str(path), bed(tmp_path), config())) == ["G"]


def test_a_second_alt_below_the_maf_floor_stays_out(tmp_path):
    # the floor gates each alt on its own frequency, merged or not
    path = tmp_path / "panel.tsv"
    path.write_text(
        "locus\tchr_hg38\tpos_hg38\tMAF_global\trsid\tref\talt\n"
        f"AUT0\t{CONTIG}\t150\t0.3\trs150\tA\tT\n"
        f"AUT0\t{CONTIG}\t150\t0.001\trs150\tA\tG\n"
    )
    snps = load_flank_snps(str(path), load_str_spans(bed(tmp_path)), config())
    assert [s[5] for s in snps] == ["T"]


def test_a_cross_locus_repeat_keeps_its_first_claim(tmp_path):
    # the y panel lists the DYS389I/II overlap under both loci - that is two claims on one
    # position, not one site's alts, so nothing merges
    bedpath = tmp_path / "DB.bed"
    bedpath.write_text(
        f"{CONTIG}\t{SPAN_START}\t{SPAN_END}\tAUT0\n{CONTIG}\t{SPAN_START}\t{SPAN_END}\tAUT1\n"
    )
    path = tmp_path / "panel.tsv"
    path.write_text(
        "locus\tchr_hg38\tpos_hg38\tMAF_global\trsid\tref\talt\n"
        f"AUT0\t{CONTIG}\t150\t0.3\trs150\tA\tT\n"
        f"AUT1\t{CONTIG}\t150\t0.3\trs150\tA\tG\n"
    )
    snps = load_flank_snps(str(path), load_str_spans(str(bedpath)), config())
    assert [(s[0], s[5]) for s in snps] == [("AUT0", "T")]
