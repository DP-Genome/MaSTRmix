"""turning per-read SNP bases into an aligned pattern, one char per position."""

from mastrmix import motif
from mastrmix.read_prep.patterns import ANNOTATION, PREFIX, patterns
from tests.conftest import ROOT

PANEL = ROOT / "assets/panels/grand_panel_hg38.tsv"


def row(read_id, locus, ce, contig, snps, structure="Simple"):
    return (locus, read_id, contig, ce, structure, len(snps.split(";")) if snps else 0, snps)


def test_reads_at_a_locus_line_up_on_the_same_positions():
    # the pattern is positional, so column i means the same SNP for every read at the locus
    rows = [
        row("r1", "VWA", "16", "VWA_CE16_[TAGA]12", "200:A;100:G"),
        row("r2", "VWA", "16", "VWA_CE16_[TAGA]12", "100:T"),
    ]
    pattern_rows, legend = patterns(rows, PANEL)
    by_read = {r[0]: r[5] for r in pattern_rows}
    assert by_read["r1"] == "GA"  # positions sorted, 100 then 200
    assert by_read["r2"] == "T."  # saw 100, not covered at 200
    assert [(i, pos) for _l, i, pos, *_rest in legend] == [(0, 100), (1, 200)]


def test_a_position_the_read_does_not_have_is_a_dot():
    rows = [
        row("r1", "VWA", "16", "VWA_CE16_[TAGA]12", "100:A"),
        row("r2", "VWA", "16", "VWA_CE16_[TAGA]12", "200:C"),
    ]
    assert {r[5] for r in patterns(rows, PANEL)[0]} == {"A.", ".C"}


def test_the_motif_is_read_off_the_contig():
    rows = [row("r1", "D12S391", "18", "D12S391_CE18_[AGAT]11_[AGAC]6_AGAT", "")]
    assert patterns(rows, PANEL)[0][0][3] == "[AGAT]11_[AGAC]6_AGAT"


def test_an_unmapped_read_has_no_motif():
    rows = [row("r1", "VWA", "", "*", "", structure="Unmapped")]
    assert patterns(rows, PANEL)[0][0][3] == ""


def test_a_snp_annotation_on_the_contig_is_not_part_of_the_motif():
    # the Y references carry these; keeping them made the motif unparseable
    for contig, want in (
        ("DYS570_CE18_TTTC[18]_-27A>T", "TTTC[18]"),
        ("DYS439_CE9_AGAT[10]_+3AAAG>-", "AGAT[10]"),
        ("YGATAH4_CE11_TCTA[11]_-4C_A", "TCTA[11]"),
    ):
        assert ANNOTATION.sub("", PREFIX.sub("", contig)) == want


def test_an_inline_annotation_is_stripped_too():
    contig = "DYS389II_CE28_ATAG[1]AGGG[2][38T>C]GATA[11]"
    assert ANNOTATION.sub("", PREFIX.sub("", contig)) == "ATAG[1]AGGG[2]GATA[11]"


def test_blocks_after_an_annotation_are_not_silently_eaten():
    # no shipped contig is shaped like this, but a swapped reference could be. the annotation
    # stays on the name and the motif fails to parse, so the read comes out unknown instead of
    # carrying a truncated structure that looks real
    contig = "DYS570_CE18_[TTTC]18_-27A>T_[TTTC]2"
    left = ANNOTATION.sub("", PREFIX.sub("", contig))
    assert "[TTTC]2" in left
    assert motif.parse(left) is None


def test_loci_keep_their_own_position_order():
    rows = [
        row("r1", "VWA", "16", "VWA_CE16_[TAGA]12", "100:A"),
        row("r2", "TPOX", "8", "TPOX_CE8_[AATG]8", "900:C"),
    ]
    pattern_rows, legend = patterns(rows, PANEL)
    assert {r[0]: r[5] for r in pattern_rows} == {"r1": "A", "r2": "C"}
    assert {(loc, pos) for loc, _i, pos, *_r in legend} == {("VWA", 100), ("TPOX", 900)}


def test_legend_metadata_is_keyed_by_locus_as_well_as_position(tmp_path):
    # _load_panel_meta's comment carries the why; the panel spells vWA the way the kit does,
    # so the key has to fold case the way join does
    panel = tmp_path / "panel.tsv"
    panel.write_text(
        "locus\tchr_hg38\tpos_hg38\trsid\tref\talt\n"
        "vWA\tchr12\t100\trs1\tA\tG\n"
        "TPOX\tchr2\t100\trs2\tC\tT\n"
    )
    rows = [
        row("r1", "VWA", "16", "VWA_CE16_[TAGA]12", "100:A"),
        row("r2", "TPOX", "8", "TPOX_CE8_[AATG]8", "100:C"),
    ]
    legend = patterns(rows, panel)[1]
    assert {(loc, rsid, ref, alt) for loc, _i, _pos, rsid, ref, alt in legend} == {
        ("VWA", "rs1", "A", "G"),
        ("TPOX", "rs2", "C", "T"),
    }


def test_a_multi_allelic_site_keeps_every_rsid(tmp_path):
    # pins the rsid accumulation _load_panel_meta documents
    panel = tmp_path / "panel.tsv"
    panel.write_text(
        "locus\tchr_hg38\tpos_hg38\trsid\tref\talt\n"
        "VWA\tchr12\t100\trs1\tA\tG\n"
        "VWA\tchr12\t100\trs2\tA\tT\n"
    )
    rows = [row("r1", "VWA", "16", "VWA_CE16_[TAGA]12", "100:A")]
    assert patterns(rows, panel)[1] == [("VWA", 0, 100, "rs1,rs2", "A", "G,T")]
