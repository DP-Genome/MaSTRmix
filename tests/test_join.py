"""joining the structure call and the flank SNP bases onto one row per read."""

from mastrmix.read_prep.join import join


def test_a_read_with_no_panel_snp_keeps_an_empty_field():
    classify_rows = [("TPOX", "r1", "TPOX_CE8_[AATG]8", "8", "Simple")]
    locus, read_id, contig, ce, structure, n_snps, snps = join(classify_rows, [])[0]
    assert (locus, read_id, ce, structure) == ("TPOX", "r1", "8", "Simple")
    assert (n_snps, snps) == (0, "")


def test_snp_bases_come_back_as_pos_colon_base_tokens():
    classify_rows = [("VWA", "r1", "VWA_CE16_[TAGA]12", "16", "Simple")]
    snp_rows = [
        ("VWA", "r1", "chr12", 5983970, "rs1", "A", "G", "A"),
        ("VWA", "r1", "chr12", 5984116, "rs2", "A", "T", "T"),
    ]
    row = join(classify_rows, snp_rows)[0]
    assert row[5] == 2
    assert row[6] == "5983970:A;5984116:T"


def test_the_locus_match_is_case_insensitive():
    # classify names the locus off the bam filename, flank_snps off the panel, and the two
    # sources don't always agree on case
    classify_rows = [("vwa", "r1", "VWA_CE16_[TAGA]12", "16", "Simple")]
    snp_rows = [("VWA", "r1", "chr12", 5983970, "rs1", "A", "G", "A")]
    assert join(classify_rows, snp_rows)[0][5] == 1


def test_a_snp_row_for_an_unclassified_read_is_dropped():
    # the structure call is the spine: a read that classify never saw can't become a molecule
    snp_rows = [("VWA", "ghost", "chr12", 5983970, "rs1", "A", "G", "A")]
    assert join([], snp_rows) == []


def test_every_classified_read_survives_the_join():
    classify_rows = [("VWA", f"r{i}", "VWA_CE16_[TAGA]12", "16", "Simple") for i in range(5)]
    assert len(join(classify_rows, [])) == 5
