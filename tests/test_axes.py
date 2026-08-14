"""The structure-axis measurement: it has to read the full motif, not the coarse label."""

from mastrmix.sample_analysis.axes import axis_table, motif_from_contig


def test_motif_is_read_off_the_contig_name():
    assert motif_from_contig("D12S391_CE18_[AGAT]11_[AGAC]6_AGAT") == "[AGAT]11_[AGAC]6_AGAT"
    assert motif_from_contig("D1S1656_CE12_CCTA_[TCTA]11") == "CCTA_[TCTA]11"
    # None, not "": an empty string went into the motif counter as a motif of its own, so a panel
    # whose contigs are named differently came out as one motif holding all the depth
    assert motif_from_contig("*") is None  # unmapped
    assert motif_from_contig("something_unparseable") is None


def test_axis_table_counts_distinct_motifs_at_the_modal_length():
    # two motifs at CE12 that the catalogue puts under the same label. counting them as two is
    # the point - otherwise a locus with nothing to separate looks the same as one where the
    # difference is there and we're dropping it.
    rows = [
        ("D1S1656", "r1", "D1S1656_CE12_CCTA_[TCTA]11", "12", "Simple"),
        ("D1S1656", "r2", "D1S1656_CE12_CCTA_[TCTA]11", "12", "Simple"),
        ("D1S1656", "r3", "D1S1656_CE12_CCTA_[TCTA]11", "12", "Simple"),
        ("D1S1656", "r4", "D1S1656_CE12_[TCTA]12", "12", "Simple"),
        ("D1S1656", "r5", "D1S1656_CE16_CCTA_[TCTA]15", "16", "Simple"),
    ]
    (row,) = axis_table(rows)
    locus, reads, modal_ce, at_modal, motifs_here, top_share, motifs_total, kinds, top, _bad = row
    assert (locus, reads, modal_ce, at_modal) == ("D1S1656", 5, "12", 4)
    assert motifs_here == 2  # one structure type by the label, two by the motif
    assert top_share == 0.75
    assert motifs_total == 3
    assert kinds == 1
    assert top == "CCTA_[TCTA]11"


def test_a_contig_that_does_not_parse_is_counted_as_unparsed_not_as_a_motif():
    rows = [
        ("TPOX", "r1", "TPOX_CE8_[AATG]8", "8", "Simple"),
        ("TPOX", "r2", "some_other_naming_scheme", "8", "Simple"),
    ]
    (row,) = axis_table(rows)
    assert row[4] == 1  # one motif at the modal length, not two
    assert row[9] == 1  # and the other read is on the record as unparsed


def test_unmapped_reads_are_not_counted():
    rows = [
        ("TPOX", "r1", "TPOX_CE8_[AATG]8", "8", "Simple"),
        ("TPOX", "r2", "*", "", "Unmapped"),
    ]
    (row,) = axis_table(rows)
    assert row[1] == 1  # the unmapped read has no length, so it isn't a read at any of them


def test_a_mapped_read_on_a_ce_less_contig_is_counted_unparsed_not_dropped():
    # classify hands over ce="" both for unmapped reads and for contigs with no CE token. only
    # the first kind is nothing; the second is a catalogue the grammar cannot read, and it has
    # to surface in the report rather than thin it out
    rows = [
        ("VWA", "r1", "WEIRD_NAME", "", "Simple"),
        ("VWA", "r2", "*", "", "Simple"),
        ("D1S1656", "r3", "D1S1656_CE12_[TCTA]12", "12", "Simple"),
    ]
    table = axis_table(rows)
    assert [row[0] for row in table] == ["D1S1656", "VWA"]
    vwa = table[1]
    assert vwa[1] == 0  # no read carried a length
    assert vwa[9] == 1  # the mapped CE-less read, counted; the unmapped one stays dropped


def test_an_all_unparsed_locus_still_reports_its_structure_labels():
    # the zero row used to hardcode structure_types_total = 0, but classify labelled every one
    # of these reads, and the column claims to count those labels with no carve-out
    rows = [
        ("VWA", "r1", "WEIRD_NAME", "", "Simple"),
        ("VWA", "r2", "OTHER_WEIRD_NAME", "", "Compound"),
    ]
    (row,) = axis_table(rows)
    assert row[7] == 2  # both labels counted even though nothing parsed
    assert row[9] == 2  # and both reads are on the record as unparsed


def test_a_modal_ce_tie_does_not_depend_on_read_order():
    # equal depth at two lengths took whichever CE minimap2 happened to emit first; the report
    # has to be a function of the data, so a tie takes the smaller CE from either order
    rows = [
        ("TPOX", "r1", "TPOX_CE8_[AATG]8", "8", "Simple"),
        ("TPOX", "r2", "TPOX_CE11_[AATG]11", "11", "Simple"),
    ]
    assert axis_table(rows)[0][2] == "8"
    assert axis_table(rows[::-1])[0][2] == "8"
