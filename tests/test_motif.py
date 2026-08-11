"""Taking a motif apart: one parse, two keys, and the stutter lattice."""

import pytest

from mastrmix import motif


def test_parses_the_bracketed_unit_spelling():
    assert motif.parse("[AGAT]11_[AGAC]6_AGAT") == [("AGAT", 11), ("AGAC", 6), ("AGAT", 1)]


def test_parses_the_bracketed_count_spelling():
    # the Y loci in the catalogue are written the other way round, and run together
    assert motif.parse("AGAGAT[10]ATAGAG[2]AGAT[1]") == [
        ("AGAGAT", 10),
        ("ATAGAG", 2),
        ("AGAT", 1),
    ]


def test_empty_brackets_are_a_spacer_not_a_block():
    assert motif.parse("ATAG[1]ACAG[3][]GATA[11]") == [("ATAG", 1), ("ACAG", 3), ("GATA", 11)]


def test_unparseable_motifs_come_back_as_none():
    assert motif.parse("") is None
    assert motif.parse("*") is None


def test_the_class_drops_the_counts_so_stutter_stays_in_its_branch():
    parent = motif.parse("[AGAT]11_[AGAC]6_AGAT")
    stutter = motif.parse("[AGAT]10_[AGAC]6_AGAT")
    assert motif.structure_class(parent) == motif.structure_class(stutter) == "AGATn_AGACn_AGATn"
    # but they are different alleles, which is the whole point of keeping both keys
    assert motif.allele(parent) != motif.allele(stutter)


def test_the_class_separates_genuinely_different_patterns():
    a = motif.structure_class(motif.parse("[AGAT]11_[AGAC]6_AGAT"))
    b = motif.structure_class(motif.parse("[AGAT]10_[AGAC]8"))
    assert a != b


def test_two_spellings_of_one_allele_give_one_atom():
    assert motif.allele(motif.parse("AGAT[11]AGAC[6]")) == motif.allele(
        motif.parse("[AGAT]11_[AGAC]6")
    )


def test_repeats_recovers_the_ce():
    assert motif.repeats(motif.parse("[AGAT]11_[AGAC]6_AGAT")) == 18


def test_a_compound_repeat_has_more_than_one_stutter_product():
    # both of these are real D12S391 CE17 entries, so the CE18 parent throws stutter at both
    parent = motif.parse("[AGAT]11_[AGAC]6_AGAT")
    got = {motif.allele(list(blocks)): weight for blocks, weight in motif.neighbours(parent, -1)}
    assert got == {
        "[AGAT]10_[AGAC]6_[AGAT]1": 11.0,  # the longer block slips more often
        "[AGAT]11_[AGAC]5_[AGAT]1": 6.0,
    }


def test_a_block_never_drops_below_one_repeat():
    # losing the last copy would change the pattern, not the count, so it isn't stutter
    parent = motif.parse("[AGAT]11_[AGAC]6_AGAT")
    assert all(motif.repeats(list(b)) == 17 for b, _w in motif.neighbours(parent, -1))
    assert len(motif.neighbours(parent, -1)) == 2  # the trailing AGAT is at one, so it can't drop


def test_forward_stutter_goes_the_other_way():
    parent = motif.parse("[AGAT]11_[AGAC]6_AGAT")
    assert all(motif.repeats(list(b)) == 19 for b, _w in motif.neighbours(parent, 1))
    assert len(motif.neighbours(parent, 1)) == 3  # any block can gain one


def test_the_whole_shipped_catalogue_parses():
    import glob

    rows, bad = 0, []
    for path in glob.glob("assets/database/loci/*_Structure_Variant.tsv"):
        for line in open(path).readlines()[1:]:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 4 or fields[0] == "Locus":
                continue
            rows += 1
            if motif.parse(fields[1]) is None:
                bad.append(fields[1])
    assert rows > 900, f"expected the full catalogue, saw {rows} rows"
    assert not bad, f"{len(bad)} motifs did not parse, e.g. {bad[:3]}"


def test_the_underscore_is_a_block_separator():
    # TAGA_CAGA_TAGA is three one-copy blocks. running them together first reads them as a
    # single twelve-base unit, which is what it used to do.
    blocks = motif.parse("[TAGA]3_TGGA_[TAGA]3_[CAGA]4_TAGA_CAGA_TAGA")
    assert blocks == [
        ("TAGA", 3),
        ("TGGA", 1),
        ("TAGA", 3),
        ("CAGA", 4),
        ("TAGA", 1),
        ("CAGA", 1),
        ("TAGA", 1),
    ]
    assert motif.repeats(blocks) == 14  # the CE the catalogue gives this allele


def test_adjacent_bare_units_stay_separate():
    assert motif.parse("TCTA_TCTG_[TCTA]10") == [("TCTA", 1), ("TCTG", 1), ("TCTA", 10)]
    assert motif.repeats(motif.parse("TCTA_TCTG_[TCTA]10")) == 12


def test_a_partial_repeat_becomes_the_decimal():
    # CE15.2 is fifteen whole repeats and two bases over
    blocks = motif.parse("TCTA_[TCTG]3_TC_[TCTA]11")
    assert motif.repeats(blocks) == pytest.approx(15.2)


def test_repeats_matches_the_catalogue_where_the_naming_is_plain():
    # 29 of 44 loci name the allele straight off the blocks; the rest carry a constant offset
    # because the designation counts only the variable region
    import glob
    from collections import defaultdict

    offsets = defaultdict(set)
    for path in glob.glob("assets/database/loci/*_Structure_Variant.tsv"):
        for line in open(path).readlines()[1:]:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or f[0] == "Locus":
                continue
            blocks = motif.parse(f[1])
            if not blocks:
                continue
            try:
                offsets[f[0]].add(round(motif.repeats(blocks) - float(f[2]), 1))
            except ValueError:
                pass
    exact = [locus for locus, seen in offsets.items() if seen == {0.0}]
    assert len(exact) >= 29, f"only {len(exact)} loci agree exactly"
