"""Building the flank haplotype: a read is kept only when its bases pin it to one haplotype."""

from collections import Counter

from mastrmix.read_prep.phasing import (
    AMBIGUOUS,
    DISCORDANT,
    _assign,
    _compatible,
    _informative_positions,
    phasing,
)
from tests.conftest import default_config


def config(**overrides):
    return default_config(**overrides)


def rows_for(patterns, locus="AUT0", ce=15.0, structure="Simple"):
    # pattern_rows are (read_id, locus, ce, motif, structure, pattern)
    return [(f"r{i}", locus, ce, "", structure, p) for i, p in enumerate(patterns)]


def legend_for(n, locus="AUT0"):
    return [(locus, i, 1000 + i, f"rs{i}", "A", "T") for i in range(n)]


def test_a_read_that_saw_nothing_is_dropped_not_guessed():
    # the deletion is compatible with both A and T, so nothing pins it
    counts = Counter({"A": 6, "T": 2, "-": 1})
    assert _assign(counts, config(min_hap_support=0.0)) == {"A": "A", "T": "T", "-": AMBIGUOUS}


def test_a_partly_covered_read_is_kept_when_what_it_saw_is_enough():
    # the read saw a T at the first position, and only one real haplotype starts with T
    counts = Counter({"AG": 50, "AC": 30, "TG": 15, "T.": 8})
    assert _assign(counts, config(min_hap_support=0.0))["T."] == "TG"


def test_a_partly_covered_read_is_dropped_when_it_still_could_be_either():
    counts = Counter({"AG": 50, "AC": 30, "TG": 15, "TC": 5, "T.": 8})
    assert _assign(counts, config(min_hap_support=0.0))["T."] == AMBIGUOUS


def test_a_miscalled_base_is_dropped_rather_than_moved_to_the_nearest():
    # G agrees with no real haplotype, so it's a wrong base call rather than a third person
    counts = Counter({"AA": 60, "TA": 39, "GA": 1})
    assert _assign(counts, config(min_hap_support=0.02))["GA"] == DISCORDANT


def test_a_haplotype_under_the_support_floor_is_not_treated_as_real():
    counts = Counter({"A": 500, "T": 490, "G": 3})
    assigned = _assign(counts, config(min_hap_support=0.01))
    assert assigned["A"] == "A" and assigned["T"] == "T"
    assert assigned["G"] == DISCORDANT


def test_nothing_solid_means_leave_the_reads_alone():
    counts = Counter({".": 5, "-": 3})
    assert _assign(counts, config()) == {".": ".", "-": "-"}


def test_compatibility():
    assert _compatible("A.", "AG")
    assert _compatible("-G", "AG")
    assert not _compatible("TG", "AG")


def test_a_snp_exactly_on_the_min_minor_floor_is_informative():
    # rows are (ce, klass, allele, pattern) by this point. 1 T in 20 called bases is exactly
    # min_minor, and the cut is >=
    rows = [(15.0, "?", "?", "A")] * 19 + [(15.0, "?", "?", "T")]
    assert _informative_positions(rows, 1, config(min_minor=0.05)) == [0]
    assert _informative_positions(rows, 1, config(min_minor=0.051)) == []


def test_counts_stay_whole_and_the_drops_are_reported():
    # 4 A, 2 T, plus a deletion and an uncovered read - the last two could be either
    patterns = ["A", "A", "A", "A", "T", "T", "-", "."]
    molecule_rows, _informative, ambiguous, discordant = phasing(
        rows_for(patterns), legend_for(1), config(min_minor=0.05, min_hap_support=0.0)
    )
    assert all(isinstance(row[5], int) for row in molecule_rows)
    assert sum(row[5] for row in molecule_rows) == 6
    assert ambiguous == {"AUT0": 2} and discordant == {}
    assert {row[1] for row in molecule_rows} == {"A", "T"}


def test_a_locus_with_no_informative_snp_keeps_every_read():
    patterns = ["A", "A", "A", "-", "."]
    molecule_rows, informative, ambiguous, discordant = phasing(
        rows_for(patterns), legend_for(1), config(min_minor=0.99)
    )
    assert informative == []
    assert sum(row[5] for row in molecule_rows) == len(patterns)
    assert ambiguous == {} and discordant == {}


def test_the_haplotype_is_built_from_the_informative_columns_only():
    # position 1 never varies, so the haplotype string is positions 0 and 2 joined
    patterns = ["AGT"] * 5 + ["TGC"] * 5
    molecule_rows, informative, ambiguous, discordant = phasing(
        rows_for(patterns), legend_for(3), config(min_minor=0.05)
    )
    assert [row[1] for row in informative] == [0, 2]
    assert {row[1] for row in molecule_rows} == {"AT", "TC"}
    assert ambiguous == {} and discordant == {}


def test_an_unmapped_read_is_written_but_gets_no_vote():
    # the unmapped pair saw T against three mapped A - counting them would make the SNP informative
    rows = rows_for(["A", "A", "A"]) + [
        ("u0", "AUT0", "", "", "Simple", "T"),
        ("u1", "AUT0", "", "", "Simple", "T"),
    ]
    molecule_rows, informative, ambiguous, discordant = phasing(
        rows, legend_for(1), config(min_minor=0.05)
    )
    assert informative == []
    # still written, under hap "." with the empty ce intact, so the totals reconcile
    assert ("AUT0", ".", "?", "?", "", 2) in molecule_rows
    assert sum(row[5] for row in molecule_rows) == 5
    assert ambiguous == {} and discordant == {}


def test_a_miscall_and_a_straddler_are_counted_apart():
    # "A." fits both real haplotypes, the G in "AG" fits neither - one is expected ambiguity,
    # the other is a measured miscall, and blending them hid the second
    patterns = ["AT"] * 10 + ["AC"] * 10 + ["A.", "AG"]
    _molecules, _informative, ambiguous, discordant = phasing(
        rows_for(patterns), legend_for(2), config(min_minor=0.05, min_hap_support=0.05)
    )
    assert ambiguous == {"AUT0": 1}
    assert discordant == {"AUT0": 1}
