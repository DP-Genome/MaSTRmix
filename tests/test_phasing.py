"""Building the flank haplotype: a position the read doesn't have is missing, not a value."""

from collections import Counter

from mixmastr.stages.phasing import _assign, _assign_by_ce, _compatible, _mismatches, phasing
from tests.conftest import default_config


def config(**overrides):
    return default_config(**overrides)


def rows_for(patterns, locus="AUT0", ce=15.0, structure="Simple"):
    # pattern_rows are (read_id, locus, ce, motif, structure, pattern)
    return [(f"r{i}", locus, ce, "", structure, p) for i, p in enumerate(patterns)]


def legend_for(n, locus="AUT0"):
    return [(locus, i, 1000 + i, f"rs{i}", "A", "T") for i in range(n)]


def test_a_read_missing_its_snp_is_shared_over_the_haplotypes_it_could_be():
    # 6 A and 2 T, plus one read whose only SNP came back as a deletion. that read is compatible
    # with both, so it goes 6:2, not into a third branch of its own
    counts = Counter({"A": 6, "T": 2, "-": 1})
    weights = _assign(counts, config(min_hap_support=0.0))
    assert weights["A"] == {"A": 1.0}
    assert weights["-"] == {"A": 0.75, "T": 0.25}


def test_a_partly_covered_read_only_goes_to_haplotypes_that_match_what_it_did_see():
    # the read saw a T at the first position, so it can't be either A haplotype however much
    # depth they hold
    counts = Counter({"AG": 50, "AC": 30, "TG": 15, "TC": 5, "T.": 8})
    weights = _assign(counts, config(min_hap_support=0.0))
    assert weights["T."] == {"TG": 0.75, "TC": 0.25}


def test_a_miscalled_base_goes_to_the_nearest_haplotype_not_a_branch_of_its_own():
    # G matches nothing, and one read out of 100 is a wrong base call rather than a third person
    counts = Counter({"AA": 60, "TA": 39, "GA": 1})
    weights = _assign(counts, config(min_hap_support=0.02))
    assert set(weights["GA"]) == {"AA", "TA"}
    assert weights["GA"]["AA"] == 60 / 99


def test_a_haplotype_under_the_support_floor_is_not_treated_as_real():
    counts = Counter({"A": 500, "T": 490, "G": 3})
    weights = _assign(counts, config(min_hap_support=0.01))
    assert set(weights) == {"A", "T", "G"}
    assert set(weights["G"]) == {"A", "T"}  # shared out, not kept as a third haplotype


def test_nothing_solid_means_leave_the_reads_alone():
    # every read is partial, so there is no real haplotype to marginalise onto
    counts = Counter({".": 5, "-": 3})
    weights = _assign(counts, config())
    assert weights == {".": {".": 1.0}, "-": {"-": 1.0}}


def test_compatibility_and_distance():
    assert _compatible("A.", "AG")
    assert _compatible("-G", "AG")
    assert not _compatible("TG", "AG")
    assert _mismatches("TG", "AG") == 1
    assert _mismatches("-G", "AG") == 0  # a gap isn't a mismatch


def test_phasing_conserves_reads():
    # marginalising moves reads between haplotypes, it must not create or lose any
    patterns = ["A", "A", "A", "T", "-", "."]
    molecule_rows, _informative = phasing(
        rows_for(patterns), legend_for(1), config(min_minor=0.05, min_hap_support=0.0)
    )
    assert sum(row[5] for row in molecule_rows) == len(patterns)
    assert {row[1] for row in molecule_rows} == {"A", "T"}  # no "." or "-" branch survives


def test_an_ambiguous_read_is_split_by_its_own_length_not_the_whole_locus():
    # AACT holds 90% of the locus but only 7% of CE14, which is the minor's allele. a read at
    # CE14 with no covered SNP belongs mostly to GTTC, and the locus-wide split sends it the
    # wrong way.
    counts = Counter({"AACT": 900, "GTTC": 100})
    by_ce = Counter(
        {
            ("AACT", 19.0): 890,
            ("GTTC", 19.0): 10,
            ("AACT", 14.0): 10,
            ("GTTC", 14.0): 90,
            ("....", 14.0): 20,
        }
    )
    weights = _assign_by_ce(counts, by_ce, config(min_hap_support=0.0))
    assert weights[("....", 14.0)] == {"AACT": 0.10, "GTTC": 0.90}


def test_a_length_with_nothing_called_falls_back_to_the_locus():
    counts = Counter({"AACT": 900, "GTTC": 100})
    by_ce = Counter({("AACT", 19.0): 900, ("GTTC", 19.0): 100, ("....", 30.0): 5})
    weights = _assign_by_ce(counts, by_ce, config(min_hap_support=0.0))
    assert weights[("....", 30.0)] == {"AACT": 0.90, "GTTC": 0.10}


def test_ce_conditional_splitting_still_conserves_reads():
    patterns = ["A", "A", "A", "A", "T", "T", "-", "."]
    molecule_rows, _informative = phasing(
        rows_for(patterns), legend_for(1), config(min_minor=0.05, min_hap_support=0.0)
    )
    assert sum(row[5] for row in molecule_rows) == len(patterns)
