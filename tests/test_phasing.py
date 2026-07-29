"""Building the flank haplotype: a position the read doesn't have is missing, not a value."""

from collections import Counter

from mixmastr.stages.phasing import _assign, _compatible, _mismatches, phasing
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
    assert sum(row[4] for row in molecule_rows) == len(patterns)
    assert {row[1] for row in molecule_rows} == {"A", "T"}  # no "." or "-" branch survives
