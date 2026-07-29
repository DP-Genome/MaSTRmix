import pytest

from mixmastr.stutter import LocusStutter, StutterModel


def model():
    return StutterModel({"TEST": LocusStutter(0.10, 0.05, 0.0, 0.0, 9)})


def test_peel_collapses_stutter_into_the_allele():
    molecules = [
        ("A", "Simple", 15.0, 1000),
        ("A", "Simple", 14.0, 100),  # n-1 back stutter, 10% of the allele
        ("A", "Simple", 16.0, 50),  # n+1 forward stutter, 5%
    ]
    alleles = model().resolve(molecules, "TEST")
    assert alleles[("A", "Simple", 15.0)] == pytest.approx(1150)  # 1000 + 100 + 50 folded in
    # the two stutter peaks were folded into the allele, so they're no longer real alleles
    assert ("A", "Simple", 14.0) not in alleles
    assert ("A", "Simple", 16.0) not in alleles


def test_peel_stays_within_its_branch():
    # one CE apart but a different SNP branch, so not the 15 allele's stutter
    molecules = [
        ("A", "Simple", 15.0, 1000),
        ("T", "Simple", 14.0, 300),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert alleles[("A", "Simple", 15.0)] == 1000
    assert alleles[("T", "Simple", 14.0)] == 300


def test_uncalibrated_locus_is_flagged_not_silently_unpeeled():
    # with no ratios resolve() hands the histogram straight back, so the n-1 stutter is still
    # sitting there looking like a second allele. the model needs a way to say it couldn't peel
    # this one, otherwise that stutter peak ends up as the minor's allele.
    molecules = [("A", "Simple", 15.0, 1000), ("A", "Simple", 14.0, 100)]
    m = model()
    assert m.is_calibrated("TEST")
    assert not m.is_calibrated("UNKNOWN")
    alleles = m.resolve(molecules, "UNKNOWN")
    assert alleles[("A", "Simple", 15.0)] == 1000
    assert alleles[("A", "Simple", 14.0)] == 100  # unpeeled, hence the flag above


def test_peel_conserves_reads():
    # nothing should be dropped - candidate_alleles turns these into shares and the fit predicts
    # shares adding to 1, so missing reads just come back as error
    molecules = [
        ("A", "Simple", 15.0, 1000),
        ("A", "Simple", 14.0, 300),  # more than the 10% the model expects, so some is left over
        ("A", "Simple", 16.0, 200),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert sum(alleles.values()) == pytest.approx(1500)


def test_peel_conserves_reads_across_branches():
    molecules = [
        ("A", "Simple", 15.0, 1000),
        ("A", "Simple", 14.0, 250),
        ("T", "Simple", 12.0, 400),
        ("T", "Simple", 11.0, 90),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert sum(alleles.values()) == pytest.approx(1740)


def test_leftover_stutter_is_split_between_two_parents():
    # a peak between two real alleles is n-1 of the upper and n+1 of the lower, so both have a
    # claim on it and it should be shared out rather than given to one of them. 16 throws
    # 0.10 * 1000 = 100 down onto 15 and 14 throws 0.05 * 800 = 40 up onto it, so 140 covers the
    # 100 reads sitting there and 15 isn't a real allele
    molecules = [
        ("A", "Simple", 16.0, 1000),
        ("A", "Simple", 15.0, 100),
        ("A", "Simple", 14.0, 800),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert sum(alleles.values()) == pytest.approx(1900)
    assert ("A", "Simple", 15.0) not in alleles
    assert alleles[("A", "Simple", 16.0)] == pytest.approx(1000 + 100 * 100 / 140)
    assert alleles[("A", "Simple", 14.0)] == pytest.approx(800 + 100 * 40 / 140)
