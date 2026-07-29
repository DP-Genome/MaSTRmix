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


def test_uncalibrated_locus_is_returned_unpeeled():
    molecules = [("A", "Simple", 15.0, 1000), ("A", "Simple", 14.0, 100)]
    alleles = model().resolve(molecules, "UNKNOWN")
    assert alleles[("A", "Simple", 15.0)] == 1000
    assert alleles[("A", "Simple", 14.0)] == 100
