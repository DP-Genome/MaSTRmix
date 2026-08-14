from mastrmix.io import Sample
from mastrmix.sample_analysis.peaks import call_alleles
from mastrmix.sample_analysis.stutter import LocusStutter, StutterModel


def model():
    return StutterModel({"TEST": LocusStutter(0.10, 0.05, 0.0, 0.0, 9)}, band=2.0)


def sample_with(molecules, depth):
    return Sample("test", {"TEST": molecules}, {"TEST": depth}, set())


def test_call_alleles_keeps_peaks_above_the_floor():
    molecules = [
        ("A", "AGATn", "[AGAT]15", 15.0, 700),  # major
        ("A", "AGATn", "[AGAT]14", 14.0, 70),  # major back stutter, peeled away
        ("T", "AGATn", "[AGAT]12", 12.0, 250),  # minor, its own SNP branch
    ]
    sample = sample_with(molecules, 1020)
    called = {(a.snp, a.ce) for a in call_alleles(sample, "TEST", model(), 0.10)}
    assert ("A", 15.0) in called
    assert ("T", 12.0) in called
    assert ("A", 14.0) not in called


def test_a_peak_exactly_at_the_floor_is_kept():
    # the cutoff is inclusive, so a minor sitting exactly at floor * depth is still called
    molecules = [
        ("A", "AGATn", "[AGAT]15", 15.0, 750),
        ("T", "AGATn", "[AGAT]12", 12.0, 250),  # exactly 0.25 of the 1000-read depth
    ]
    sample = sample_with(molecules, 1000)
    called = {(a.snp, a.ce) for a in call_alleles(sample, "TEST", model(), 0.25)}
    assert ("T", 12.0) in called


def test_floor_sets_how_deep_the_minor_is_reached():
    molecules = [
        ("A", "AGATn", "[AGAT]15", 15.0, 900),
        ("T", "AGATn", "[AGAT]12", 12.0, 50),  # 5% minor
    ]
    sample = sample_with(molecules, 950)
    strict = {(a.snp, a.ce) for a in call_alleles(sample, "TEST", model(), 0.10)}
    loose = {(a.snp, a.ce) for a in call_alleles(sample, "TEST", model(), 0.05)}
    assert ("T", 12.0) not in strict
    assert ("T", 12.0) in loose
