"""Measuring stutter and amplification against the known profiles, matching barcodes, and
calibrating on a subset of the reference samples so the rest can be held out."""

from statistics import fmean, stdev

import pytest

from mastrmix.sample_analysis.calibrate import (
    _calibrate_amplification,
    _calibrate_stutter,
    _clean_directions,
    _interquartile_mean,
    _load_profiles,
    _match_barcodes,
    _rate,
    calibrate,
    observations,
)
from mastrmix.sample_analysis.qc import AmplificationBaseline


def truth_dir(tmp_path, *names):
    for name in names:
        (tmp_path / f"{name}.tsv").write_text("Locus\tAllele1\tAllele2\nVWA\t16\t18\n")
    # the combined file lives beside the per-sample ones and is not a sample
    (tmp_path / "truth_profiles.tsv").write_text("locus\ta\tb\nVWA\t16\t18\n")
    return str(tmp_path)


def test_every_profile_is_used_when_none_are_named(tmp_path):
    loaded = _load_profiles(truth_dir(tmp_path, "A", "B", "C"))
    assert sorted(loaded) == ["A", "B", "C"]


def test_naming_a_subset_leaves_the_others_out(tmp_path):
    assert sorted(_load_profiles(truth_dir(tmp_path, "A", "B", "C"), ["B"])) == ["B"]


def test_the_combined_file_is_never_treated_as_a_sample(tmp_path):
    assert "truth_profiles" not in _load_profiles(truth_dir(tmp_path, "A"))


def test_asking_for_a_sample_that_is_not_there_says_so(tmp_path):
    # silently calibrating on nothing would look like a working run with an empty table
    with pytest.raises(ValueError, match="no truth profile"):
        _load_profiles(truth_dir(tmp_path, "A"), ["A", "NOPE"])


def test_a_het_pair_two_apart_measures_one_direction_each():
    # the bin between the two alleles is the upper's n-1 and the lower's n+1 at once, so each
    # allele gives up the direction pointing at the other and keeps the clean one
    histograms = {("bc", "VWA"): {13.0: 10.0, 14.0: 100.0, 15.0: 30.0, 16.0: 200.0, 17.0: 8.0}}
    profiles = {"P": {"VWA": [14.0, 16.0]}}
    seen = observations(histograms, profiles, {"bc": "P"})
    minus, plus = seen["VWA"]
    assert minus == [pytest.approx(0.1)]  # the 13 bin against the lower parent
    assert plus == [pytest.approx(0.04)]  # the 17 bin against the upper parent


def test_a_het_pair_one_repeat_apart_measures_nothing():
    # each allele sits in the other's stutter, so neither can be read against
    histograms = {("bc", "VWA"): {14.0: 100.0, 15.0: 120.0}}
    profiles = {"P": {"VWA": [14.0, 15.0]}}
    assert observations(histograms, profiles, {"bc": "P"}) == {}


def test_a_homozygote_and_a_y_locus_measure_both_directions():
    # one clean parent apiece, with nothing standing in either stutter bin
    histograms = {
        ("bc", "TPOX"): {7.0: 9.0, 8.0: 100.0, 9.0: 4.0},
        ("bc", "DYS391"): {10.0: 5.0, 11.0: 50.0, 12.0: 2.0},
    }
    profiles = {"P": {"TPOX": [8.0, 8.0], "DYS391": [11.0, 11.0]}}
    seen = observations(histograms, profiles, {"bc": "P"})
    assert seen["TPOX"] == ([pytest.approx(0.09)], [pytest.approx(0.04)])
    assert seen["DYS391"] == ([pytest.approx(0.1)], [pytest.approx(0.04)])


def test_all_zero_observations_borrow_the_pooled_floor_and_its_spread():
    # the sd borrows with the ratio: a borrowed mean beside the zero sd of all-zero
    # observations hands the peel a zero-width band, the certainty _rate exists to avoid
    assert _rate([0.0, 0.0, 0.0], 0.06, 0.02) == (0.06, 0.02)
    assert _rate([], 0.06, 0.02) == (0.06, 0.02)
    rate, sd = _rate([0.1, 0.2], 0.06, 0.02)
    assert rate == pytest.approx(0.15)
    assert sd == pytest.approx(stdev([0.1, 0.2]))


def test_a_borrowed_direction_carries_the_pooled_spread_not_zero():
    # DYS393's shape in miniature: the n+1 bin never has reads, so every plus observation at
    # TPOX is zero and the direction borrows. VWA measures plus twice with different values,
    # so the pooled spread is real, and TPOX's row must carry it rather than a certain 0.0.
    histograms = {
        ("b1", "VWA"): {13.0: 10.0, 14.0: 100.0, 15.0: 30.0, 16.0: 200.0, 17.0: 8.0},
        ("b2", "VWA"): {13.0: 12.0, 14.0: 100.0, 15.0: 30.0, 16.0: 200.0, 17.0: 16.0},
        ("b1", "TPOX"): {7.0: 9.0, 8.0: 100.0, 9.0: 0.0},
        ("b2", "TPOX"): {7.0: 8.0, 8.0: 100.0, 9.0: 0.0},
    }
    profiles = {"P": {"VWA": [14.0, 16.0], "TPOX": [8.0, 8.0]}}
    model = _calibrate_stutter(histograms, profiles, {"b1": "P", "b2": "P"}, min_gap=2)
    tpox = model.ratios["TPOX"]
    assert tpox.sr_plus == pytest.approx(fmean([0.04, 0.08]))  # borrowed from VWA's plus
    assert tpox.sd_plus == pytest.approx(stdev([0.04, 0.08]))  # and its spread comes along
    # n_obs counts both directions now, not just minus
    assert model.ratios["VWA"].n_obs == 4


def test_matching_drops_the_barcode_of_a_held_out_person():
    # the strict agreement bar is what stops bcB landing on A once B's profile is gone
    histograms = {
        ("bcA", "VWA"): {16.0: 100.0, 18.0: 90.0},
        ("bcA", "TH01"): {7.0: 100.0, 9.0: 80.0},
        ("bcB", "VWA"): {14.0: 100.0, 15.0: 90.0},
        ("bcB", "TH01"): {6.0: 100.0, 8.0: 70.0},
    }
    profile_a = {"VWA": [16.0, 18.0], "TH01": [7.0, 9.0]}
    profile_b = {"VWA": [14.0, 15.0], "TH01": [6.0, 8.0]}
    assert _match_barcodes(histograms, {"A": profile_a, "B": profile_b}) == {
        "bcA": "A",
        "bcB": "B",
    }
    assert _match_barcodes(histograms, {"A": profile_a}) == {"bcA": "A"}


def test_amplification_follows_the_same_hold_out_as_the_stutter(tmp_path):
    # _calibrate_amplification's docstring has the reason the two tables share the hold-out
    histograms = {
        ("bc1", "VWA"): {16.0: 100.0},
        ("bc1", "TH01"): {9.0: 100.0},
        ("bc2", "VWA"): {16.0: 190.0},
        ("bc2", "TH01"): {9.0: 10.0},
    }
    everyone = _calibrate_amplification(histograms)
    just_one = _calibrate_amplification(histograms, {"bc1"})
    assert everyone.shares["VWA"] == pytest.approx(0.725)
    assert just_one.shares["VWA"] == pytest.approx(0.5)


def test_interquartile_mean_drops_the_tails():
    # the plain mean is pulled to 0.144 by the 0.02 and 0.40 tails; the IQR mean keeps the middle
    values = [0.40, 0.10, 0.10, 0.10, 0.02]
    assert _interquartile_mean(values) == pytest.approx(0.10)
    # too few points to form quartiles -> fall back to the plain mean
    assert _interquartile_mean([0.2, 0.4]) == pytest.approx(0.3)


SINGLE_SOURCE = (
    "Barcode\tLocus\tCE_Number\tMotif\tRawCounts\tNormalizedCounts\n"
    + "\n".join(
        f"{bc}\t{locus}\t12\t[ATCT]12\t{reads}\t1.0"
        for bc, aaa in [("b1", 20), ("b2", 100), ("b3", 100), ("b4", 100), ("b5", 400)]
        for locus, reads in [("AAA", aaa), ("BBB", 1000 - aaa)]
    )
    + "\n"
)


def test_calibrate_builds_both_tables_with_the_iqr_mean(tmp_path):
    source = tmp_path / "single_source.tsv"
    source.write_text(SINGLE_SOURCE)
    # stutter is measured against known alleles, so calibration needs a profile to look them up in
    truth = tmp_path / "truth"
    truth.mkdir()
    (truth / "SYNTH.tsv").write_text("AAA\t12\t12\nBBB\t12\t12\n")
    stutter_out = tmp_path / "stutter.tsv"
    amp_out = tmp_path / "amp.tsv"

    n_stutter, n_amp, barcodes = calibrate(source, stutter_out, amp_out, truth)

    assert (n_stutter, n_amp) == (2, 2)
    assert set(barcodes.values()) == {"SYNTH"}
    assert stutter_out.exists() and amp_out.exists()
    baseline = AmplificationBaseline.from_tsv(amp_out)
    # AAA shares across barcodes are [0.02, 0.10, 0.10, 0.10, 0.40]; the IQR mean is 0.10
    assert baseline.shares["AAA"] == pytest.approx(0.10)
    assert baseline.shares["BBB"] == pytest.approx(0.90)


def test_a_two_repeat_microvariant_pair_still_shares_a_bin():
    # 33.2 - 31.2 is 2.0000000000000036 in floats, so exact equality read that real D21S11
    # pair as clean in both directions and each direction absorbed the other allele's stutter
    assert _clean_directions(31.2, [33.2]) == (True, False)
    assert _clean_directions(33.2, [31.2]) == (False, True)
    assert _clean_directions(6.3, [8.3]) == (True, False)
