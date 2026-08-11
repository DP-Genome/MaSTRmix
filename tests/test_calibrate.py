"""Calibrating on a subset of the reference samples, so the rest can be held out."""

import pytest

from mastrmix.sample_analysis.calibrate import _calibrate_amplification, _load_profiles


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


def test_amplification_follows_the_same_hold_out_as_the_stutter(tmp_path):
    # holding a person out of the stutter while still reading their libraries here would leave
    # the calibration partly measured on the very people being scored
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
