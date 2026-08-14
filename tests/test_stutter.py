import pytest

from mastrmix.sample_analysis.stutter import LocusStutter, StutterModel


def model():
    return StutterModel({"TEST": LocusStutter(0.10, 0.05, 0.0, 0.0, 9)}, band=2.0)


def test_peel_collapses_stutter_into_the_allele():
    molecules = [
        ("A", "AGATn", "[AGAT]15", 15.0, 1000),
        ("A", "AGATn", "[AGAT]14", 14.0, 100),  # n-1 back stutter, 10% of the allele
        ("A", "AGATn", "[AGAT]16", 16.0, 50),  # n+1 forward stutter, 5%
    ]
    alleles = model().resolve(molecules, "TEST")
    assert alleles[("A", "AGATn", "[AGAT]15", 15.0)] == pytest.approx(
        1150
    )  # 1000 + 100 + 50 folded in
    # the two stutter peaks were folded into the allele, so they're no longer real alleles
    assert ("A", "AGATn", "[AGAT]14", 14.0) not in alleles
    assert ("A", "AGATn", "[AGAT]16", 16.0) not in alleles


def test_peel_stays_within_its_branch():
    # one CE apart but a different SNP branch, so not the 15 allele's stutter
    molecules = [
        ("A", "AGATn", "[AGAT]15", 15.0, 1000),
        ("T", "AGATn", "[AGAT]14", 14.0, 300),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert alleles[("A", "AGATn", "[AGAT]15", 15.0)] == 1000
    assert alleles[("T", "AGATn", "[AGAT]14", 14.0)] == 300


def test_uncalibrated_locus_is_flagged_not_silently_unpeeled():
    # with no ratios resolve() hands the histogram straight back, so the n-1 stutter is still
    # sitting there looking like a second allele. the model needs a way to say it couldn't peel
    # this one, otherwise that stutter peak ends up as the minor's allele.
    molecules = [("A", "AGATn", "[AGAT]15", 15.0, 1000), ("A", "AGATn", "[AGAT]14", 14.0, 100)]
    m = model()
    assert m.is_calibrated("TEST")
    assert not m.is_calibrated("UNKNOWN")
    alleles = m.resolve(molecules, "UNKNOWN")
    assert alleles[("A", "AGATn", "[AGAT]15", 15.0)] == 1000
    assert alleles[("A", "AGATn", "[AGAT]14", 14.0)] == 100  # unpeeled, hence the flag above


def test_peel_conserves_reads():
    # nothing should be dropped - candidate_alleles turns these into shares and the fit predicts
    # shares adding to 1, so missing reads just come back as error
    molecules = [
        ("A", "AGATn", "[AGAT]15", 15.0, 1000),
        (
            "A",
            "AGATn",
            "[AGAT]14",
            14.0,
            300,
        ),  # more than the 10% the model expects, so some is left over
        ("A", "AGATn", "[AGAT]16", 16.0, 200),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert sum(alleles.values()) == pytest.approx(1500)


def test_peel_conserves_reads_across_branches():
    molecules = [
        ("A", "AGATn", "[AGAT]15", 15.0, 1000),
        ("A", "AGATn", "[AGAT]14", 14.0, 250),
        ("T", "AGATn", "[AGAT]12", 12.0, 400),
        ("T", "AGATn", "[AGAT]11", 11.0, 90),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert sum(alleles.values()) == pytest.approx(1740)


def test_leftover_stutter_is_split_between_two_parents():
    # a peak between two real alleles is n-1 of the upper and n+1 of the lower, so both have a
    # claim on it and it should be shared out rather than given to one of them. 16 throws
    # 0.10 * 1000 = 100 down onto 15 and 14 throws 0.05 * 800 = 40 up onto it, so 140 covers the
    # 100 reads sitting there and 15 isn't a real allele
    molecules = [
        ("A", "AGATn", "[AGAT]16", 16.0, 1000),
        ("A", "AGATn", "[AGAT]15", 15.0, 100),
        ("A", "AGATn", "[AGAT]14", 14.0, 800),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert sum(alleles.values()) == pytest.approx(1900)
    assert ("A", "AGATn", "[AGAT]15", 15.0) not in alleles
    assert alleles[("A", "AGATn", "[AGAT]16", 16.0)] == pytest.approx(1000 + 100 * 100 / 140)
    assert alleles[("A", "AGATn", "[AGAT]14", 14.0)] == pytest.approx(800 + 100 * 40 / 140)


def test_two_alleles_of_the_same_length_stay_apart():
    # the D12S391 case: both people are CE18, but on different block counts. under the old
    # STRUCTURE_TYPE label these were one atom and nothing could tell them apart.
    molecules = [
        ("A", "AGATn_AGACn_AGATn", "[AGAT]11_[AGAC]6_[AGAT]1", 18.0, 700),
        ("A", "AGATn_AGACn_AGATn", "[AGAT]10_[AGAC]7_[AGAT]1", 18.0, 300),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert len(alleles) == 2
    assert alleles[("A", "AGATn_AGACn_AGATn", "[AGAT]11_[AGAC]6_[AGAT]1", 18.0)] == 700
    assert alleles[("A", "AGATn_AGACn_AGATn", "[AGAT]10_[AGAC]7_[AGAT]1", 18.0)] == 300


def test_stutter_folds_along_the_block_lattice():
    # a CE18 parent loses a repeat from either block, so it has two CE17 products and the longer
    # block takes the bigger share (11 vs 6). both products fold back into the one parent.
    molecules = [
        ("A", "AGATn_AGACn_AGATn", "[AGAT]11_[AGAC]6_[AGAT]1", 18.0, 1000),
        ("A", "AGATn_AGACn_AGATn", "[AGAT]10_[AGAC]6_[AGAT]1", 17.0, 60),
        ("A", "AGATn_AGACn_AGATn", "[AGAT]11_[AGAC]5_[AGAT]1", 17.0, 30),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert list(alleles) == [("A", "AGATn_AGACn_AGATn", "[AGAT]11_[AGAC]6_[AGAT]1", 18.0)]
    assert sum(alleles.values()) == pytest.approx(1090)


def test_a_real_allele_one_repeat_down_is_not_eaten_as_stutter():
    # a minor at CE17 on a different block pattern survives however big the major is. the lattice
    # key protects it on its own: a stutter step changes one block count and never the pattern,
    # so no product of the CE18 major lands on this vector
    molecules = [
        ("A", "AGATn_AGACn_AGATn", "[AGAT]11_[AGAC]6_[AGAT]1", 18.0, 1000),
        ("A", "AGATn_AGACn", "[AGAT]10_[AGAC]7", 17.0, 90),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert alleles[("A", "AGATn_AGACn", "[AGAT]10_[AGAC]7", 17.0)] == 90


def test_unparsed_peaks_in_different_structure_classes_stay_apart():
    # two bare-CE peaks one repeat apart peel on length alone, so here the structure-class half
    # of the branch key is the only thing keeping the smaller out of the taller's stutter band
    molecules = [
        ("A", "AGATn", "?", 15.0, 1000),
        ("A", "AGACn", "?", 14.0, 90),
    ]
    alleles = model().resolve(molecules, "TEST")
    assert alleles[("A", "AGATn", "?", 15.0)] == 1000
    assert alleles[("A", "AGACn", "?", 14.0)] == 90


def test_a_lone_stutter_product_absorbs_the_whole_ratio():
    # the parent's ratio is split over the products that were seen, not over the whole lattice.
    # with one observed product that product takes all of it, which is what keeps the peel from
    # leaving residue behind when a compound repeat's other products have no reads.
    model = StutterModel({"AUT0": LocusStutter(0.10, 0.0, 0.0, 0.0, 9)}, band=2.0)
    # [AGAT]11_[AGAC]6 can lose a repeat in either block, but only one product has any reads
    molecules = [
        (".", "AGATn_AGACn", "[AGAT]11_[AGAC]6", 17.0, 1000.0),
        (".", "AGATn_AGACn", "[AGAT]10_[AGAC]6", 16.0, 100.0),
    ]
    peeled = model.resolve(molecules, "AUT0")
    assert sum(peeled.values()) == pytest.approx(1100.0)
    # all 100 reads fold up: 0.10 of 1000 is exactly what the one observed product is expected
    # to hold, so nothing is left standing as a second allele
    assert len(peeled) == 1


def test_the_ledger_records_residue_moves_but_not_the_co_allele_reclaim():
    # pins current behaviour; resolve()'s docstring carries the reason the reclaim is off the books
    ledger = []
    stutter_only = [
        ("A", "AGATn", "[AGAT]15", 15.0, 1000),
        ("A", "AGATn", "[AGAT]14", 14.0, 100),  # pure stutter, handed back in pass 2b
    ]
    model().resolve(stutter_only, "TEST", ledger=ledger)
    assert ledger == [(("A", "AGATn"), ("[AGAT]14", 14.0), ("[AGAT]15", 15.0), pytest.approx(100))]
    ledger = []
    heterozygote = [
        ("A", "AGATn", "[AGAT]15", 15.0, 1000),
        ("A", "AGATn", "[AGAT]14", 14.0, 600),  # a real co-allele, rebalanced in pass 2a
    ]
    alleles = model().resolve(heterozygote, "TEST", ledger=ledger)
    assert alleles[("A", "AGATn", "[AGAT]15", 15.0)] == pytest.approx(1070)
    assert alleles[("A", "AGATn", "[AGAT]14", 14.0)] == pytest.approx(530)
    assert ledger == []


def test_a_table_round_trips_through_the_tsv(tmp_path):
    # from_tsv is what the pipeline actually loads, and nothing exercised it, so a change to the
    # column order would only surface on a real run
    path = tmp_path / "stutter.tsv"
    StutterModel({"AUT0": LocusStutter(0.11, 0.04, 0.01, 0.02, 9)}, band=2.0).to_tsv(path)
    back = StutterModel.from_tsv(path, band=2.0)
    assert back.ratios["AUT0"].sr_minus == pytest.approx(0.11)
    assert back.ratios["AUT0"].sr_plus == pytest.approx(0.04)
    assert back.ratios["AUT0"].n_obs == 9
    assert back.is_calibrated("AUT0") and not back.is_calibrated("NOPE")


def test_a_junk_row_is_skipped_rather_than_killing_the_load(tmp_path):
    path = tmp_path / "stutter.tsv"
    path.write_text(
        "locus\tsr_minus\tsr_plus\tsd_minus\tsd_plus\tn_obs\n"
        "AUT0\t0.11\t0.04\t0.01\t0.02\t9\n"
        "BAD\tnot_a_number\t0.04\t0.01\t0.02\t9\n"
        "SHORT\t0.11\n"
    )
    model = StutterModel.from_tsv(path, band=2.0)
    assert sorted(model.ratios) == ["AUT0"]


def test_the_band_widens_with_the_measured_spread():
    # every LocusStutter in the rest of the suite has zero spreads, so config.stutter_band_sd was
    # never exercised. a peak inside ratio + band*sd is stutter; outside it is an allele.
    molecules = [
        (".", "AGATn", "[AGAT]12", 12.0, 1000.0),
        (".", "AGATn", "[AGAT]11", 11.0, 150.0),
    ]
    tight = StutterModel({"AUT0": LocusStutter(0.10, 0.0, 0.01, 0.0, 9)}, band=2.0)
    wide = StutterModel({"AUT0": LocusStutter(0.10, 0.0, 0.05, 0.0, 9)}, band=2.0)
    # 150 of 1000 is 0.15: outside 0.10 + 2*0.01, inside 0.10 + 2*0.05
    assert len(tight.resolve(molecules, "AUT0")) == 2
    assert len(wide.resolve(molecules, "AUT0")) == 1


def test_an_empty_stutter_table_loads_as_an_empty_model(tmp_path):
    path = tmp_path / "stutter.tsv"
    path.write_text("")
    assert StutterModel.from_tsv(path, band=2.0).ratios == {}


def test_a_reordered_stutter_header_is_refused_not_misread(tmp_path):
    # sd_minus in sr_minus's seat would have loaded the sds as ratios
    path = tmp_path / "stutter.tsv"
    path.write_text(
        "locus\tsd_minus\tsd_plus\tsr_minus\tsr_plus\tn_obs\nTEST\t0.0\t0.0\t0.1\t0.05\t9\n"
    )
    with pytest.raises(RuntimeError, match="header"):
        StutterModel.from_tsv(path, band=2.0)


def test_second_order_stutter_folds_up_the_chain_not_into_the_profile():
    # 15 throws 1300 onto 14, and 14's reads slip again on re-amplification, so 170 at 13 is
    # the cascade. before the cascade rule 13 survived pass 1 as an allele and pass 2b even
    # grew it with a share of 14's residue - a phantom exactly the size of a skewed minor
    chain = StutterModel({"TEST": LocusStutter(0.13, 0.05, 0.01, 0.0, 9)}, band=2.0)
    molecules = [
        ("A", "AGATn", "[AGAT]15", 15.0, 10000),
        ("A", "AGATn", "[AGAT]14", 14.0, 1300),
        ("A", "AGATn", "[AGAT]13", 13.0, 170),
    ]
    alleles = chain.resolve(molecules, "TEST")
    assert list(alleles) == [("A", "AGATn", "[AGAT]15", 15.0)]
    assert sum(alleles.values()) == pytest.approx(11470)


def test_a_real_co_allele_under_a_stutter_peak_survives_the_cascade():
    # the cascade explains only the ratio times the stutter peak's height. 800 reads at 13 is
    # far more than 0.15 x 1300, so it is an allele in its own right
    chain = StutterModel({"TEST": LocusStutter(0.13, 0.05, 0.01, 0.0, 9)}, band=2.0)
    molecules = [
        ("A", "AGATn", "[AGAT]15", 15.0, 10000),
        ("A", "AGATn", "[AGAT]14", 14.0, 1300),
        ("A", "AGATn", "[AGAT]13", 13.0, 800),
    ]
    alleles = chain.resolve(molecules, "TEST")
    assert alleles[("A", "AGATn", "[AGAT]13", 13.0)] == pytest.approx(800 + 1300 * 40 / 1340)
    assert sum(alleles.values()) == pytest.approx(12100)
