import pytest

from mastrmix.io import Sample
from mastrmix.sample_analysis.calibrate import _interquartile_mean, calibrate
from mastrmix.sample_analysis.qc import AmplificationBaseline, qc
from mastrmix.sample_analysis.stutter import LocusStutter, StutterModel
from tests.conftest import default_config


def build(loci):
    model = StutterModel({name: LocusStutter(0.08, 0.04, 0.0, 0.0, 9) for name in loci})
    mol, depth = {}, {}
    for name, alleles in loci.items():
        mol[name] = [(".", "AGATn", f"[AGAT]{int(ce)}", float(ce), n) for ce, n in alleles]
        depth[name] = sum(n for _, n in alleles)
    return Sample("test", mol, depth, set()), model


def repeat(prefix, count, alleles):
    return {prefix + str(i): alleles for i in range(count)}


def run(loci, amelogenin=None):
    sample, model = build(loci)
    return qc(sample, model, default_config(), amelogenin=amelogenin)


def test_two_person_all_male():
    loci = {}
    loci.update(repeat("DYS", 6, [(10, 700), (13, 300)]))
    loci.update(repeat("AUT", 3, [(10, 300), (13, 300), (16, 300), (19, 300)]))
    r = run(loci)
    assert r.n_contributors == 2
    assert r.n_males == 2
    assert r.n_females == 0
    assert r.ratio_source == "Y"
    assert r.phi == pytest.approx(0.7, abs=0.02)


def test_single_source_has_no_ratio():
    loci = {}
    loci.update(repeat("DYS", 3, [(12, 1000)]))
    loci.update(repeat("AUT", 3, [(10, 500), (13, 500)]))
    r = run(loci)
    assert r.n_contributors == 1
    assert r.ratio_source == "single-source"
    assert r.phi is None


def test_three_contributors_flagged():
    six = [(ce, 200) for ce in (10, 12, 14, 16, 18, 20)]
    r = run(repeat("AUT", 3, six))
    assert r.n_contributors == 3
    assert r.ratio_source == "unsupported"
    assert r.phi is None


def test_a_second_person_is_counted_from_the_allele_counts_alone():
    # four alleles at an autosomal locus is two people, and one Y allele makes one of them male.
    # this reaches n_females through n_contributors - n_males and never consults amelogenin, which
    # is what the old name for this test claimed it was testing
    loci = {}
    loci.update(repeat("DYS", 3, [(12, 1000)]))
    loci.update(repeat("AUT", 2, [(10, 300), (13, 300), (16, 300), (19, 300)]))
    r = run(loci, amelogenin=(1000, 300))
    assert (r.n_contributors, r.n_males, r.n_females) == (2, 1, 1)
    assert run(loci, amelogenin=None).n_females == 1  # same answer with no sex marker at all


def test_amelogenin_adds_a_female_the_allele_counts_missed():
    # two alleles per autosomal locus and one Y allele look like one man. an X-heavy amelogenin
    # is the only thing that says otherwise, so this is the branch that actually uses it
    loci = {}
    loci.update(repeat("DYS", 3, [(12, 1000)]))
    loci.update(repeat("AUT", 2, [(10, 500), (13, 500)]))
    assert run(loci, amelogenin=None).n_females == 0
    r = run(loci, amelogenin=(1000, 300))
    assert r.n_females == 1
    # and the counts have to agree with each other: 1 contributor with a male and a female in it
    # was going into the manifest before
    assert r.n_contributors == r.n_males + r.n_females


def test_two_y_alleles_block_a_spurious_female():
    # two distinct Y alleles are two men, so an X-heavy amelogenin reading must NOT add a female
    # on top - the flag is gated off once the Y already shows two males
    loci = {}
    loci.update(repeat("DYS", 6, [(10, 700), (13, 300)]))  # 2 Y alleles -> n_males = 2
    loci.update(repeat("AUT", 3, [(10, 300), (13, 300), (16, 300), (19, 300)]))
    r = run(loci, amelogenin=(1000, 300))  # m ~ 0.46 would have flagged a female before the gate
    assert r.n_males == 2
    assert r.n_females == 0
    assert r.n_contributors == 2


def test_balanced_mixture_flagged():
    loci = {}
    loci.update(repeat("DYS", 6, [(10, 510), (13, 490)]))
    loci.update(repeat("AUT", 2, [(10, 250), (12, 250), (14, 250), (16, 250)]))
    r = run(loci)
    assert r.ratio_source == "balanced"
    assert r.phi == pytest.approx(0.5, abs=0.05)


def test_informative_priority_uses_the_flank_snp_ratio():
    # with ratio_priority = "informative" a shared length that splits 70/30 by flank SNP drives
    # phi, and the Y ratio is skipped entirely. two informative loci, because a median of one is
    # that one observation and the estimator refuses it
    four = [(10, 300), (13, 300), (16, 300), (19, 300)]
    names = ["AUT0", "AUT1", "INF0", "INF1"]
    model = StutterModel({n: LocusStutter(0.08, 0.04, 0.0, 0.0, 9) for n in names})
    split = [
        ("A", "AGATn", "[AGAT]12", 12.0, 700),
        ("T", "AGATn", "[AGAT]12", 12.0, 300),
    ]  # shared length, 70/30
    mol = {
        "AUT0": [(".", "AGATn", f"[AGAT]{ce}", float(ce), n) for ce, n in four],
        "AUT1": [(".", "AGATn", f"[AGAT]{ce}", float(ce), n) for ce, n in four],
        "INF0": split,
        "INF1": split,
    }
    depth = {"AUT0": 1200, "AUT1": 1200, "INF0": 1000, "INF1": 1000}
    sample = Sample("test", mol, depth, {"INF0", "INF1"})
    r = qc(sample, model, default_config(ratio_priority="informative"))
    assert r.ratio_source == "informative"
    assert r.phi == pytest.approx(0.7, abs=0.02)


def amp_sample(depths):
    # a sample carrying just the per-locus depths we care about for the dropout check
    mol = {loc: [(".", "Simple", 12.0, d)] for loc, d in depths.items()}
    return Sample("test", mol, dict(depths), set())


def test_amplification_keeps_a_low_but_normal_locus():
    # LOW amplifies at 10% and HIGH at 90% - that's just their normal split, not a failure
    baseline = AmplificationBaseline({"LOW": 0.10, "HIGH": 0.90})
    sample = amp_sample({"LOW": 1000, "HIGH": 9000})  # LOW share 0.10 == its expected 0.10
    assert baseline.dropouts(sample, 0.20) == set()


def test_amplification_flags_a_crashed_locus():
    # LOW normally takes 10% but here only 10 reads of a 9010 run (~0.1%), well under 0.20*0.10
    baseline = AmplificationBaseline({"LOW": 0.10, "HIGH": 0.90})
    sample = amp_sample({"LOW": 10, "HIGH": 9000})
    assert baseline.dropouts(sample, 0.20) == {"LOW"}


def test_amplification_roundtrips_through_tsv(tmp_path):
    baseline = AmplificationBaseline({"D22S1045": 0.0014, "VWA": 0.05})
    path = tmp_path / "amp.tsv"
    baseline.to_tsv(path)
    back = AmplificationBaseline.from_tsv(path)
    assert back.shares["VWA"] == pytest.approx(0.05)
    assert back.shares["D22S1045"] == pytest.approx(0.0014)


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
