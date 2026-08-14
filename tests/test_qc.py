import pytest

from mastrmix.io import Sample
from mastrmix.sample_analysis.qc import (
    GRID,
    AmplificationBaseline,
    _phi_from_curves,
    qc,
    qc_from_bam,
)
from mastrmix.sample_analysis.stutter import LocusStutter, StutterModel
from tests.conftest import default_config


def build(loci):
    model = StutterModel({name: LocusStutter(0.08, 0.04, 0.0, 0.0, 9) for name in loci}, band=2.0)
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
    # and the counts have to agree with each other - the comment in qc() has the contradiction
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
    # phi, and the Y ratio is skipped entirely. two informative loci, because _informative_ratio
    # refuses fewer - its comment has the reason
    four = [(10, 300), (13, 300), (16, 300), (19, 300)]
    names = ["AUT0", "AUT1", "INF0", "INF1"]
    model = StutterModel({n: LocusStutter(0.08, 0.04, 0.0, 0.0, 9) for n in names}, band=2.0)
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


def test_a_female_in_the_mix_reads_phi_off_the_depth_fit():
    # one shared Y allele is one male, so the Y ratio never runs and the depth fit carries the
    # answer alone. het/het loci at 70/30 put the best grid point at 0.7, and with only two loci
    # there is nothing to resample, so the interval repeats the point
    loci = {}
    loci.update(repeat("DYS", 3, [(12, 1000)]))
    loci.update(repeat("AUT", 2, [(10, 350), (13, 350), (16, 150), (19, 150)]))
    r = run(loci)
    assert (r.n_contributors, r.n_males, r.n_females) == (2, 1, 1)
    assert r.ratio_source == "autosomal"
    assert r.phi == pytest.approx(0.7, abs=0.01)
    assert r.ci == (r.phi, r.phi)


def test_too_few_y_loci_fall_back_to_the_depth_fit():
    # four two-peak Y loci sit under min_y_loci, so the Y estimate (0.6 here) is discarded and
    # the skewed autosomal fit (0.7) is what comes out
    loci = {}
    loci.update(repeat("DYS", 4, [(10, 600), (13, 400)]))
    loci.update(repeat("AUT", 2, [(10, 350), (13, 350), (16, 150), (19, 150)]))
    r = run(loci)
    assert (r.n_males, r.n_females) == (2, 0)
    assert r.ratio_source == "autosomal"
    assert r.phi == pytest.approx(0.7, abs=0.01)


def test_ratio_floor_does_not_reach_the_depth_fit():
    # pins current behaviour: the depth fit gates its peaks on config.noise, so a ratio_floor
    # raised above the minors' share leaves the autosomal estimate where it was
    loci = {}
    loci.update(repeat("DYS", 3, [(12, 1000)]))
    loci.update(repeat("AUT", 2, [(10, 350), (13, 350), (16, 150), (19, 150)]))
    sample, model = build(loci)
    r = qc(sample, model, default_config(ratio_floor=0.30))
    assert r.ratio_source == "autosomal"
    assert r.phi == pytest.approx(0.7, abs=0.01)


def test_identical_y_shares_give_a_point_interval():
    # six loci all at 750/250 do not vary, so the weighted variance is zero and the ci repeats
    # phi exactly
    r = run(repeat("DYS", 6, [(9, 750), (12, 250)]))
    assert r.ratio_source == "Y"
    assert r.ci == (r.phi, r.phi)


def test_spread_y_shares_widen_the_interval():
    # loci that disagree about the share have to show up as an interval around phi, not a point
    loci = {
        "DYS0": [(10, 720), (13, 280)],
        "DYS1": [(10, 740), (13, 260)],
        "DYS2": [(10, 740), (13, 260)],
        "DYS3": [(10, 760), (13, 240)],
        "DYS4": [(10, 760), (13, 240)],
        "DYS5": [(10, 780), (13, 220)],
    }
    r = run(loci)
    assert r.ratio_source == "Y"
    assert r.ci[0] < r.phi < r.ci[1]


def test_the_depth_interval_brackets_a_skewed_fit():
    # three loci skewed 65/35, 70/30 and 75/25 pull the fit to 0.7, and resampling them has to
    # bracket it inside the range the loci themselves span
    loci = {}
    loci.update(repeat("DYS", 3, [(12, 1000)]))
    loci["AUT0"] = [(10, 325), (13, 325), (16, 175), (19, 175)]
    loci["AUT1"] = [(10, 350), (13, 350), (16, 150), (19, 150)]
    loci["AUT2"] = [(10, 375), (13, 375), (16, 125), (19, 125)]
    r = run(loci)
    assert r.ratio_source == "autosomal"
    assert r.phi == pytest.approx(0.7, abs=0.01)
    assert r.ci[0] <= r.phi <= r.ci[1]
    assert 0.6 < r.ci[0] and r.ci[1] < 0.8


def amp_sample(depths):
    # a sample carrying just the per-locus depths we care about for the dropout check
    mol = {loc: [(".", "Simple", "[ATCT]12", 12.0, d)] for loc, d in depths.items()}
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


def test_a_malformed_amelogenin_bed_warns_and_drops_the_sex_check(tmp_path, capsys):
    # an excel export writes 11,296,000 - that costs the sex check, not the run
    bed = tmp_path / "amelogenin.bed"
    bed.write_text("chrX\t11,296,000\t11297500\tAMELX\nchrY\t6869000\t6870500\tAMELY\n")
    sample, model = build(repeat("AUT", 3, [(10, 300), (13, 300), (16, 300), (19, 300)]))
    r = qc_from_bam(sample, model, default_config(), tmp_path / "absent.bam", bed)
    assert "carrying on without the sex check" in capsys.readouterr().err
    assert r.n_contributors == 2


def test_two_men_sharing_a_y_haplotype_are_not_a_man_and_a_woman():
    # father and son carry the same Y haplotype, so the Y count sees one man. the dosage says
    # all male, and it vetoes the female default rather than only ever adding women
    loci_map = {}
    loci_map.update(repeat("DYS", 6, [(10, 1000)]))
    loci_map.update(repeat("AUT", 3, [(10, 300), (13, 300), (16, 300), (19, 300)]))
    r = run(loci_map, amelogenin=(1000, 1000))
    assert (r.n_contributors, r.n_males, r.n_females) == (2, 2, 0)


def test_with_no_dosage_the_unexplained_contributor_still_defaults_female():
    # pins the fallback: with no amelogenin nothing can argue male, so the surplus stays female
    loci_map = {}
    loci_map.update(repeat("DYS", 6, [(10, 1000)]))
    loci_map.update(repeat("AUT", 3, [(10, 300), (13, 300), (16, 300), (19, 300)]))
    r = run(loci_map)
    assert (r.n_contributors, r.n_males, r.n_females) == (2, 1, 1)


def test_a_locus_drawn_twice_counts_twice_in_the_resample():
    # two quadratic misfit curves with minima at 0.6 and 0.8: equal weight lands between them,
    # weight 3:1 pulls the fit toward the heavier locus - the duplicates are the bootstrap
    c1 = [(phi - 0.6) ** 2 for phi in GRID]
    c2 = [(phi - 0.8) ** 2 for phi in GRID]
    assert _phi_from_curves([c1, c2]) == pytest.approx(0.7)
    assert _phi_from_curves([c1, c2], [3, 1]) == pytest.approx(0.65)
