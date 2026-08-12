"""score_runs.py leans on two package contracts nothing in the pipeline exercises: LengthOnly
stands in for the stutter model, so it must keep the model's atom key shape, and
_in_possibilities re-runs the fit's enumeration through the private dc._* helpers. A change to
either passes every package test and only shows when the next scoring run skews, so both are
pinned here."""

import json
import sys
from pathlib import Path

import pytest

from mastrmix.deconvolution import deconvolve as dc
from mastrmix.io import Sample
from mastrmix.sample_analysis.stutter import LocusStutter, StutterModel
from tests.conftest import default_config

# the analysis scripts are run as files, not installed, so their dir goes on the path first
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "analysis"))

import build_mixtures as bm  # noqa: E402
from score_runs import LengthOnly, _in_possibilities, parse_name, score_run  # noqa: E402


def build(rows):
    # one calibrated locus; every row is deep or distant enough to survive the peel as its own atom
    model = StutterModel({"AUT0": LocusStutter(0.08, 0.04, 0.0, 0.0, 9)})
    molecules = [(snp, klass, allele, float(ce), float(n)) for snp, klass, allele, ce, n in rows]
    sample = Sample("test", {"AUT0": molecules}, {"AUT0": sum(r[-1] for r in molecules)}, set())
    return sample, model


def test_length_only_atoms_share_the_stutter_models_key_shape():
    # LocusFit.genotype reads the CE at identity[3] whichever model resolved the atom, so the
    # stand-in has to keep the model's (snp, class, allele, ce) keys and float read counts
    rows = [("A", "AGATn", "[AGAT]15", 15, 300), ("T", "AGATn", "[AGAT]12", 12, 100)]
    sample, model = build(rows)
    peeled = model.resolve(sample.molecules["AUT0"], "AUT0")
    pooled = LengthOnly({"AUT0"}).resolve(sample.molecules["AUT0"], "AUT0")
    for atoms in (peeled, pooled):
        assert atoms
        for identity, reads in atoms.items():
            assert len(identity) == 4
            assert isinstance(identity[3], float)
            assert isinstance(reads, float)
    assert {i[3] for i in peeled} == {i[3] for i in pooled} == {12.0, 15.0}
    assert sum(pooled.values()) == 400.0


def test_length_only_pools_branches_the_stutter_model_keeps_apart():
    # the length-only column is meant to show bare lengths, so two haplotypes at one CE collapse
    rows = [("A", "AGATn", "[AGAT]13", 13, 750), ("T", "AGATn", "[AGAT]13", 13, 250)]
    sample, model = build(rows)
    assert len(model.resolve(sample.molecules["AUT0"], "AUT0")) == 2
    pooled = LengthOnly({"AUT0"}).resolve(sample.molecules["AUT0"], "AUT0")
    assert [(i[3], reads) for i, reads in pooled.items()] == [(13.0, 1000.0)]


def test_in_possibilities_is_1_exactly_when_truth_is_in_the_fits_plausible_set():
    # the near-tie from the deconvolve suite: the minor fits 13/13 and 13/15 equally well
    rows = [(".", "AGATn", "[AGAT]15", 15, 812), (".", "AGATn", "[AGAT]13", 13, 188)]
    sample, model = build(rows)
    config = default_config()
    candidates = dc.candidate_alleles(sample, model, config, "AUT0")
    fit = dc.LocusFit("AUT0", candidates, [(2, 2)], 0.75, config.tolerance)
    plausible = {tuple(sorted(g * 2 if len(g) == 1 else g)) for g in fit.plausible["minor"]}
    assert len(plausible) > 1  # the scenario has to be a real tie, or nothing below is checked
    for want in [(13.0, 13.0), (13.0, 15.0), (15.0, 15.0), (12.0, 14.0)]:
        got = _in_possibilities(sample, model, config, 0.75, "AUT0", "minor", list(want), 2, 0)
        assert got == (1 if want in plausible else 0)


def test_parse_name_takes_the_codes_and_ratios_the_builder_allows():
    assert parse_name("C9_T1") == ("C", 9.0, "T", 1.0)
    assert parse_name("C19_P1") == ("C", 19.0, "P", 1.0)
    # pins the flexibility parse_name's docstring promises
    assert parse_name("AB2.5_C1") == ("AB", 2.5, "C", 1.0)


def test_parse_name_returns_none_on_a_name_that_is_not_a_mixture():
    # a stray directory under --runs has to skip, not kill the whole sweep
    for name in ("notes", "C9", "C_T", "C9_T1_extra", "9_1"):
        assert parse_name(name) is None


def test_a_dropout_the_run_refused_is_not_scored(tmp_path):
    # score_run rebuilds the fit from molecules.tsv, which is written before the filters ran,
    # so it has to honour the run's own dropout record or it grades calls the profiles lack
    run_dir = tmp_path / "C3_P1"
    run_dir.mkdir()
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"qc": {"phi": 0.75, "n_males": 2, "n_females": 0}})
    )
    (run_dir / "molecules.tsv").write_text(
        "locus\tsnp_haplotype\tstructure_class\tmotif\tCE\tn_reads\n"
        "AUT0\t.\tAGATn\t[AGAT]15\t15\t375\n"
        "AUT0\t.\tAGATn\t[AGAT]17\t17\t375\n"
        "AUT0\t.\tAGATn\t[AGAT]12\t12\t125\n"
        "AUT0\t.\tAGATn\t[AGAT]14\t14\t125\n"
        "DROPME\t.\tAGATn\t[AGAT]10\t10\t5\n"
    )
    (run_dir / "informative_snps.tsv").write_text("locus\tindex\tpos\trsid\tref\talt\n")
    (run_dir / "locus_status.tsv").write_text(
        "locus\tstatus\tdetail\nDROPME\tamplification_dropout\tshare 0.00100 vs expected 0.50000\n"
    )
    stutter = tmp_path / "stutter.tsv"
    stutter.write_text(
        "locus\tsr_minus\tsr_plus\tsd_minus\tsd_plus\tn_obs\n"
        "AUT0\t0.08\t0.04\t0.0\t0.0\t9\n"
        "DROPME\t0.08\t0.04\t0.0\t0.0\t9\n"
    )
    truths = {
        "C": {"AUT0": (15.0, 17.0), "DROPME": (10.0, 10.0)},
        "P": {"AUT0": (12.0, 14.0), "DROPME": (10.0, 10.0)},
    }
    rows = score_run(run_dir, truths, default_config(), str(stutter))
    assert {row["locus"] for row in rows} == {"AUT0"}


def _fake_merge(parts, target, sample):
    Path(target).parent.mkdir(parents=True, exist_ok=True)
    Path(target).write_bytes(b"")


def _pool_fixtures(tmp_path, iso_files):
    iso = tmp_path / "iso"
    iso.mkdir()
    src = tmp_path / "src"
    src.mkdir()
    for barcode in ("10", "11"):
        (src / f"{barcode}_prepped.bam").write_bytes(b"")
    for locus, barcode in iso_files:
        (iso / f"{locus}_{barcode}_prepped{bm.ISO_SUFFIX}").write_bytes(b"")
    return src, iso


def test_an_interrupted_pool_is_not_cached_as_finished(tmp_path, monkeypatch):
    # genome.bam lands before the iso merges, so caching on it directly passed a truncated
    # pool off as complete and every later mixture quietly built from it
    src, iso = _pool_fixtures(tmp_path, [("AUT0", "10"), ("AUT0", "11"), ("VWA", "10")])
    monkeypatch.setattr(bm, "read_count", lambda bam: 0)
    calls = []

    def dying_merge(parts, target, sample):
        calls.append(target)
        if len(calls) == 2:  # the first iso merge
            raise RuntimeError("interrupted")
        _fake_merge(parts, target, sample)

    monkeypatch.setattr(bm, "_merge_tagged", dying_merge)
    with pytest.raises(RuntimeError):
        bm.pool("C", ["10", "11"], src, str(iso), tmp_path / "pooled")
    assert not (tmp_path / "pooled" / "C").exists()

    monkeypatch.setattr(bm, "_merge_tagged", _fake_merge)
    out = bm.pool("C", ["10", "11"], src, str(iso), tmp_path / "pooled")
    assert (out / "genome.bam").exists()
    assert (out / "iso" / "VWA.bam").exists()


def test_the_pool_loci_are_the_union_over_barcodes(tmp_path, monkeypatch):
    # a replicate with zero reads at a locus writes no bam; the locus still pools from the
    # barcodes that have it, the way mix() already unions over components
    src, iso = _pool_fixtures(
        tmp_path, [("AUT0", "11"), ("VWA", "10"), ("VWA", "11"), ("DYS391", "10")]
    )
    monkeypatch.setattr(bm, "read_count", lambda bam: 0)
    monkeypatch.setattr(bm, "_merge_tagged", _fake_merge)
    out = bm.pool("C", ["10", "11"], src, str(iso), tmp_path / "pooled")
    assert sorted(p.name for p in (out / "iso").iterdir()) == [
        "AUT0.bam",
        "DYS391.bam",
        "VWA.bam",
    ]
