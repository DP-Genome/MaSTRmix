"""What a profile is allowed to claim, and what gets written down when a locus doesn't make it
into one."""

import json

import pytest

from mastrmix.io import BadInput, Sample
from mastrmix.run import (
    DEFAULT_BED,
    DEFAULT_LOCI,
    DEFAULT_PANEL,
    EXIT_BAD_INPUT,
    EXIT_NO_DATA,
    EXIT_NO_RATIO,
    EXIT_OK,
    EXIT_SINGLE_SOURCE,
    EXIT_UNSUPPORTED,
    check_inputs,
    drop_uncalibrated,
    main,
    write_assignments,
    write_locus_status,
    write_manifest,
    write_peeled,
    write_possibilities,
    write_profile,
    write_tsv,
)
from mastrmix.sample_analysis.qc import SampleQC
from mastrmix.sample_analysis.stutter import LocusStutter, StutterModel
from tests.conftest import ROOT, default_config


def main_with(argv):
    """Run main() with a given argv, since it reads sys.argv through argparse."""
    import sys

    saved = sys.argv
    sys.argv = ["mastrmix", *argv]
    try:
        return main()
    finally:
        sys.argv = saved


def read(path):
    return path.read_text().splitlines()


def test_unresolved_locus_writes_a_dot_not_a_guess(tmp_path):
    # the fit does pick a best split at an unresolved locus, but only by breaking a tie on loop
    # order. put that number in the allele column and anything reading the first three columns
    # takes a guess for a call.
    path = tmp_path / "minor_profile.tsv"
    profile = {"AUT0": [13.0, 15.0], "AUT1": [12.0, 12.0], "DYS391": []}
    method = {"AUT0": "unresolved", "AUT1": "resolved", "DYS391": "not applicable"}
    write_profile(path, profile, method)
    assert read(path) == [
        "locus\tallele1\tallele2\tmethod",
        "AUT0\t.\t.\tunresolved",
        "AUT1\t12\t12\tresolved",
        "DYS391\t.\t.\tnot applicable",
    ]


def test_possibilities_records_what_an_unresolved_call_was_choosing_between(tmp_path):
    # not guessing is only useful if the alternatives end up somewhere
    path = tmp_path / "possibilities.tsv"
    write_possibilities(
        path,
        {
            "AUT0": [
                ("major", (15.0, 15.0), "homozygous"),
                ("minor", (), "no chromosome at this locus"),
            ]
        },
        {"AUT0": "resolved"},
        {"AUT0": "unresolved"},
    )
    # a locus lands here when either side was a near-tie, so the settled side is context. the
    # status column is what tells them apart.
    assert read(path) == [
        "locus\tcontributor\tallele1\tallele2\treason\tmethod",
        "AUT0\tmajor\t15\t15\thomozygous\tresolved",
        "AUT0\tminor\t.\t.\tno chromosome at this locus\tunresolved",
    ]


def test_uncalibrated_loci_are_dropped_and_recorded():
    # an uncalibrated locus reaches the fit unpeeled, so its stutter still looks like an allele.
    # it has to come out of the sample and leave a trace, or the locus just quietly disappears.
    model = StutterModel({"AUT0": LocusStutter(0.08, 0.04, 0.0, 0.0, 9)}, band=2.0)
    sample = Sample(
        "test",
        molecules={
            "AUT0": [(".", "S", "[AGAT]15", 15.0, 100)],
            "D3S1358": [(".", "S", "[AGAT]16", 16.0, 100)],
        },
        depth={"AUT0": 100, "D3S1358": 100},
        informative={"D3S1358"},
    )
    status = []
    dropped = drop_uncalibrated(sample, model, status, allow=False)
    assert dropped == ["D3S1358"]
    assert "D3S1358" not in sample.molecules
    assert "D3S1358" not in sample.depth
    assert "D3S1358" not in sample.informative
    assert status == [("D3S1358", "uncalibrated", "no row in the stutter table, cannot peel")]


def test_allow_uncalibrated_keeps_the_locus_but_still_records_it():
    model = StutterModel({}, band=2.0)
    sample = Sample(
        "test", molecules={"D3S1358": [(".", "S", "[AGAT]16", 16.0, 100)]}, depth={"D3S1358": 100}
    )
    status = []
    drop_uncalibrated(sample, model, status, allow=True)
    assert "D3S1358" in sample.molecules
    assert status[0][1] == "uncalibrated_kept"


def test_locus_status_covers_every_outcome(tmp_path):
    # one row per status main() can emit; the refusal rows carry "-" in the locus column
    path = tmp_path / "locus_status.tsv"
    write_locus_status(
        path,
        [
            ("AUT1", "called", "major resolved, minor unresolved"),
            ("VWA", "ambiguous_reads_dropped", "3 reads, flank haplotype not pinned"),
            ("AUT0", "amplification_dropout", "share 0.00001 vs expected 0.02000"),
            ("-", "more_than_2_profiles", "3 contributors detected"),
            ("D3S1358", "uncalibrated", "no row in the stutter table, cannot peel"),
            ("D18S51", "uncalibrated_kept", "no stutter row; called anyway (--allow-uncalibrated)"),
            ("-", "less_than_2_profiles", "1 contributors detected"),
        ],
    )
    lines = read(path)
    assert lines[0] == "locus\tstatus\tdetail"
    assert [line.split("\t")[0] for line in lines[1:]] == [
        "-",
        "-",
        "AUT0",
        "AUT1",
        "D18S51",
        "D3S1358",
        "VWA",
    ]


def test_assignments_record_the_molecule_behind_each_called_allele(tmp_path):
    # the identity has to survive into the file, not just the CE
    path = tmp_path / "assignments.tsv"
    write_assignments(
        path,
        {
            "VWA": [
                ("major", ("AACT", "AGATn", "[AGAT]16", 16.0), 0.4467),
                ("minor", ("GTTC", "TGGAn", "[TGGA]14", 14.0), 0.0932),
            ]
        },
        {"VWA": "resolved"},
        {"VWA": "unresolved"},
    )
    assert read(path) == [
        "locus\tcontributor\tCE\tsnp_haplotype\tstructure_class\tmotif\tshare\tmethod",
        "VWA\tmajor\t16\tAACT\tAGATn\t[AGAT]16\t0.4467\tresolved",
        "VWA\tminor\t14\tGTTC\tTGGAn\t[TGGA]14\t0.0932\tunresolved",
    ]


def test_check_inputs_names_every_missing_file_at_once(tmp_path):
    # a run that dies on the first missing path makes you rerun to find the second
    problems = check_inputs(
        str(tmp_path / "nomix"),
        str(tmp_path / "noassets"),
        str(tmp_path / "no.toml"),
        str(tmp_path / "no_stutter.tsv"),
        str(tmp_path / "no_amp.tsv"),
    )
    joined = " ".join(problems)
    for expected in ("per-locus reads dir", "genome bam", "assets dir", "config file"):
        assert expected in joined
    # the wheel carries no data, so the failure has to say where the data lives
    assert "run from a checkout" in joined
    assert "panel not found" in joined  # the assets opened mid-run are checked too


def test_main_refuses_a_missing_mixture_before_doing_any_work(tmp_path, capsys):
    code = main_with(["nosuch", "--mixtures", str(tmp_path), "--out", str(tmp_path / "out")])
    assert code == EXIT_BAD_INPUT
    assert "not found" in capsys.readouterr().err


def test_main_refuses_a_config_that_does_not_load(tmp_path, capsys):
    mixture = tmp_path / "mix" / "M1"
    (mixture / "iso").mkdir(parents=True)
    (mixture / "genome.bam").write_bytes(b"")
    (mixture / "genome.bam.bai").write_bytes(b"")  # else check_inputs stops on the index first
    bad = tmp_path / "bad.toml"
    bad.write_text("noise = 0.1\n")  # missing every other key
    code = main_with(
        [
            "M1",
            "--mixtures",
            str(tmp_path / "mix"),
            "--out",
            str(tmp_path / "out"),
            "--config",
            str(bad),
        ]
    )
    assert code == EXIT_BAD_INPUT
    assert "bad config file" in capsys.readouterr().err


def test_a_mistyped_command_line_exits_bad_input_not_no_data(capsys):
    # pins the exit code _ArgumentParser exists to fix
    with pytest.raises(SystemExit) as caught:
        main_with(["M1"])  # missing the required --mixtures
    assert caught.value.code == EXIT_BAD_INPUT
    assert "usage" in capsys.readouterr().err


def test_write_tsv_and_write_peeled_round_trip(tmp_path):
    path = tmp_path / "rows.tsv"
    write_tsv(path, ("a", "b"), [(1, "x"), (2, "y")])
    assert path.read_text().splitlines() == ["a\tb", "1\tx", "2\ty"]

    model = StutterModel({"AUT0": LocusStutter(0.1, 0.0, 0.0, 0.0, 9)}, band=2.0)
    sample = Sample(
        "m", {"AUT0": [(".", "AGATn", "[AGAT]12", 12.0, 100.0)]}, {"AUT0": 100.0}, set()
    )
    peeled = tmp_path / "peeled.tsv"
    write_peeled(peeled, sample, model)
    lines = peeled.read_text().splitlines()
    assert lines[0].split("\t")[0] == "locus"
    assert lines[1].startswith("AUT0\t")


def test_the_manifest_records_the_assets_and_the_flag(tmp_path):
    # the panel decides which loci have a SNP axis and --allow-uncalibrated decides which get
    # called, so a manifest without them describes a different run
    import argparse
    import json

    from mastrmix.sample_analysis.qc import SampleQC

    args = argparse.Namespace(
        mixture="M1",
        allow_uncalibrated=True,
        assets="assets",
        loci_dir=None,
        mixtures="mix",
        out="out",
    )
    qc_result = SampleQC(2, 2, 0, 0.75, (0.7, 0.8), "Y", 0.75, None, 0.74)
    path = tmp_path / "manifest.json"
    write_manifest(path, args, default_config(), qc_result, {"panel": tmp_path}, {"loci": 40})
    manifest = json.loads(path.read_text())
    assert manifest["options"]["allow_uncalibrated"] is True
    # a defaulted --loci-dir is resolved before recording, like every other defaulted asset
    assert manifest["options"]["loci_dir"] == f"assets/{DEFAULT_LOCI}"
    assert "panel" in manifest["inputs"]


def test_a_refused_run_still_writes_the_documented_files(tmp_path):
    # a reader finding no minor_profile.tsv cannot tell a refused run from a crashed one
    path = tmp_path / "minor_profile.tsv"
    write_profile(path, {}, {}, {})
    assert path.read_text().splitlines() == [
        "locus\tallele1\tallele2\tmethod\thaplotype1\thaplotype2\tstructure1\tstructure2"
    ]


def test_a_bam_with_no_index_is_reported_before_the_run_starts(tmp_path):
    # pysam only complains once the flank SNP stage opens it, several minutes in
    mixture = tmp_path / "mix" / "M1"
    (mixture / "iso").mkdir(parents=True)
    (mixture / "genome.bam").write_bytes(b"")
    problems = check_inputs(
        str(mixture),
        "assets",
        "config/default.toml",
        "config/stutter_ratios.tsv",
        "config/locus_amplification.tsv",
    )
    assert any("samtools index" in p for p in problems)


# phi 0.75, one locus: major het 15/17, minor het 12/14 - the split test_deconvolve resolves,
# so the fit's answer through main() is known
TWO_PERSON_MOLECULES = [
    ("AUT0", ".", "AGATn", "[AGAT]15", 15.0, 375.0),
    ("AUT0", ".", "AGATn", "[AGAT]17", 17.0, 375.0),
    ("AUT0", ".", "AGATn", "[AGAT]12", 12.0, 125.0),
    ("AUT0", ".", "AGATn", "[AGAT]14", 14.0, 125.0),
]


def pipeline_layout(tmp_path):
    """Argv for a main() run whose inputs all exist, so check_inputs lets it through.

    Only run_pipeline and qc_from_bam touch an aligner or a real bam, so a test stubs those two
    names and everything else in main() - the writers, the peel, the fit - runs for real.
    """
    mixture = tmp_path / "mix" / "M1"
    (mixture / "iso").mkdir(parents=True)
    (mixture / "genome.bam").write_bytes(b"")
    (mixture / "genome.bam.bai").write_bytes(b"")
    assets = tmp_path / "assets"
    for name in (DEFAULT_PANEL, DEFAULT_BED):
        (assets / name).parent.mkdir(parents=True, exist_ok=True)
        (assets / name).write_text("")
    (assets / DEFAULT_LOCI).mkdir(parents=True)
    stutter = tmp_path / "stutter.tsv"
    stutter.write_text(
        "locus\tsr_minus\tsr_plus\tsd_minus\tsd_plus\tn_obs\nAUT0\t0.08\t0.04\t0.0\t0.0\t9\n"
    )
    amplification = tmp_path / "amp.tsv"
    amplification.write_text("locus\texpected_share\n")
    argv = [
        "M1",
        "--mixtures",
        str(tmp_path / "mix"),
        "--assets",
        str(assets),
        "--out",
        str(tmp_path / "out"),
        "--config",
        str(ROOT / "config" / "default.toml"),
        "--stutter",
        str(stutter),
        "--amplification",
        str(amplification),
    ]
    return argv, tmp_path / "out" / "M1"


def stub_pipeline(monkeypatch, qc_result):
    # main() reaches both through its module globals, so setattr there is enough
    monkeypatch.setattr(
        "mastrmix.run.run_pipeline", lambda *a, **k: (list(TWO_PERSON_MOLECULES), [], [], [])
    )
    monkeypatch.setattr("mastrmix.run.qc_from_bam", lambda *a, **k: qc_result)


def test_a_single_source_run_is_refused_with_every_documented_file(tmp_path, monkeypatch):
    argv, out = pipeline_layout(tmp_path)
    stub_pipeline(
        monkeypatch, SampleQC(1, 1, 0, None, (0.0, 0.0), "single-source", None, None, None)
    )
    code = main_with(argv)
    assert code == EXIT_SINGLE_SOURCE
    profile_header = (
        "locus\tallele1\tallele2\tmethod\thaplotype1\thaplotype2\tstructure1\tstructure2"
    )
    assert read(out / "major_profile.tsv") == [profile_header]
    assert read(out / "minor_profile.tsv") == [profile_header]
    assert read(out / "possibilities.tsv") == [
        "locus\tcontributor\tallele1\tallele2\treason\tmethod"
    ]
    # same header as a successful run, so a stale assignments.tsv cannot survive a rerun
    assert read(out / "assignments.tsv") == [
        "locus\tcontributor\tCE\tsnp_haplotype\tstructure_class\tmotif\tshare\tmethod"
    ]
    assert "-\tless_than_2_profiles\t1 contributors detected" in read(out / "locus_status.tsv")
    manifest = json.loads((out / "run_manifest.json").read_text())
    assert manifest["qc"]["phi"] is None
    assert manifest["qc"]["n_contributors"] == 1


def test_three_contributors_are_refused_as_unsupported(tmp_path, monkeypatch):
    argv, out = pipeline_layout(tmp_path)
    stub_pipeline(monkeypatch, SampleQC(3, 2, 1, None, (0.0, 0.0), "unsupported", None, None, None))
    code = main_with(argv)
    assert code == EXIT_UNSUPPORTED
    assert "-\tmore_than_2_profiles\t3 contributors detected" in read(out / "locus_status.tsv")


def test_a_pipeline_failure_exits_no_data_with_no_profiles(tmp_path, monkeypatch, capsys):
    argv, out = pipeline_layout(tmp_path)

    def broken(*args, **kwargs):
        raise RuntimeError("no per-locus reads found")

    monkeypatch.setattr("mastrmix.run.run_pipeline", broken)
    code = main_with(argv)
    assert code == EXIT_NO_DATA
    assert "pipeline failed" in capsys.readouterr().err
    assert not (out / "molecules.tsv").exists()
    assert not (out / "major_profile.tsv").exists()


def test_a_two_person_run_exits_ok_and_calls_the_locus(tmp_path, monkeypatch):
    argv, out = pipeline_layout(tmp_path)
    stub_pipeline(monkeypatch, SampleQC(2, 2, 0, 0.75, (0.7, 0.8), "Y", 0.75, None, 0.74))
    code = main_with(argv)
    assert code == EXIT_OK
    assert read(out / "major_profile.tsv")[1].startswith("AUT0\t15\t17\tresolved")
    assert read(out / "minor_profile.tsv")[1].startswith("AUT0\t12\t14\tresolved")
    assert (out / "assignments.tsv").exists()
    assert any(line.startswith("AUT0\tcalled") for line in read(out / "locus_status.tsv"))
    manifest = json.loads((out / "run_manifest.json").read_text())
    assert manifest["counts"]["loci_fitted"] == 1


def test_a_missing_tool_or_bad_asset_exits_bad_input_not_no_data(tmp_path, monkeypatch, capsys):
    # a batch harness triaging exit codes must not read a broken install as an empty sample
    argv, out = pipeline_layout(tmp_path)

    def broken(*args, **kwargs):
        raise BadInput("minimap2 is not installed or not on PATH")

    monkeypatch.setattr("mastrmix.run.run_pipeline", broken)
    code = main_with(argv)
    assert code == EXIT_BAD_INPUT
    assert "bad input" in capsys.readouterr().err


def test_two_contributors_with_no_ratio_get_their_own_verdict(tmp_path, monkeypatch, capsys):
    # phi can be None with two real contributors - that is not "less than 2 profiles"
    argv, out = pipeline_layout(tmp_path)
    stub_pipeline(monkeypatch, SampleQC(2, 1, 1, None, (0.0, 0.0), "none", None, None, None))
    code = main_with(argv)
    assert code == EXIT_NO_RATIO
    assert "no usable mixture ratio" in capsys.readouterr().out
    assert "-\tno_usable_ratio\t2 contributors, every ratio estimator returned nothing" in read(
        out / "locus_status.tsv"
    )
    assert (out / "assignments.tsv").exists()


def test_zero_contributors_is_no_data_not_unsupported(tmp_path, monkeypatch):
    argv, out = pipeline_layout(tmp_path)
    stub_pipeline(monkeypatch, SampleQC(0, 0, 0, None, (0.0, 0.0), "none", None, None, None))
    code = main_with(argv)
    assert code == EXIT_NO_DATA
    assert "-\tno_data\t0 contributors detected" in read(out / "locus_status.tsv")


def test_the_dropout_row_reproduces_the_decisions_denominator(tmp_path, monkeypatch):
    # dropouts() divides by the baseline-known loci only, so the audit row has to divide by the
    # same total - over every locus, the recorded share cannot reproduce the drop decision
    argv, out = pipeline_layout(tmp_path)
    molecules = list(TWO_PERSON_MOLECULES) + [
        ("MYSTERY", ".", "AGATn", "[AGAT]10", 10.0, 1000.0),
        ("DROPME", ".", "AGATn", "[AGAT]11", 11.0, 10.0),
    ]
    monkeypatch.setattr("mastrmix.run.run_pipeline", lambda *a, **k: (molecules, [], [], []))
    monkeypatch.setattr(
        "mastrmix.run.qc_from_bam",
        lambda *a, **k: SampleQC(2, 2, 0, 0.75, (0.7, 0.8), "Y", 0.75, None, 0.74),
    )
    amp = tmp_path / "amp.tsv"
    amp.write_text("locus\texpected_share\nAUT0\t0.5\nDROPME\t0.5\n")
    code = main_with(argv)
    assert code == EXIT_OK
    # the known-loci total is 1000 + 10, so the decision saw 10/1010, not 10/2010
    assert "DROPME\tamplification_dropout\tshare 0.00990 vs expected 0.50000" in read(
        out / "locus_status.tsv"
    )
