"""What a profile is allowed to claim, and what gets written down when a locus doesn't make it
into one."""

from mastrmix.io import Sample
from mastrmix.run import (
    EXIT_BAD_INPUT,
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
from mastrmix.sample_analysis.stutter import LocusStutter, StutterModel
from tests.conftest import default_config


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
    model = StutterModel({"AUT0": LocusStutter(0.08, 0.04, 0.0, 0.0, 9)})
    sample = Sample(
        "test",
        molecules={"AUT0": [(".", "S", 15.0, 100)], "D3S1358": [(".", "S", 16.0, 100)]},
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
    model = StutterModel({})
    sample = Sample("test", molecules={"D3S1358": [(".", "S", 16.0, 100)]}, depth={"D3S1358": 100})
    status = []
    drop_uncalibrated(sample, model, status, allow=True)
    assert "D3S1358" in sample.molecules
    assert status[0][1] == "uncalibrated_kept"


def test_locus_status_covers_every_outcome(tmp_path):
    path = tmp_path / "locus_status.tsv"
    write_locus_status(
        path,
        [
            ("AUT1", "called", "major resolved, minor unresolved"),
            ("AUT0", "amplification_dropout", "share 0.00001 vs expected 0.02000"),
            ("D3S1358", "uncalibrated", "no row in the stutter table, cannot peel"),
        ],
    )
    lines = read(path)
    assert lines[0] == "locus\tstatus\tdetail"
    assert [line.split("\t")[0] for line in lines[1:]] == ["AUT0", "AUT1", "D3S1358"]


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


def test_write_tsv_and_write_peeled_round_trip(tmp_path):
    path = tmp_path / "rows.tsv"
    write_tsv(path, ("a", "b"), [(1, "x"), (2, "y")])
    assert path.read_text().splitlines() == ["a\tb", "1\tx", "2\ty"]

    model = StutterModel({"AUT0": LocusStutter(0.1, 0.0, 0.0, 0.0, 9)})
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
        mixture="M1", allow_uncalibrated=True, loci_dir=None, mixtures="mix", out="out"
    )
    qc_result = SampleQC(2, 2, 0, 0.75, (0.7, 0.8), "Y", 0.75, None, 0.74)
    path = tmp_path / "manifest.json"
    write_manifest(path, args, default_config(), qc_result, {"panel": tmp_path}, {"loci": 40})
    manifest = json.loads(path.read_text())
    assert manifest["options"]["allow_uncalibrated"] is True
    assert "panel" in manifest["inputs"]


def test_a_refused_run_still_writes_the_documented_files(tmp_path):
    # a reader finding no minor_profile.tsv cannot tell a refused run from a crashed one
    path = tmp_path / "minor_profile.tsv"
    write_profile(path, {}, {})
    assert path.read_text().splitlines() == ["locus\tallele1\tallele2\tmethod"]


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
