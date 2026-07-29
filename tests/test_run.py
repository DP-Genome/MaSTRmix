"""What a profile is allowed to claim, and what gets written down when a locus doesn't make it
into one."""

from mixmastr.io import Sample
from mixmastr.run import (
    drop_uncalibrated,
    write_assignments,
    write_locus_status,
    write_possibilities,
    write_profile,
)
from mixmastr.stutter import LocusStutter, StutterModel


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
    )
    assert read(path) == [
        "locus\tcontributor\tallele1\tallele2\treason",
        "AUT0\tmajor\t15\t15\thomozygous",
        "AUT0\tminor\t.\t.\tno chromosome at this locus",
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
