"""Reading the pipeline's TSVs back in: what a row must look like to be kept."""

import pytest

from mastrmix.io import Sample, load_informative, load_molecules, load_truth
from mastrmix.run import INFORMATIVE_HEADER, MOLECULE_HEADER, write_tsv


def write_molecules(path, rows):
    path.write_text("\n".join(["\t".join(MOLECULE_HEADER), *rows]) + "\n")


def test_a_full_row_becomes_a_molecule_and_its_reads_count_toward_depth(tmp_path):
    path = tmp_path / "molecules.tsv"
    write_molecules(path, ["VWA\tAT\tAGATn\t[AGAT]12\t16.0\t120"])
    molecules, depth = load_molecules(path)
    assert molecules == {"VWA": [("AT", "AGATn", "[AGAT]12", 16.0, 120.0)]}
    assert depth == {"VWA": 120.0}


def test_a_read_with_no_length_is_skipped(tmp_path):
    # an unmapped read has an empty CE and never reaches a call, so it must not add depth either
    path = tmp_path / "molecules.tsv"
    write_molecules(path, ["VWA\tAT\tAGATn\t[AGAT]12\t16.0\t100", "VWA\tAT\tUnmapped\t\t\t50"])
    molecules, depth = load_molecules(path)
    assert len(molecules["VWA"]) == 1
    assert depth == {"VWA": 100.0}


def test_a_truncated_or_junk_row_is_skipped_not_fatal(tmp_path):
    path = tmp_path / "molecules.tsv"
    write_molecules(
        path,
        [
            "VWA\tAT\tAGATn\t[AGAT]12\t16.0\t100",
            "VWA\tAT\tAGATn\t[AGAT]12\t16.0",  # five fields
            "VWA\tAT\tAGATn\t[AGAT]12\tsixteen\t100",  # junk CE
            "VWA\tAT\tAGATn\t[AGAT]12\t16.0\tmany",  # junk reads
        ],
    )
    molecules, depth = load_molecules(path)
    assert molecules == {"VWA": [("AT", "AGATn", "[AGAT]12", 16.0, 100.0)]}
    assert depth == {"VWA": 100.0}


def test_fractional_reads_from_the_peel_keep_their_fraction(tmp_path):
    path = tmp_path / "molecules.tsv"
    write_molecules(
        path,
        ["VWA\tA.\tAGATn\t[AGAT]12\t16.0\t0.5", "VWA\tAT\tAGATn\t[AGAT]12\t16.0\t0.5"],
    )
    molecules, depth = load_molecules(path)
    assert {reads for *_identity, reads in molecules["VWA"]} == {0.5}
    assert depth["VWA"] == pytest.approx(1.0)


def test_an_empty_molecules_file_is_no_molecules(tmp_path):
    path = tmp_path / "molecules.tsv"
    path.write_text("")
    assert load_molecules(path) == ({}, {})


def test_informative_loci_are_the_first_column_as_a_set(tmp_path):
    path = tmp_path / "informative_snps.tsv"
    rows = ["VWA\t0\t100\trs1\tA\tT", "VWA\t1\t200\trs2\tC\tG", "TPOX\t0\t900\trs3\tA\tC"]
    path.write_text("\n".join(["\t".join(INFORMATIVE_HEADER), *rows]) + "\n")
    assert load_informative(path) == {"VWA", "TPOX"}


def test_an_empty_informative_file_is_no_loci(tmp_path):
    path = tmp_path / "informative_snps.tsv"
    path.write_text("")
    assert load_informative(path) == set()


def test_truth_alleles_load_sorted_under_an_upper_cased_locus(tmp_path):
    # the header and the non-numeric amelogenin row fall out of the same skip
    path = tmp_path / "truth.tsv"
    path.write_text("Locus\tA1\tA2\nvWA\t18\t16\nAMEL\tX\tY\n")
    assert load_truth(path) == {"VWA": [16.0, 18.0]}


def test_a_sample_round_trips_through_the_files_run_writes(tmp_path):
    # written with run.py's own writer and headers, so a column reorder there cannot pass unseen
    write_tsv(
        tmp_path / "molecules.tsv",
        MOLECULE_HEADER,
        [("VWA", "AT", "AGATn", "[AGAT]12", 16.0, 120)],
    )
    write_tsv(
        tmp_path / "informative_snps.tsv",
        INFORMATIVE_HEADER,
        [("VWA", 0, 100, "rs1", "A", "T")],
    )
    sample = Sample.from_dir(tmp_path, "mix1")
    assert sample.name == "mix1"
    assert sample.molecules == {"VWA": [("AT", "AGATn", "[AGAT]12", 16.0, 120.0)]}
    assert sample.depth == {"VWA": 120.0}
    assert sample.is_informative("VWA") and not sample.is_informative("TPOX")
