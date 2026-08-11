"""The grouped calibrator decides what the peel does, and nothing exercised it."""

import pytest

from mixmastr.sample_analysis.calibrate_grouped import calibrate_grouped, unit_lengths


def catalogue(tmp_path, motifs):
    """A locus catalogue dir holding one *_Structure_Variant.tsv per locus."""
    for locus, rows in motifs.items():
        lines = ["Locus\tFull_Motif\tCE\tSTRUCTURE_TYPE\tAnnotation"]
        lines += [f"{locus}\t{motif}\t{ce}\tSimple\t." for motif, ce in rows]
        (tmp_path / f"{locus}_Structure_Variant.tsv").write_text("\n".join(lines) + "\n")
    return str(tmp_path)


def test_unit_length_comes_from_the_longest_run(tmp_path):
    # counting every repeating block made DYS19 a dinucleotide: its three [TA] blocks outvote the
    # two [TCTA] ones, and it landed in a group of its own
    loci_dir = catalogue(
        tmp_path,
        {
            "TETRA": [("[TCTA]12", 12), ("[TCTA]13", 13)],
            "DYS19LIKE": [
                ("[TCTA]12_[CCTA]1_[TCTA]3_[TA]6_[ACAC]1_[TA]5_[ATAC]1_[TA]5", 15),
                ("[TCTA]13_[CCTA]1_[TCTA]3_[TA]6_[ACAC]1_[TA]5_[ATAC]1_[TA]5", 16),
            ],
        },
    )
    lengths = unit_lengths(loci_dir)
    assert lengths["TETRA"] == 4
    assert lengths["DYS19LIKE"] == 4


def test_the_shipped_data_pools_into_unit_length_groups(tmp_path):
    # the real check that matters: it runs on the shipped tables and puts every locus in a group
    out = tmp_path / "grouped.tsv"
    n_loci, n_groups = calibrate_grouped(
        "assets/single_source/combined_summary_sup5.2.tsv", out, "assets/truth"
    )
    assert n_loci > 40
    assert 2 <= n_groups <= 6  # tri, tetra, penta and hexa on this panel
    rows = out.read_text().splitlines()
    assert rows[0].startswith("locus\t")
    assert len(rows) - 1 == n_loci


def test_every_locus_in_a_group_gets_the_same_number(tmp_path):
    # this is the whole point of the grouped table, and what makes it a measurement of what
    # pooling costs rather than a table to run with
    out = tmp_path / "grouped.tsv"
    calibrate_grouped("assets/single_source/combined_summary_sup5.2.tsv", out, "assets/truth")
    ratios = {}
    for line in out.read_text().splitlines()[1:]:
        f = line.split("\t")
        ratios[f[0]] = f[1]
    assert ratios["TH01"] == ratios["VWA"]  # both tetranucleotides, both take the group value
    assert float(ratios["TH01"]) > 0.05  # and it is far from TH01's own 0.015


def test_a_missing_truth_dir_is_an_error(tmp_path):
    with pytest.raises((RuntimeError, ValueError, FileNotFoundError)):
        calibrate_grouped(
            "assets/single_source/combined_summary_sup5.2.tsv",
            tmp_path / "out.tsv",
            str(tmp_path / "nope"),
        )
