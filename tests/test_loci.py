"""Chromosome assignment from the bed, for the spellings the name rule gets wrong."""

import pytest

from mastrmix import loci

BED = (
    "chr12\t12297020\t12297095\tD12S391\n"
    "chrX\t149710971\t149711021\tDXS10135\n"
    "chrY\t16631645\t16631895\tY-GATA-H4\n"
    "Y\t25884580\t25884695\tDYF387S1\n"  # bare chromosome, so the chr strip has to cope with both
    "chr1\t100\n"  # truncated row, must not be counted
)


@pytest.fixture
def bed(tmp_path):
    path = tmp_path / "DB.bed"
    path.write_text(BED)
    return path


@pytest.fixture(autouse=True)
def forget_the_bed():
    # the map is module state, so a loaded bed would leak into every later test
    yield
    loci._CHROMOSOMES.clear()


def test_the_bed_is_counted_and_looked_up_case_folded(bed):
    assert loci.load_chromosomes(bed) == 4
    assert loci.chromosome("d12s391") == "chr12"
    assert loci.chromosome("dyf387s1") == "Y"


def test_y_spellings_the_name_rule_misses_are_y_under_the_bed(bed):
    assert not loci.is_y("Y-GATA-H4")  # the name rule reads it as autosomal
    assert not loci.is_y("DYF387S1")
    loci.load_chromosomes(bed)
    assert loci.is_y("Y-GATA-H4")
    assert loci.is_y("DYF387S1")
    assert not loci.is_autosomal("Y-GATA-H4")
    assert not loci.is_autosomal("DYF387S1")


def test_an_x_str_is_neither_y_nor_autosomal(bed):
    loci.load_chromosomes(bed)
    assert loci.is_x("DXS10135")
    assert not loci.is_y("DXS10135")
    assert not loci.is_autosomal("DXS10135")


def test_an_autosome_stays_autosomal_under_the_bed(bed):
    loci.load_chromosomes(bed)
    assert loci.is_autosomal("D12S391")
    assert not loci.is_y("D12S391")
    assert not loci.is_x("D12S391")


def test_with_no_bed_only_the_prefix_rule_answers():
    assert loci.chromosome("DYS19") is None
    assert loci.is_y("DYS19")
    assert not loci.is_x("DXS10135")  # the fallback has no x rule at all


def test_concrete_means_every_position_was_called():
    assert loci.concrete("ACGT")
    assert not loci.concrete("AC.T")
    assert not loci.concrete("AC-T")
