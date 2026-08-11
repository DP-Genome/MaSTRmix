"""The config is the only source of every threshold, so a bad one has to be caught at load."""

from dataclasses import fields

import pytest

from mastrmix.config import LIMITS, Config
from tests.conftest import ROOT

SHIPPED = ROOT / "config/default.toml"


def test_the_shipped_config_loads():
    # a typo in the file that ships should fail this one test by name, not cascade through
    # every test that builds a config
    config = Config.from_toml(SHIPPED)
    assert config.threads >= 1
    assert 0 <= config.noise <= 1


def test_an_unknown_key_is_refused(tmp_path):
    # a typo'd or leftover knob would otherwise surface only as a missing key, never named itself
    path = tmp_path / "c.toml"
    path.write_text(open(SHIPPED).read() + "\nnoize = 0.2\n")
    with pytest.raises(ValueError, match="unknown keys"):
        Config.from_toml(path)


def test_a_missing_key_is_refused(tmp_path):
    path = tmp_path / "c.toml"
    path.write_text(
        "\n".join(x for x in open(SHIPPED).read().splitlines() if not x.startswith("noise"))
    )
    with pytest.raises(ValueError, match="missing keys"):
        Config.from_toml(path)


def test_a_value_out_of_range_is_refused(tmp_path):
    path = tmp_path / "c.toml"
    path.write_text(open(SHIPPED).read().replace("noise = 0.10", "noise = 5.0"))
    with pytest.raises(ValueError, match="noise must be between"):
        Config.from_toml(path)


def test_a_float_where_a_whole_number_belongs_is_refused(tmp_path):
    path = tmp_path / "c.toml"
    path.write_text(open(SHIPPED).read().replace("threads = 16", "threads = 16.0"))
    with pytest.raises(ValueError, match="threads must be a whole number"):
        Config.from_toml(path)


def test_an_unknown_ratio_source_is_refused(tmp_path):
    path = tmp_path / "c.toml"
    path.write_text(
        open(SHIPPED).read().replace('ratio_priority = "Y"', 'ratio_priority = "depth"')
    )
    with pytest.raises(ValueError, match="ratio_priority must be one of"):
        Config.from_toml(path)


def test_every_numeric_knob_has_a_range():
    # a knob added to the dataclass but forgotten in LIMITS would never be range-checked
    assert set(LIMITS) == {f.name for f in fields(Config)} - {"ratio_priority"}
