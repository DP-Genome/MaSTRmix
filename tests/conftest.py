from pathlib import Path

from mastrmix.config import Config

# the suite reads the shipped assets, and did so by relative path, so it only passed from the
# repo root
ROOT = Path(__file__).resolve().parent.parent


def default_config(**overrides):
    """A Config with the shipped default values, for tests that need one. Config has no field
    defaults now (config/default.toml is the single source of values), so a test constructs one
    explicitly; pass overrides to tweak a single knob."""
    values = {
        "noise": 0.10,
        "ratio_floor": 0.10,
        "anchor": 0.02,
        "min_minor": 0.05,
        "min_hap_support": 0.01,
        "min_maf": 0.05,
        "min_baseq": 0,
        "min_mapq": 0,
        "threads": 16,
        "min_amplification": 0.20,
        "stutter_band_sd": 2.0,
        "max_candidates": 8,
        "tolerance": 0.0075,
        "min_loci_agree": 2,
        "min_y_loci": 5,
        "female_cutoff": 0.85,
        "balanced": 0.05,
        "amel_min_mapq": 20,
        "ratio_priority": "Y",
    }
    return Config(**{**values, **overrides})
