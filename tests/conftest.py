from dataclasses import replace
from pathlib import Path

from mastrmix.config import Config

# relative asset paths only resolve from the repo root, so tests build them from here
ROOT = Path(__file__).resolve().parent.parent


def default_config(**overrides):
    """A Config with the shipped default values, for tests that need one. Read from
    config/default.toml rather than transcribed, so a retuned threshold reaches the suite without
    a hand-copied list going stale; pass overrides to tweak a single knob."""
    return replace(Config.from_toml(ROOT / "config/default.toml"), **overrides)
