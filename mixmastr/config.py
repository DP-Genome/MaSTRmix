"""loaded once per run from config/default.toml.
The idea is to have an immutable object so everything is consistent.
values in the toml."""

import tomllib
from dataclasses import dataclass, fields


@dataclass(frozen=True)
class Config:
    # no defaults on purpose: the toml supplies every value
    # frozen so a run can't mutate a threshold mid-flight
    noise: float  # a peak must hold at least this share of a locus's depth to count
    ratio_floor: float  # mixture ratio is read only off peaks above this share
    anchor: float  # a concrete-SNP allele is trusted this low at an informative locus
    min_minor: float  # min minor-base fraction for a SNP to be called informative , posteriori
    min_hap_support: float  # a flank haplotype needs this share of the locus to be treated as real
    min_maf: float  # panel MAF floor for flank SNPs , priori
    min_baseq: int  # skip SNP bases below this Phred quality
    min_mapq: int  # skip reads aligned below this mapping quality when reading flank SNPs
    threads: int  # minimap2 / samtools threads
    min_amplification: float  # drop a locus that amplified below this share of its own level

    @classmethod
    def from_toml(cls, path="config/default.toml"):
        # the toml is the only source of values, so it must define every knob
        with open(path, "rb") as handle:
            data = tomllib.load(handle)
        names = {f.name for f in fields(cls)}
        unknown = sorted(set(data) - names)
        missing = sorted(names - set(data))
        problems = []
        if unknown:
            problems.append(f"unknown keys {unknown}")
        if missing:
            problems.append(f"missing keys {missing}")
        if problems:
            raise ValueError(f"bad config file {path}: " + "; ".join(problems))
        return cls(**data)
