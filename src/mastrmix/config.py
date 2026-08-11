"""Every threshold the run uses, loaded once from config/default.toml.

Frozen, so nothing can move a threshold halfway through a run, and with no defaults on the fields:
the toml is the only place a value comes from, and a missing key is an error rather than a silent
fallback.
"""

import tomllib
from dataclasses import dataclass, fields

# what each knob is allowed to be. checking the names alone let noise = 5.0 through, which calls
# no alleles at all, and threads = 0, which kills minimap2 - both accepted silently.
LIMITS = {
    "noise": (0.0, 1.0),
    "ratio_floor": (0.0, 1.0),
    "anchor": (0.0, 1.0),
    "min_minor": (0.0, 1.0),
    "min_hap_support": (0.0, 1.0),
    "min_maf": (0.0, 0.5),
    "min_baseq": (0, 60),
    "min_mapq": (0, 60),
    "threads": (1, 256),
    "min_amplification": (0.0, 1.0),
    "stutter_band_sd": (0.0, 10.0),
    "max_candidates": (2, 64),
    "tolerance": (0.0, 1.0),
    "min_loci_agree": (1, 100),
    "min_y_loci": (1, 100),
    "female_cutoff": (0.0, 1.0),
    "balanced": (0.0, 0.5),
    "amel_min_mapq": (0, 60),
}

RATIO_SOURCES = ("Y", "informative")


@dataclass(frozen=True)
class Config:
    # no defaults on purpose: the toml supplies every value
    # frozen so a run can't mutate a threshold mid-flight
    noise: float  # a peak must hold at least this share of a locus's depth to count
    ratio_floor: float  # mixture ratio is read only off peaks above this share
    anchor: float  # a concrete-SNP allele is trusted this low at an informative locus
    min_minor: float  # min minor-base fraction for a SNP to count as informative in this sample
    min_hap_support: float  # a flank haplotype needs this share of the locus to be treated as real
    min_maf: float  # panel MAF floor for flank SNPs, applied before any read is looked at
    min_baseq: int  # skip SNP bases below this Phred quality
    min_mapq: int  # skip reads aligned below this mapping quality when reading flank SNPs
    threads: int  # minimap2 / samtools threads
    min_amplification: float  # drop a locus that amplified below this share of its own level
    stutter_band_sd: float  # how many SDs above the expected stutter a peak must sit to be real
    max_candidates: int  # how many peeled atoms the fit considers at a locus
    tolerance: float  # a rival genotype this close to the best makes the call unresolved
    min_loci_agree: int  # this many loci must agree before a chromosome count is trusted
    min_y_loci: int  # fewer clean Y loci than this and the autosomal ratio is used instead
    female_cutoff: float  # male DNA fraction below this means there's a female in the mix
    balanced: float  # within this of 0.5 it's ~1:1 and major/minor stops meaning anything
    amel_min_mapq: int  # min mapping quality for an amelogenin read
    ratio_priority: str  # which phi estimator leads: "Y" or "informative"

    def __post_init__(self):
        for name, (low, high) in LIMITS.items():
            value = getattr(self, name)
            if not isinstance(value, int | float) or isinstance(value, bool):
                raise ValueError(f"{name} must be a number, got {value!r}")
            # threads = 16.0 and max_candidates = 8.5 both passed here and then failed much later,
            # threads in minimap2's argv and max_candidates in the fit, naming neither knob nor file
            if isinstance(low, int) and isinstance(high, int) and not isinstance(value, int):
                raise ValueError(f"{name} must be a whole number, got {value!r}")
            if not low <= value <= high:
                raise ValueError(f"{name} must be between {low} and {high}, got {value}")
        if self.ratio_priority not in RATIO_SOURCES:
            raise ValueError(
                f"ratio_priority must be one of {RATIO_SOURCES}, got {self.ratio_priority!r}"
            )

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
