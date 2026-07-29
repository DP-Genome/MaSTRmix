"""allele calling on top of the stutter peel."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Allele:
    """one called chromosome: (flank SNP, structure, CE) plus its reads after peeling."""

    snp: str
    structure: str
    ce: float
    reads: float


def call_alleles(sample, locus, model, floor):
    """peel stutter per (snp, structure) branch, keep peaks reaching `floor` of locus depth."""
    cutoff = floor * sample.depth[locus]
    peeled = model.resolve(sample.molecules[locus], locus)
    return [
        Allele(snp, structure, ce, reads)
        for (snp, structure, ce), reads in peeled.items()
        if reads >= cutoff
    ]
