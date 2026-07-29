"""allele calling on top of the stutter peel."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Allele:
    """one called chromosome: (flank SNP, structure class, motif, CE) plus its reads after peeling."""

    snp: str
    structure: str
    motif: str
    ce: float
    reads: float


def call_alleles(sample, locus, model, floor):
    """peel stutter per (snp, structure class) branch, keep peaks reaching `floor` of locus depth."""
    cutoff = floor * sample.depth[locus]
    peeled = model.resolve(sample.molecules[locus], locus)
    return [
        Allele(snp, structure, allele, ce, reads)
        for (snp, structure, allele, ce), reads in peeled.items()
        if reads >= cutoff
    ]
