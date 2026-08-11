"""Readers for the pipeline's TSV files plus the Sample object that carries one mixture."""

from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path


class BadInput(RuntimeError):
    """An input file, asset or tool the run cannot go on without.

    run.py exits 1 on these; a plain RuntimeError reads as the sample having no data and exits
    2, which is the wrong verdict for a broken install or a malformed table.
    """


def load_molecules(path):
    """Read molecules.tsv.

    Returns two dicts: molecules[locus] = [(snp, structure_class, motif, ce, reads), ...] and
    depth[locus] = total reads at that locus. Rows with no CE (a read that didn't resolve
    to a length) or a bad number are skipped.
    """
    molecules = defaultdict(list)
    depth = defaultdict(float)
    with open(path) as handle:
        header = handle.readline()  # eat the header; empty file just gives ""
        if not header:
            return {}, {}
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 6:
                continue  # not a full row, skip it
            locus, snp, klass, motif, ce, reads = fields
            if not ce:
                continue
            try:
                ce = float(ce)
                # phasing writes whole counts, but peeled.tsv shares these columns and the
                # peel moves fractional reads, so the reader takes float
                reads = float(reads)
            except ValueError:
                continue  # junk in the CE or reads column
            molecules[locus].append((snp, klass, motif, ce, reads))
            depth[locus] += reads
    return dict(molecules), dict(depth)


def load_informative(path):
    """Return the set of loci listed in informative_snps.tsv (loci with a usable flank SNP)."""
    with open(path) as handle:
        header = handle.readline()
        if not header:
            return set()
        return {line.split("\t", 1)[0] for line in handle if line.strip()}


def load_truth(path):
    """Read a control profile into {LOCUS: sorted [allele1, allele2]}."""
    profile = {}
    with open(path) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            try:
                profile[fields[0].upper()] = sorted([float(fields[1]), float(fields[2])])
            except ValueError:
                continue  # header row or a non-numeric allele, ignore it
    return profile


@dataclass
class Sample:
    """One mixture's data, kept together in one object so it's easy to pass around.
    molecules and depth come from molecules.tsv; informative is the set of loci that have a
    flank SNP we can phase on.
    """

    name: str
    molecules: dict = field(default_factory=dict)
    depth: dict = field(default_factory=dict)
    informative: set = field(default_factory=set)

    @classmethod
    def from_dir(cls, molecule_dir, name):
        molecule_dir = Path(molecule_dir)
        molecules, depth = load_molecules(molecule_dir / "molecules.tsv")
        informative = load_informative(molecule_dir / "informative_snps.tsv")
        return cls(name, molecules, depth, informative)

    def is_informative(self, locus):
        return locus in self.informative
