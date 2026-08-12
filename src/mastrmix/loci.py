"""Which chromosome each locus sits on, and which loci to leave alone.

The chromosome is read from the bed the pipeline already ships, because guessing it from the locus
name only works for the spellings in this panel. Y-GATA-H4 and DYF387S1 read as autosomal under
a name rule, and a panel whose Y markers are spelled that way reports two men as two women: no Y
locus is seen, the male count is zero, and every Y locus goes uncalled.

Call load_chromosomes once with the bed. Until then the name rule stands in, which is enough for
the shipped panel but is not something to rely on.
"""

# prefixes that identify a Y-STR when no bed has been loaded
Y_PREFIXES = ("DYS", "YGATA")

# sex markers Amelogenin
SEX_MARKERS = {"AMEL", "AMELOGENIN"}

# loci to leave out entirely. DYS385 is multicopy, so its two peaks are not two alleles and the
# whole model is wrong there. a different panel with different multicopy markers edits this set.
EXCLUDE = {"DYS385"}


def is_excluded(locus):
    # every other locus comparison folds case, and DB.bed spells some markers differently again
    return locus.upper() in EXCLUDE


# locus -> chromosome, empty until load_chromosomes runs
_CHROMOSOMES = {}


def load_chromosomes(db_bed):
    """Read locus -> chromosome from a bed whose fourth column is the locus name.

    Returns how many loci were learned, so a caller can say so rather than carry on with an empty
    map and silently fall back to the name rule.
    """
    _CHROMOSOMES.clear()
    with open(db_bed) as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) >= 4 and fields[0]:
                _CHROMOSOMES[fields[3].upper()] = fields[0]
    return len(_CHROMOSOMES)


def chromosome(locus):
    """The locus's chromosome, or None if no bed has been loaded or it has no row there."""
    return _CHROMOSOMES.get(locus.upper())


def is_y(locus):
    # returns true if a locus is a Y-STR
    chrom = chromosome(locus)
    if chrom is not None:
        return chrom.lower().removeprefix("chr") == "y"
    return locus.upper().startswith(Y_PREFIXES)


def is_autosomal(locus):
    # anything that is not a sex marker or a Y locus - the panel carries autosomal and Y STRs only
    return locus.upper() not in SEX_MARKERS and not is_y(locus)


def concrete(snp):
    """True when every position in the haplotype was called.

    A "." is a position the read did not cover and a "-" is a deletion; neither is a base, so a
    haplotype holding either is not pinned to one allele.
    """
    return "." not in snp and "-" not in snp
