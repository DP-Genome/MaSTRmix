"""locus definitions."""

# prefixes that identify a Y-STR
Y_PREFIXES = ("DYS", "YGATA")

# sex markers Amelogenin
SEX_MARKERS = {"AMEL", "AMELOGENIN"}

# any loci to be excluded
# DYS385 is multicopy and could be annoying
EXCLUDE = {"DYS385"}


def is_y(locus):
    # returns true if a locus is a Y-STR
    return locus.upper().startswith(Y_PREFIXES)


def is_autosomal(locus):
    # returns true if a locus is an autoso
    return not is_y(locus) and locus.upper() not in SEX_MARKERS


def concrete(snp):
    # a deletiion in the begining is _ and not covered base is a .
    """True if SNP haplotype is called completely"""
    return "." not in snp and "-" not in snp
