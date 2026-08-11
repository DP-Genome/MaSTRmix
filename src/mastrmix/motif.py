"""the repeat structure of an allele, taken apart into blocks.

a contig is named like D12S391_CE18_[AGAT]11_[AGAC]6_AGAT, so the read already carries its whole
block structure. one parse gives two keys: the class (counts stripped) branches the peel, since
stutter changes a count and not the pattern, and the block counts are the atom identity, since
that is what tells two people apart at the same length. keying on the counts alone would break
the peel - they move when the allele stutters, so every branch would hold one CE.
"""

import re
from collections import Counter

# the catalogue spells motifs three ways and all of them turn up: [AGAT]11 with underscores,
# AGAGAT[10] run together, and some rows carry an empty [] as a spacer
TOKEN = re.compile(r"\[\]|\[([ACGT]+)\](\d+)|([ACGT]+)\[(\d+)\]|([ACGT]+)", re.I)

UNKNOWN = "?"  # a read we couldn't place: unmapped, or a contig with no motif in its name


def parse(motif):
    """[(unit, count), ...] for a motif string, or None if it doesn't parse.

    a bare unit with no count is one copy, the way the trailing AGAT in [AGAT]11_[AGAC]6_AGAT is
    written. split on the underscore first - TAGA_CAGA_TAGA is three one-copy blocks, and running
    them together reads them as one twelve-base unit.
    """
    if not motif:
        return None
    blocks = []
    for piece in motif.split("_"):
        pos = 0
        while pos < len(piece):
            match = TOKEN.match(piece, pos)
            if not match:
                return None
            if match.group(0) == "[]":
                pass  # spacer, carries no block
            elif match.group(1):
                blocks.append((match.group(1).upper(), int(match.group(2))))
            elif match.group(3):
                blocks.append((match.group(3).upper(), int(match.group(4))))
            else:
                blocks.append((match.group(5).upper(), 1))
            pos = match.end()
    return blocks or None


def structure_class(blocks):
    # the pattern with the counts dropped. a count of one is written bare, the way the catalogue
    # writes it, so a block that sheds its last repeat doesn't silently change the class
    return "_".join(f"{unit}n" for unit, _count in blocks)


def allele(blocks):
    # a canonical string for the block vector, so two spellings of one allele are one atom
    return "_".join(f"[{unit}]{count}" for unit, count in blocks)


def repeats(blocks):
    # whole repeats plus leftover bases / 10, so TCTA_[TCTG]3_TC_[TCTA]11 comes out 15.2.
    # not the locus's CE designation for 15 of the 44 loci, which carry a constant offset because
    # the allele name counts only the variable region - the pipeline takes CE off the contig name
    # and steps it directly, so nothing in it calls this; the tests keep it to check that a parse
    # and its lattice steps add up.
    if not blocks:
        return 0.0
    lengths = Counter(len(unit) for unit, _count in blocks)
    unit_length = max(lengths, key=lambda n: (lengths[n], n))
    whole = sum(count for unit, count in blocks if len(unit) == unit_length)
    spare = sum(count * len(unit) for unit, count in blocks if len(unit) != unit_length)
    return whole + spare / 10.0


def neighbours(blocks, step):
    """The block vectors one repeat away, as (vector, weight) pairs.

    a compound repeat can lose its repeat in either block, so an allele has several stutter
    products rather than one: [AGAT]11_[AGAC]6_AGAT goes to [AGAT]10_[AGAC]6_AGAT or
    [AGAT]11_[AGAC]5_AGAT, both real catalogue entries at CE17. slippage happens in the longer
    block more often, so the weight is the block's own count - that is the LUS effect.

    only blocks spelling the locus's own unit move. stepping a block of a different length is not
    a one-repeat step at all: DYS19's [TA] blocks are 2bp, so dropping one shortens the allele by
    half a repeat, and DYS448's [AGAT] is 4bp against a 6bp locus. the unit is taken from the
    block holding the longest run, which is the one the locus is named for.
    """
    longest = max(count for _unit, count in blocks)
    unit_length = len(next(unit for unit, count in blocks if count == longest))
    out = []
    for i, (unit, count) in enumerate(blocks):
        if len(unit) != unit_length:
            continue
        if count + step < 1:
            continue  # a block can't drop below one repeat without changing the pattern
        moved = list(blocks)
        moved[i] = (unit, count + step)
        out.append((tuple(moved), float(count)))
    return out
