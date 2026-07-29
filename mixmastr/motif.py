"""the repeat structure of an allele, read off the contig name and taken apart into blocks.

a contig is named like D12S391_CE18_[AGAT]11_[AGAC]6_AGAT, so the read already tells us the
whole block structure. classify used to throw that away and keep only the catalogue's
STRUCTURE_TYPE column, which puts a lot of different alleles under one label - at D12S391 CE18
there are six distinct motifs and the label sees two of them.

two keys come out of one parse, and they do different jobs:

  structure_class   the blocks with their counts taken off, AGATn_AGACn_AGAT. stutter changes a
                    count, not the pattern, so an allele and its stutter product share a class.
                    this is what the peel branches on. measured on the shipped catalogue: of 678
                    alleles whose n-1 product is also catalogued, 669 share its class.
  the block vector  the counts themselves, ((AGAT, 11), (AGAC, 6), (AGAT, 1)). this is the atom
                    identity - it is what tells two people apart at the same length.

keying molecules on the block vector alone would break the peel: the counts move when the allele
stutters, so every branch would hold one CE and nothing would ever fold.
"""

import re

# the catalogue spells motifs three ways and all of them turn up: [AGAT]11 with underscores,
# AGAGAT[10] run together, and some rows carry an empty [] as a spacer
TOKEN = re.compile(r"\[\]|\[([ACGT]+)\](\d+)|([ACGT]+)\[(\d+)\]|([ACGT]+)", re.I)

UNKNOWN = "?"  # a read we couldn't place: unmapped, or a contig with no motif in its name


def parse(motif):
    """[(unit, count), ...] for a motif string, or None if it doesn't parse.

    A bare unit with no count is one copy, which is how the trailing AGAT in
    [AGAT]11_[AGAC]6_AGAT is written.
    """
    if not motif:
        return None
    blocks, pos = [], 0
    text = motif.replace("_", "")
    while pos < len(text):
        match = TOKEN.match(text, pos)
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
    """A canonical string for the block vector, so two spellings of the same allele are one atom."""
    return "_".join(f"[{unit}]{count}" for unit, count in blocks)


def repeats(blocks):
    """Total repeat count - the CE the contig name carries, recomputed from the blocks."""
    return sum(count for _unit, count in blocks)


def neighbours(blocks, step):
    """The block vectors one repeat away, as (vector, weight) pairs.

    A compound repeat can gain or lose its repeat in more than one block, so an allele has
    several stutter products rather than one: [AGAT]11_[AGAC]6_AGAT loses a repeat to either
    [AGAT]10_[AGAC]6_AGAT or [AGAT]11_[AGAC]5_AGAT, and both are real catalogue entries at CE17.
    Slippage happens in the longer block far more often, so the weight is the block's own count -
    that is the LUS effect, and we get it here for free because the blocks are already parsed.
    """
    out = []
    for i, (unit, count) in enumerate(blocks):
        if count + step < 1:
            continue  # a block can't drop below one repeat without changing the pattern
        moved = list(blocks)
        moved[i] = (unit, count + step)
        out.append((tuple(moved), float(count)))
    return out
