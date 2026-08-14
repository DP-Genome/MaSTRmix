"""How much the structure axis has to work with, locus by locus.

Two people can only be told apart by structure at a shared length if they carry different motifs
there. So the number worth having is: at the length most of the reads sit at, how many motifs are
there and how much of the depth is on the top one. A locus that is 99% one motif has nothing for
the axis to separate, and that's the sample's doing, not the code's.

This reads the full motif off the contig name rather than the STRUCTURE_TYPE label classify keeps,
since the catalogue puts a lot of different motifs under one label. The gap between the two counts
is roughly what the pipeline is currently throwing away.
"""

import re
from collections import Counter, defaultdict

CONTIG = re.compile(r"^[^_]+_CE[0-9.]+_")


def motif_from_contig(contig):
    # contigs look like D12S391_CE18_[AGAT]11_[AGAC]6_AGAT, so the motif is whatever comes after
    # the locus and CE. None when there is nothing to read: an unmapped read, or a name this
    # grammar does not fit. returning "" put those in the counter as a motif of their own, and a
    # panel whose contigs are named differently came out as one motif holding 100% of the depth,
    # which reads as "no structure here" rather than "this was not parsed".
    if not contig or contig == "*":
        return None
    stripped = CONTIG.sub("", contig)
    return None if stripped == contig else stripped


def axis_table(rows):
    """One row per locus summarising what the structure axis has to work with.

    rows are classify's (locus, read_id, contig, ce, structure) tuples. Returns
    (locus, reads, modal_ce, reads_at_modal_ce, motifs_at_modal_ce, top_motif_share,
     motifs_total, structure_types_total, top_motif, unparsed_contigs) sorted by locus.
    """
    by_locus_ce = defaultdict(Counter)  # locus -> CE -> reads
    motifs = defaultdict(lambda: defaultdict(Counter))  # locus -> CE -> motif -> reads
    kinds = defaultdict(set)
    unparsed = Counter()
    for locus, _read_id, contig, ce, structure in rows:
        if not ce and (not contig or contig == "*"):
            continue  # truly unmapped: no length and no contig to blame
        # the structure label is classify's, carried by every mapped read - whether the contig
        # parses has no bearing on it, and counting it only after a successful parse undercounted
        # exactly the loci the unparsed column exists to flag
        if structure:
            kinds[locus].add(structure)
        if not ce:
            # mapped, but the contig name carries no CE token. classify hands these over with
            # ce="" too, and dropping them here made a broken catalogue look thin instead of
            # unparsed
            unparsed[locus] += 1
            continue
        by_locus_ce[locus][ce] += 1
        motif = motif_from_contig(contig)
        if motif is None:
            unparsed[locus] += 1
            continue
        motifs[locus][ce][motif] += 1

    table = []
    for locus in sorted(set(by_locus_ce) | set(unparsed)):
        if locus not in by_locus_ce:
            # every read here sat on a contig the grammar could not read. the locus must still
            # show up, loudly unparsed, rather than fall out of the report - and its reads were
            # still labelled, so the label count is real even when nothing parsed
            table.append((locus, 0, "", 0, 0, 0.0, 0, len(kinds[locus]), "", unparsed[locus]))
            continue
        counts = by_locus_ce[locus]
        # ties by input order made the report depend on SAM record order; equal depth takes the
        # smaller CE, so the report is a function of the data alone. float, because CE is a
        # numeric string and lexical order puts 9 above 18
        modal_ce, at_modal = min(counts.items(), key=lambda kv: (-kv[1], float(kv[0])))
        here = motifs[locus][modal_ce]
        if not here:
            table.append(
                (
                    locus,
                    sum(counts.values()),
                    modal_ce,
                    at_modal,
                    0,
                    0.0,
                    0,
                    len(kinds[locus]),
                    "",
                    unparsed[locus],
                )
            )
            continue
        top_motif, top_reads = here.most_common(1)[0]
        distinct = {motif for ce_motifs in motifs[locus].values() for motif in ce_motifs}
        table.append(
            (
                locus,
                sum(counts.values()),
                modal_ce,
                at_modal,
                len(here),
                round(top_reads / at_modal, 4) if at_modal else 0.0,
                len(distinct),
                len(kinds[locus]),
                top_motif,
                unparsed[locus],
            )
        )
    return table


AXIS_HEADER = (
    "locus",
    "reads",
    "modal_ce",
    "reads_at_modal_ce",
    "motifs_at_modal_ce",
    "top_motif_share",
    "motifs_total",
    "structure_types_total",
    "top_motif",
    "unparsed_contigs",
)
