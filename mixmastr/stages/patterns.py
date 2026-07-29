"""one row per read: its allele fields plus an aligned flank-SNP pattern.

one char per covered SNP in a fixed position order (so reads at a locus line up): the base,
"-" for a deletion, "." for not covered. the legend maps each column back to its SNP.
"""

import re


def patterns(join_rows, panel_path):
    """(pattern_rows, legend_rows).

    pattern_rows: (read_id, locus, CE, motif, structure, pattern)
    legend_rows:  (locus, index, pos, rsid, ref, alt)
    """
    reads, positions = [], {}
    for locus, read_id, contig, ce, structure, _n_snps, snps in join_rows:
        motif = "" if contig == "*" else re.sub(r"^[^_]+_CE[0-9.]+_", "", contig)
        bases = {}
        for token in snps.split(";"):
            if not token:
                continue
            pos, base = token.split(":")
            bases[int(pos)] = base
        reads.append((read_id, locus, ce, motif, structure, bases))
        positions.setdefault(locus, set()).update(bases)

    order = {locus: sorted(pos_set) for locus, pos_set in positions.items()}
    meta = _load_panel_meta(panel_path)

    pattern_rows = []
    for read_id, locus, ce, motif, structure, bases in reads:
        pattern = "".join(bases.get(pos, ".") for pos in order[locus])
        pattern_rows.append((read_id, locus, ce, motif, structure, pattern))

    legend_rows = []
    for locus in sorted(order):
        for index, pos in enumerate(order[locus]):
            rsid, ref, alt = meta.get(pos, (".", ".", "."))
            legend_rows.append((locus, index, pos, rsid, ref, alt))

    return pattern_rows, legend_rows


def _load_panel_meta(panel_path):
    # pos -> (rsid, ref, alt), first spelling wins for multi-allelic sites
    meta = {}
    with open(panel_path) as handle:
        col = {name: i for i, name in enumerate(handle.readline().rstrip("\n").split("\t"))}
        for line in handle:
            f = line.rstrip("\n").split("\t")
            meta.setdefault(int(f[col["pos_hg38"]]), (f[col["rsid"]], f[col["ref"]], f[col["alt"]]))
    return meta
