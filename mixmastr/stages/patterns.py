"""one row per read: its allele fields plus an aligned flank-SNP pattern.

one char per covered SNP in a fixed position order (so reads at a locus line up): the base,
"-" for a deletion, "." for not covered. the legend maps each column back to its SNP.
"""

import re
from collections import defaultdict

# what to strip off a contig name to leave the motif. the locus and CE at the front, and on the Y
# references a SNP annotation, which comes in several shapes: trailing after an underscore
# (_+14T>A, _+3AAAG>-, _-103.1->G, _-4C_A) or inline in brackets ([38T>C]). all of them start
# with a signed offset or contain a ">", and none of them is part of the repeat structure.
# leaving them on made the motif unparseable, so those reads lost their structure entirely.
PREFIX = re.compile(r"^[^_]+_CE[0-9.]+_")
ANNOTATION = re.compile(r"\[[^\]]*>[^\]]*\]|_[+-]\d.*$")


def patterns(join_rows, panel_path):
    """(pattern_rows, legend_rows).

    pattern_rows: (read_id, locus, CE, motif, structure, pattern)
    legend_rows:  (locus, index, pos, rsid, ref, alt)
    """
    reads, positions = [], {}
    for locus, read_id, contig, ce, structure, _n_snps, snps in join_rows:
        motif = "" if contig == "*" else ANNOTATION.sub("", PREFIX.sub("", contig))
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
    """pos -> (rsid, ref, alt), with every alt at a site rather than only the first.

    1369 positions in the shipped panel are multi-allelic: same chromosome, same position, same
    ref, two alts. Keeping the first meant informative_snps.tsv named one of them and a reader
    comparing a base against that column would call the other a miscall.
    """
    rsids, refs, alts = {}, {}, defaultdict(list)
    with open(panel_path) as handle:
        col = {name: i for i, name in enumerate(handle.readline().rstrip("\n").split("\t"))}
        for line in handle:
            f = line.rstrip("\n").split("\t")
            pos = int(f[col["pos_hg38"]])
            rsids.setdefault(pos, f[col["rsid"]])
            refs.setdefault(pos, f[col["ref"]])
            if f[col["alt"]] not in alts[pos]:
                alts[pos].append(f[col["alt"]])
    return {pos: (rsids[pos], refs[pos], ",".join(alts[pos])) for pos in rsids}
