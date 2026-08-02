"""the shipped reference files have to agree with each other."""

import glob
from collections import defaultdict

from mixmastr import motif
from mixmastr.stages.patterns import ANNOTATION, PREFIX


def catalogue():
    # the key classify builds to look a contig up: LOCUS_CE<ce>_<motif>
    rows = defaultdict(list)
    for path in glob.glob("assets/database/loci/*_Structure_Variant.tsv"):
        for line in open(path).readlines()[1:]:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4 and f[0] != "Locus":
                rows[f"{f[0]}_CE{f[2]}_{f[1]}"].append(f[3])
    return rows


def contigs():
    out = []
    for path in glob.glob("assets/database/loci/*.fa"):
        out += [line[1:].strip() for line in open(path) if line.startswith(">")]
    return out


def test_every_contig_motif_parses():
    # a contig whose motif won't parse loses its structure and lands in one Unclassified bin.
    # the Y references carry a trailing SNP annotation, which is why patterns strips it.
    bad = [
        c for c in contigs() if c != "*" and not motif.parse(ANNOTATION.sub("", PREFIX.sub("", c)))
    ]
    assert not bad, f"{len(bad)} contigs give no motif, e.g. {bad[:3]}"


def test_no_two_catalogue_rows_disagree_on_a_label():
    # load_structure_types keeps the last row it reads, so two rows with one key and different
    # labels would resolve by glob order
    clashes = {k: set(v) for k, v in catalogue().items() if len(set(v)) > 1}
    assert not clashes, f"{len(clashes)} keys carry conflicting labels: {list(clashes)[:3]}"


def test_the_calibration_tables_cover_the_same_loci():
    # a locus with an amplification row but no stutter row can't be peeled, so run.py refuses to
    # call it. that is deliberate, but it should be a known gap rather than a surprise.
    stutter = {line.split("\t")[0] for line in open("config/stutter_ratios.tsv").readlines()[1:]}
    amplification = {
        line.split("\t")[0] for line in open("config/locus_amplification.tsv").readlines()[1:]
    }
    assert stutter <= amplification, (
        f"stutter rows with no amplification row: {stutter - amplification}"
    )
    assert amplification - stutter == {"D19S433", "D3S1358", "PENTAD"}
