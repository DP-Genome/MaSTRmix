"""the shipped reference files have to agree with each other."""

import glob
from collections import defaultdict

from mastrmix import motif
from mastrmix.read_prep.patterns import ANNOTATION, PREFIX
from mastrmix.sample_analysis.calibrate import calibrate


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
    # the count check first: both of these read a glob, so a moved assets dir would give an empty
    # list and the assertion below would pass having checked nothing
    assert len(contigs()) > 500, "no contigs found; is assets/database/loci there?"
    bad = [c for c in contigs() if not motif.parse(ANNOTATION.sub("", PREFIX.sub("", c)))]
    assert not bad, f"{len(bad)} contigs give no motif, e.g. {bad[:3]}"


def test_no_two_catalogue_rows_disagree_on_a_label():
    # load_structure_types keeps the last row it reads, so two rows with one key and different
    # labels would resolve by glob order
    assert len(catalogue()) > 500, "no catalogue rows found; is assets/database/loci there?"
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
    # PENTAD is the one locus nothing can measure: all three references are heterozygous a single
    # repeat apart there, so neither allele is clear of the other's stutter. naming the whole gap
    # set instead pinned a stale table, and the test failed the moment anyone recalibrated.
    assert amplification - stutter == {"PENTAD"}


def test_the_shipped_calibration_tables_are_what_the_calibrator_produces(tmp_path):
    # the shipped table was written by an older calibrator: it carried DYS385, which the current
    # code excludes, and was missing two loci the current code measures fine. anyone following the
    # README's rebuild step got a different table from the one the results were produced with.
    stutter_out = tmp_path / "stutter.tsv"
    amplification_out = tmp_path / "amplification.tsv"
    calibrate(
        "assets/single_source/combined_summary_sup5.2.tsv",
        stutter_out,
        amplification_out,
    )
    # whole files, not just locus names: the sr/sd values set the peel band, so a hand-edited
    # ratio has to fail here too. the rebuild is deterministic, which makes byte equality safe
    assert stutter_out.read_text() == open("config/stutter_ratios.tsv").read()
    assert amplification_out.read_text() == open("config/locus_amplification.tsv").read()
