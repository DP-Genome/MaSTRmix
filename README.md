# MaSTRmix

STR mixture deconvolution for Oxford Nanopore long reads.

A long read spans a whole STR locus, so one read carries three things at once: the flanking SNP
haplotype, the repeat block structure, and the repeat length. Stutter changes a block count but
not the haplotype or the pattern, so a stutter product can be traced back to its parent allele
instead of being mistaken for a minor contributor's allele at the same length. MaSTRmix uses that
to split a two-person mixture into major and minor profiles, assigning alleles by read depth
rather than population allele frequencies, so no frequency database is needed.

## Install

    conda env create -f environment.yml
    conda activate mastrmix

The env installs the package with its console scripts and puts minimap2 and samtools on PATH; the
pipeline shells out to both. Run everything from a checkout: the assets and the config tables are
found relative to the working directory and do not ship inside the wheel, so an installed
mastrmix still expects a checkout as its working directory.

## Dependencies

All pinned in environment.yml:

- Python 3.11 with pysam 0.22 or newer
- minimap2 2.31 and samtools 1.21
- pytest and ruff for the test suite and lint

## Run

Each mixture is a directory holding a whole-genome alignment and one bam per locus:

    <mixtures>/<mix>/genome.bam            indexed
    <mixtures>/<mix>/iso/<LOCUS>_<mix>.bam_alignment.sorted.bam

Calibrate stutter and amplification once per chemistry and basecaller:

    mastrmix-calibrate --single-source <single-source summary tsv>

Then deconvolve a mixture:

    mastrmix <mix> --mixtures input/mixtures --out output/runs \
      --stutter config/stutter_ratios.tsv --amplification config/locus_amplification.tsv

The run writes `major_profile.tsv` and `minor_profile.tsv` under `<out>/<mix>/`, alongside the
supporting tables (peeled molecules, unresolved possibilities, per-locus status) and a
`run_manifest.json` recording versions, options and input hashes. Exit codes: 0 profiles written,
1 bad input, 2 no data, 3 fewer than two contributors, 4 more than two, 5 two contributors but
no usable mixture ratio.

## Tests

    pytest -q

## Licence

MIT, see [LICENSE](LICENSE).
