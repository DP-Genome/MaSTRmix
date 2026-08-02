# MixMaSTR

STR mixture deconvolution for ONT long reads.

A long read spans the whole locus, so one read carries three things at once: the flanking SNP
haplotype, the repeat block structure, and the repeat length. The first two are stutter-invariant,
since stutter changes a block count and not the haplotype or the block pattern, so stutter can
only fold back into a peak that shares both. A minor contributor's real allele can then survive
next to a major's stutter at the same length.

## Install

    conda env create -f environment.yml
    conda activate mixmastr

minimap2 and samtools have to be on PATH; the pipeline shells out to both.

## Input layout

    <mixtures>/<mix>/genome.bam            whole-genome alignment, indexed
    <mixtures>/<mix>/genome.bam.bai
    <mixtures>/<mix>/iso/<LOCUS>_<mix>.bam_alignment.sorted.bam    one per locus

The per-locus bams hold the reads already binned to each locus; the genome bam is used for the
flanking SNP pileup and for amelogenin.

## Calibrate first

The stutter and amplification tables ship in `config/`, but they are built from single-source
runs and are specific to the chemistry and basecaller that produced them. Rebuild them for new
data:

    mixmastr-calibrate --single-source assets/single_source/combined_summary_sup5.2.tsv

Stutter ratios come from alleles that sit alone (no neighbour within one repeat holding more than
40% of them); amplification is each locus's share of a run's reads, as an interquartile mean.
A locus with an amplification row but no stutter row is not called at all: with no ratio the peel
does nothing and the stutter reaches the fit looking like a minor allele.

## Run

    mixmastr C1_P3 --mixtures /path/to/mixtures --out output

Exit codes: 0 profiles written, 1 bad input, 2 no data, 3 single source, 4 more contributors
than the tool supports.

## Outputs

Written to `<out>/<mix>/`:

| file | what it holds |
|---|---|
| `molecules.tsv` | one row per identity: locus, snp_haplotype, structure_class, motif, CE, n_reads |
| `peeled.tsv` | the same after stutter is folded into its parent |
| `informative_snps.tsv` | which panel SNPs were usable at each locus |
| `major_profile.tsv` | locus, allele1, allele2, method. `.` where the fit could not pin it |
| `minor_profile.tsv` | same for the minor contributor |
| `possibilities.tsv` | for an unresolved locus, the genotypes it was choosing between |
| `assignments.tsv` | which molecule each called allele came from |
| `locus_status.tsv` | every locus and what became of it, including the ones dropped |
| `axis_report.tsv` | motifs per locus at the modal length: what the structure axis has to work with |
| `run_manifest.json` | version, config, SHA-256 of every input table, tool versions, QC |

An unresolved call writes `.` rather than a genotype, and the alternatives go to
`possibilities.tsv`. Across the three skewed mixtures the truth was among those alternatives at
26 of the 31 loci where the minor was unresolved.

## How it runs

    calibrate (offline)  ->  classify  ->  flank SNPs  ->  build molecules
                                                                  |
                              deconvolve  <-  QC  <-  peel  <-----+

`classify` remaps each read to a per-CE reference whose contig names carry both the length and
the motif. `flank SNPs` piles up the genome bam at panel sites outside the repeat. Building a
molecule joins the two and decides the haplotype: a read is kept only when the bases it saw pin
it to exactly one, and dropped (and counted) otherwise. `peel` folds stutter within each
(haplotype, block-pattern) branch, walking the block lattice rather than the number line. `QC`
gives the contributor count, the sexes and the mixture ratio φ. `deconvolve` hands φ and 1−φ of
the depth out over the peeled atoms.

## Tests

    pytest -q

## Licence

MIT, see [LICENSE](LICENSE).
