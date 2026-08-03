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

Run it from a checkout. The assets and the config tables are not packaged into the wheel, and
every default path is relative to the working directory, so `mixmastr` invoked from elsewhere
will not find them unless you pass `--assets`, `--config`, `--stutter` and `--amplification`
explicitly.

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

`--single-source` has no default: the shipped table's name carries a basecaller version, and
silently calibrating on it when someone meant their own data is worse than asking.

The single-source barcodes are known people, so the allele a peak belongs to is looked up in
`assets/truth/` rather than guessed from peak heights. A Y locus is haploid and gives one clean
parent, an autosomal homozygote gives one, and a heterozygote gives two unless its alleles sit
within one repeat of each other, where each is standing in the other's stutter. Amplification is
each locus's share of a run's reads, as an interquartile mean over barcodes.

`--samples` picks which reference profiles to measure on, and dropping a profile drops that
person's barcodes with it. That is how the calibration is held out from the people being scored:

    mixmastr-calibrate --single-source <table> --samples NISTC

`mixmastr-calibrate-grouped` writes the same table with loci pooled by repeat unit length, for
comparison. It is not what the pipeline loads by default.

A locus with an amplification row but no stutter row is not called at all: with no ratio the peel
does nothing and the stutter reaches the fit looking like a minor allele.

## Run

    mixmastr C1_P3 --mixtures /path/to/mixtures --out output

Exit codes: 0 profiles written, 1 bad input, 2 no data, 3 fewer than two contributors, 4 more
than two. On 3 and 4 the profiles, possibilities and assignments are written empty rather than
left out, with the reason in `locus_status.tsv`.

| flag | what it does |
|---|---|
| `--mixtures` | dir holding `<mix>/genome.bam` and `<mix>/iso/`. Required |
| `--out` | where the run's files go |
| `--assets` | reference assets root, default `assets` |
| `--panel` | flank SNP panel, default `<assets>/panels/final_panel_hg38.tsv` |
| `--loci-dir` | per-locus catalogue and fasta, default `<assets>/database/loci` |
| `--db-bed` | locus coordinates and chromosomes, default `<assets>/database/DB.bed` |
| `--amelogenin` | X and Y windows for the sex call, default `<assets>/database/amelogenin.bed` |
| `--config` | the toml holding every threshold |
| `--stutter` | per-locus stutter table from `mixmastr-calibrate` |
| `--amplification` | per-locus amplification table from the same |
| `--threads` | overrides the thread count in the config |
| `--allow-uncalibrated` | call loci with no stutter row. Their stutter reaches the fit looking like alleles, so a homozygote comes out as a heterozygous minor. Off is the safe default |

## Layout

    mixmastr/          the package: five stages, then qc and deconvolve
    mixmastr/stages/   classify, flank SNPs, join, patterns, phasing
    config/            default.toml plus the two tables calibrate writes
    assets/            panels, locus catalogue, truth profiles. See assets/README.md
    analysis/          building mixtures and scoring runs. Not part of the package
    tests/
    input/, output/    mixtures in, runs out. Both gitignored

## Outputs

Written to `<out>/<mix>/`:

| file | what it holds |
|---|---|
| `molecules.tsv` | one row per identity: locus, snp_haplotype, structure_class, motif, CE, n_reads |
| `peeled.tsv` | the same after stutter is folded into its parent |
| `informative_snps.tsv` | which panel SNPs were usable at each locus |
| `major_profile.tsv` | locus, allele1, allele2, method, then the flank haplotype and block counts each allele was called from. `.` where the fit could not pin it |
| `minor_profile.tsv` | same for the minor contributor |
| `possibilities.tsv` | for an unresolved locus, the genotypes it was choosing between, with the call status so a settled contributor's rows read as context rather than alternatives |
| `assignments.tsv` | which molecule each called allele came from |
| `locus_status.tsv` | every locus and what became of it, including the ones dropped |
| `axis_report.tsv` | motifs per locus at the modal length: what the structure axis has to work with |
| `run_manifest.json` | version, config, the options that change what gets called, SHA-256 of the config, both calibration tables, the panel, the locus bed, the amelogenin bed and the genome bam, tool versions, QC |

An unresolved call writes `.` rather than a genotype, and the alternatives go to
`possibilities.tsv`. Over the 16 scored skewed mixtures the truth was among those alternatives at
106 of the 183 autosomal loci where the minor came back unresolved.

## What it recovers

`analysis/score_runs.py` scores a set of finished runs against truth into one table,
`analysis/results/calls.tsv`, alongside what the same fit says on repeat length alone. The
length-only baseline is unpeeled on purpose: peeling needs an axis to peel within, so giving it
one would credit it with the thing being measured.

Autosomal minor calls, correct out of the loci in that cell, never pooled across ratios:

| ratio | n | molecule | length only | net |
|---|---|---|---|---|
| 3:1 | 126 | 74 | 52 | +22 |
| 9:1 | 126 | 7 | 1 | +6 |
| 19:1 | 84 | 4 | 5 | -1 |

At 3:1 the gain holds in all six sample pairings independently, and it is mostly unresolved
becoming correct rather than wrong becoming correct: 31 loci gained against 9 given up. It is not
a superset of what length alone gets right. 1:1 is left out entirely, because major and minor are
not identifiable there. At 19:1 the minor is 5% of the sample, under the detection floor, and the
mixture ratio has collapsed, so neither method works.

The major contributor costs 2 to 3 loci per ratio and 7 at 19:1, which is the honest other half
of the same table.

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

## Known limitations

These are design limits of what is here, not bugs. Each one is a thing the tool does not do and
the reason it does not do it yet.

**Inference is least squares, not likelihood.** The fit picks the split whose predicted depths sit
closest to the observed ones by squared error. There are no posteriors, no goodness-of-fit
statistic, and no interval on any call, so `resolved` means "no rival split was within tolerance"
rather than a stated confidence. A count likelihood exists on the `likelihood-fit` branch; it
ranks worse than the SSE on these mixtures and is not wired in.

**No likelihood ratio.** The tool reports genotypes, not weight of evidence, so it is not
probabilistic genotyping in the SWGDAM sense. An LR needs the likelihood above, plus SNP-STR
haplotype frequencies the repo does not ship.

**φ is a point estimate, not a fitted parameter.** It is chosen by priority: Y first, then the
informative-SNP ratio, then depth. All three are max-type and biased away from 0.5, which is worst
exactly where deconvolution is hardest. On the three 1:1 mixtures, truth 0.5, the Y estimator
returns 0.53 to 0.55, the depth fit 0.58 and the flank-SNP ratio 0.78 to 0.80. Genotypes are conditioned on that single number rather than marginalised over an interval. The
interval that is reported says how much the estimate moves when the loci change, not how much the
genotype call could move: the Y estimator uses a weighted standard error over the loci it kept,
and the autosomal fit is bootstrapped over loci, since a grid search over a misfit sum has no
surface to read an interval off. The flank-SNP ratio reports no interval at all.

**Ambiguous reads are dropped, not shared.** A read whose flank bases do not pin it to exactly one
haplotype is discarded and counted in `locus_status.tsv`. Base quality is not used, so a single
miscalled base removes a read rather than down-weighting it.

**The flank haplotype does not vote.** It branches the peel and it is written per allele in the
profile, but the dosage fit sees depth alone. Weighting the haplotype marginal while ambiguous
reads are still being thrown away would make the fit worse, so it waits on soft assignment.

**Panel selection uses global MAF.** Superpopulation MAF would take usable in-amplicon sites from
58 to 81 and loci with a candidate SNP from 21 to 26. Lowering the floor under the current
informativeness test fills the haplotype with error columns, so this also waits on soft assignment.

**Two contributors only.** All three φ estimators are structurally two-person, so the limit is not
the genotype enumeration but the absence of any way to estimate a weight vector for more.

**The contributor count is not model-based.** It comes from allele counts and the Y loci, with a
flat 10 percent share floor rather than a test against the stutter-and-error null at each locus's
depth. At the 1:9 mixture the minor sits at 0.04 of D13S317 and the two-person conclusion rests on
the Y loci, where it reaches 0.10 to 0.19. A male-and-female 1:9 has no Y to fall back on.

**Calibration defaults to the people being scored, but holding them out changes nothing
measurable.** Stutter and amplification come from all three reference samples unless `--samples`
says otherwise, and two of those three are the mixture contributors. Every subset was tried: all
three, each pair, and each sample alone. Scored over the 62 locus and contributor slots every
calibration can call, across the three skewed mixtures, the major contributor comes out identical
in all seven at 92 correct and 1 wrong, and the minor spans 68 to 71 correct, a spread of three
slots. NISTC alone, whose DNA is in none of the mixtures, gives 69, the middle of that range, with
fewer wrong calls than two of the calibrations that contain both contributors. Grouped by how much
contributor DNA went in, minor correct averages 69.0 with none, 69.5 with one and 69.5 with both.

So there is no in-sample advantage to find here, on three reference samples and one pair of
contributors. What does cost something is calibrating on a single person: either pair containing
NISTC measures all 42 loci, but one sample manages 35 to 39, and which loci are lost depends on
who it is. The samples are complementary rather than interchangeable - NISTC is the only one that
can measure D19S433, D3S1358 and D8S1179, and it is the only one that cannot measure D21S11,
D5S818 or PENTAE.

`results/leave_one_out.tsv` is the record of that analysis. It was run against the earlier
four-mixture set, before the three-pairing mixtures existed, and the script that produced it is
not in the repo, so treat it as a committed result rather than something this repo regenerates.
With three sample pairs a stronger version is now possible - every mixture can be scored against
a calibration built on the one reference sample that is not in it - and that has not been run.

`n_obs` counts libraries rather than people, three samples over nine barcodes,
so the spread it reports is mostly replicate noise. Nothing records which basecaller produced the
calibration data, and stutter is known to move with it.

## Tests

    pytest -q

## Licence

MIT, see [LICENSE](LICENSE).
