# Handover: writing the MixMaSTR project report

This document is self-contained. It is meant to be pasted into a fresh conversation with an
assistant that has no access to the repository, no filesystem and no ability to run anything. Every
number needed to write the report is carried here and has been verified against the scored results
table. Do not invent, round or re-derive any figure; if something is not in this document, ask
rather than fill the gap.

## What is wanted

A ~5,000 word MSc Bioinformatics project report (University of Glasgow, BIOL5173P), computing
project format. A previous draft exists in the repository and the author has rejected it. The
author is now writing the text themselves and wants drafting help, not a finished ghost-written
report.

**Ask before writing anything long.** The prior attempt was rejected without a stated reason. The
plausible causes are listed at the end under "why the last draft was rejected", but they are
guesses. Establish what is actually wanted before producing another full draft.

## The rules, from the course document

| item | limit |
|---|---|
| body text | ~5,000 words, excluding figure and table legends, table text and references |
| floor | ~3,500 words |
| Summary | 450 words maximum, standalone, no references, no undefined abbreviations |
| Introduction and Aims | ~800 words maximum |
| appendices | do not count toward the limit; source code belongs there |
| voice | past tense, passive. No first person singular |
| figures | every figure must carry a legend. Every figure and table needs a title |
| references | Biochemical Journal style, or computing science conventions |

The computing format names three sections that only apply to it: **Analysis** (problem statement,
background survey, approach, requirements capture), **Product** (software design, implementation,
documentation) and **Evaluation** (testing, evaluation, future work). The document also says
reports may combine headings from both the computing and the biological formats, and that Analysis
may replace Introduction and Aims if that suits the work better. Negative results are explicitly
invited: "You can present negative/failed/non-enlightening outcomes as well as positive outcomes."

## House style, enforced by the author

- No em-dashes anywhere. Use a spaced hyphen instead.
- No first person singular. First person plural sparingly.
- Short, plain sentences. No slogans, no three-part lists used for rhythm, no closing epigram on
  every section.
- Do not restate one justification in several places. That has been the recurring tell.
- Write for a bioinformatician who does not know forensic genetics, but do not lecture. One clause
  is enough to say what a short tandem repeat is.
- Every number exact. Never "approximately" where a real value exists.

## The project

**MixMaSTR** deconvolves two-person short tandem repeat mixtures from Oxford Nanopore long reads.

The problem. Forensic identification uses short tandem repeats, where a short motif repeats a
variable number of times. Capillary electrophoresis separates alleles by fragment length alone.
During amplification the polymerase slips and leaves an n-1 by-product one repeat below each true
allele. In a skewed two-person mixture the minor contributor's true allele and the major
contributor's stutter product can occupy the same length, and no measurement of length can
separate them.

The idea. A nanopore read spans the whole locus, so one read carries three properties at once:
the flanking SNP haplotype, the internal repeat block structure, and the repeat length. Stutter
changes only a block count, so the first two are stutter-invariant. A stutter product can only
fold back into a peak sharing both. A minor contributor's real allele can then survive beside a
major contributor's stutter at the same length. This is called the **molecule method**. What it
must beat is the same fit given repeat length and read depth alone, called the **length-only
baseline**.

Two contributors only.

**Relationship to prior work.** MixMaSTR builds on MaSTRspy, the author's own tool from Alsuwaidi
et al. (2026), a bioRxiv preprint from the Dubai Police Genome Center benchmarking nanopore STR
profiling across basecalling models. MaSTRspy genotypes single-source samples by mapping reads to
a per-allele reference and calling on normalised depth. It has no concept of a mixture. MixMaSTR
takes MaSTRspy's per-locus aligned reads as its input and adds the mixture layer. That paper's
closing recommendation is the direct motivation: "Future research must involve comprehensive
mixture studies varying contributor ratios and DNA quantities."

### Pipeline

    calibrate (offline) -> classify -> flank SNPs -> join -> peel -> QC -> deconvolve

- **calibrate** measures per-locus stutter ratios from single-source runs where truth is known, so
  the parent of a stutter peak is looked up rather than guessed. Also measures per-locus
  amplification as each locus's share of a run's reads, an interquartile mean over barcodes.
- **classify** remaps each read to a per-CE reference whose contig names carry both length and
  motif, so the aligner performs the structure assignment.
- **flank SNPs** piles up the genome alignment at panel sites outside the repeat.
- **join** joins the two views per read. A read is kept only when its bases pin it to exactly one
  haplotype, otherwise dropped and counted.
- **peel** folds stutter within each (haplotype, block-pattern) branch, walking the block lattice
  rather than the number line. Two passes, read-conserving.
- **QC** gives the contributor count, the sexes, and the mixture ratio phi.
- **deconvolve** enumerates every assignment of chromosome copies to the two contributors and picks
  the split whose predicted depth shares best fit the observed ones by sum of squared error. A
  rival split within tolerance 0.0075 leaves the locus unresolved, and its alternatives are written
  out.

Scale: 3,131 lines in the package, 1,936 in tests, 838 in analysis. 150 tests, 79% coverage,
continuous integration on a runner with no aligner installed on purpose. Runs are deterministic:
two runs of one mixture differ only in the recorded output path.

### Data generation

Three commercial single-source reference samples, all male, three barcodes each: ControlDNA007
(C), Promega2800M (P), NISTC (T). Mixtures are built by subsampling with `samtools view -s`, which
hashes the read name, so one seed selects identical reads from the genome alignment and from all 44
per-locus alignments and the two views cannot drift apart.

21 mixtures: every pairing at 1:1, 3:1, 9:1, 19:1 and the reciprocals, each 320,000 mapped primary
reads over 42 loci (21 autosomal, 21 Y).

**A defect was found and fixed in the builder.** The read count summed `samtools idxstats` column
3, which counts alignment records including secondary and supplementary, then divided a target
expressed in reads by it. Promega2800M carries 96,807 secondary alignments against ControlDNA007's
34,144 and NISTC's 38,045, so each component was thinned by its own multi-mapping burden. A nominal
3:1 was delivered as 3.39:1 and the 1:1 mixtures as 0.5317, 0.5038 and 0.5279. Corrected to
`samtools view -c -F 0x904`, mapped primary only. All 21 mixtures were rebuilt. Worst delivered
ratio error went from 0.0303 to 0.0008. **The headline result was unchanged by the correction**,
which is evidence the gain tracks the method rather than ratio drift.

### Scoring

Truth comes from independent reference genotype files, never from anything the tool wrote. The
major contributor is whichever component contributed more reads, taken from the mixture name, so
the assignment is not circular. A call is correct only on an exact unordered allele pair, and the
same function scores both arms. The length-only baseline pools every molecule at a locus by repeat
number and hands it back unpeeled.

**21 mixtures were built, 19 were scored.** `C1_T19` and `P1_T19` returned exit code 3, fewer than
two contributors detected, so no ratio was estimated and no calls were made. Both are 19:1 with
NISTC as the major contributor. This is why the 19:1 row has n=84 where the others have n=126.

## The verified results

Every number below was computed from the scored table. Autosomal and Y are 21 loci each per
mixture, six mixtures per ratio at 3:1 and 9:1, four at 19:1.

### Headline, molecule method against length-only baseline

Autosomal, minor contributor:

| ratio | n | molecule | length only | net |
|---|---|---|---|---|
| 3:1 | 126 | 73 | 51 | **+22** |
| 9:1 | 126 | 4 | 2 | +2 |
| 19:1 | 84 | 4 | 5 | -1 |

Autosomal, major contributor: 3:1 119 against 119 (net 0), 9:1 125 against 126 (net -1), 19:1 38
against 47 (**net -9**).

Y panel, minor contributor: 3:1 **124 against 81** (net +43), 9:1 **100 against 40** (net +60),
19:1 9 against 7 (net +2).

Y panel, major contributor: 126 against 126 at both 3:1 and 9:1, 21 against 21 at 19:1. The Y major
discriminates nothing, and it is circular in any case because phi is estimated off the Y loci.

1:1 is excluded from the headline because major and minor are not identifiable at a balanced ratio.

### The 3:1 gain holds in every sample pairing

Per mixture, autosomal minor, length-only to molecule, out of 21 loci each:

| mixture | pairing | length only | molecule | net |
|---|---|---|---|---|
| C1_P3 | P:C | 10 | 14 | +4 |
| C1_T3 | T:C | 10 | 12 | +2 |
| C3_P1 | C:P | 9 | 13 | +4 |
| C3_T1 | C:T | 5 | 10 | +5 |
| P1_T3 | T:P | 9 | 11 | +2 |
| P3_T1 | P:T | 8 | 13 | +5 |

All six rise. Nothing rests on one pair of people.

### Transitions at 3:1, autosomal minor, n=126

| length only | molecule | count |
|---|---|---|
| correct | correct | 43 |
| unresolved | unresolved | 34 |
| unresolved | correct | 27 |
| unresolved | wrong | 9 |
| correct | unresolved | 7 |
| wrong | correct | 3 |
| wrong | wrong | 1 |
| wrong | unresolved | 1 |
| correct | wrong | 1 |

30 loci gained, 8 given up. The dominant move is unresolved becoming correct, so the axes break
ties the length-only fit could not break rather than overturning answers it had already committed
to. It is not a superset of what length alone gets right.

### The four-way outcome split

This is a contribution in its own right. "Not called" is split by whether the truth survived among
the alternatives the fit was choosing between. Order: correct / not called with truth among the
alternatives / not called with truth absent / wrong.

| panel | contributor | 3:1 | 9:1 | 19:1 |
|---|---|---|---|---|
| autosomal | minor | 73 / 38 / 4 / 11 | 4 / 83 / 30 / 9 | 4 / 3 / 36 / 41 |
| autosomal | major | 119 / 4 / 0 / 3 | 125 / 1 / 0 / 0 | 38 / 35 / 0 / 11 |
| Y | minor | 124 / 0 / 0 / 2 | 100 / 10 / 3 / 13 | 9 / 28 / 35 / 12 |
| Y | major | 126 / 0 / 0 / 0 | 126 / 0 / 0 / 0 | 21 / 63 / 0 / 0 |

**The 9:1 autosomal minor row is the most interesting result in the study.** Only 4 loci are
called correctly, but the truth survives among the alternatives at 83 of 126. At 9:1 the method is
not losing the minor contributor, it is failing to pin it. That localises the failure to phi and to
the tolerance in the fit, not to the peel or to the axes, and binary called-versus-not scoring
cannot produce that diagnosis.

### Which axis carries the gain

Stratified on whether a panel SNP was informative at the locus, autosomal minor:

| ratio | SNP informative | n | molecule | length only | net |
|---|---|---|---|---|---|
| 3:1 | yes | 26 | 15 | 13 | +2 |
| 3:1 | no | 100 | 58 | 38 | **+20** |
| 9:1 | yes | 24 | 0 | 2 | -2 |
| 9:1 | no | 102 | 4 | 0 | +4 |
| 19:1 | yes | 16 | 1 | 1 | 0 |
| 19:1 | no | 68 | 3 | 4 | -1 |

**The gain comes almost entirely from loci where the flanking SNP axis does nothing.** The repeat
block structure axis carries the result. Two independent reasons, and the report should not
conflate them: the panel is thin at these flanks (58 usable in-amplicon sites, of which the
autosomal-only subset is 54 across 17 loci; superpopulation minor allele frequency selection would
raise the total to 81 sites over 26 loci), and separately the flank haplotype branches the peel but
never votes in the dosage fit, so the axis is untested here rather than refuted.

This is a negative result and it strengthens the report. The design expected the SNP axis to be the
discriminator and the block structure to be support. The measurement reversed that.

### Where it breaks, and why

The failure at 19:1 is not a shortage of minor reads. It is the mixture ratio estimator. phi is
chosen by priority: the Y estimator if enough clean Y loci are available, otherwise an autosomal
depth grid fit.

| ratio | phi source | phi called | phi truth | minor wrong-call rate |
|---|---|---|---|---|
| 3:1 | Y, all six | 0.721 to 0.770 | 0.750 | 11 of 126, 9% |
| 9:1 | Y, five of six | 0.865 to 0.883 | 0.900 | 3 of 105, 3% |
| 9:1 | autosomal, `C9_P1` only | 0.750 | 0.900 | 6 of 21, 29% |
| 19:1 | autosomal, all four | 0.560 to 0.615 | 0.950 | 41 of 84, 49% |

**`C9_P1` is a natural control.** Same 9:1 ratio as five other mixtures, but the Y estimator did
not fire, phi came back 0.750 against a truth of 0.900, and it produced six wrong calls on its own
21 loci against three across the other five mixtures' 105. The wrong-call rate tracks the estimator,
not the ratio.

**A claim that must be retracted.** Earlier project notes said the tool refuses rather than guesses
below the detection floor. That is false at 19:1, where it calls 41 of 84 minor genotypes wrongly.
Below the floor it asserts. For a forensic-adjacent tool that is a safety property and it belongs
in the body of the report, not an appendix.

On genuinely 1:1 mixtures, delivered at 0.4992, 0.4999 and 0.5007, the Y estimator reads 0.5361,
0.5330 and 0.5445. A "balanced" branch then substitutes the autosomal depth fit, giving 0.575 to
0.585, which is worse than the Y estimate it replaced in all three cases.

### Per-locus failure, and where it comes from

Counting only mixtures where the truth was lost, meaning wrong or truth-absent, out of six per
ratio. Not-called-but-still-held does not count as a loss.

Autosomal minor, worst first: D18S51 (3 at 3:1, 6 at 9:1), D10S1248 (2, 5), D16S539 (2, 5),
PENTAE (3, 4), FGA (2, 3), D7S820 (0, 3), D22S1045 (2, 0).

Y minor: DYS481 (2 at 3:1, 3 at 9:1) is the only Y locus losing truth at 3:1. Then DYS390 (0, 3),
DYS389I (0, 2).

Autosomal major: only D22S1045 (2, 0) and PENTAE (1, 0). Y major: none.

**This is the strongest point available for the Discussion.** The loci MixMaSTR loses are the loci
MaSTRspy already flagged as problematic in single-source data (Alsuwaidi et al., 2026): D10S1248
dropout, D18S51 drop-in, FGA drop-in, PENTAE dropout, D22S1045 and TH01 dropout under Q20
filtering. The mechanism is in that paper. D18S51 and FGA carry elevated nanopore noise, D18S51
falling from 53% at HACv5.2 Q10 to 26.5% at HYPv5.0 Q20. PENTAE has high allelic imbalance
intrinsic to the amplification kit. DYS481 is a CTT trinucleotide repeat with the highest mean
stutter of any Y-STR, 0.337 even under Q20 filtering, against a maximum of 0.143 for every other Y
locus, and the lowest coverage.

MixMaSTR's own calibration agrees independently: measured n-1 stutter ratios run from 0.0118 at
TH01 to 0.1569 at D12S391 across the 21 calibrated autosomal loci, and reach **0.4393 at DYS481**.

The conclusion to draw: mixture failure is inherited from single-source locus quality rather than
created by deconvolution. The fix belongs upstream in chemistry and basecalling, which supports the
prior paper's recommendation of locus-specific rather than universal thresholds.

## Limitations the report must own

- Inference is least squares, not likelihood. No posteriors, no goodness of fit, no interval on any
  call. "Resolved" means no rival split was within tolerance, not a stated confidence.
- No likelihood ratio, so this is not probabilistic genotyping in the SWGDAM sense.
- phi is a point estimate the genotypes are conditioned on, not a fitted parameter, and all
  estimators are max-type and biased away from 0.5.
- Ambiguous reads are dropped rather than shared, and base quality is not used, so one miscalled
  base removes a read rather than down-weighting it.
- The flank haplotype branches the peel but does not vote in the dosage fit.
- Panel selection uses global rather than superpopulation minor allele frequency.
- Two contributors only. All three phi estimators are structurally two-person.
- The contributor count is not model-based. It uses allele counts and Y loci with a flat 10 percent
  share floor rather than a test against the stutter-and-error null at each locus's depth.
- **The tolerance 0.0075 was swept against the truth of these same mixtures.** The sweep: 0.015 gave
  71 correct, 6 wrong, 43 unresolved; 0.0075 gives 82, 7, 31; 0.004 buys six more correct but moves
  the error rate from 8% to 9.3%. A hyperparameter selected on the evaluation data must be
  disclosed.
- **The length-only baseline is unpeeled**, so it removes the identity axes and the stutter peel at
  once. The +22 therefore measures the two together, not the axis contribution in isolation. A
  CE-pooled but peeled third arm would separate them and has not been run. This is the single most
  likely question an examiner will ask.
- Three reference people, one chemistry, one basecaller. The effective sample size is small: six
  ordered pairings, not 126 independent observations. A descriptive claim is the honest ceiling.

## Figures

Seven figures exist as committed scripts that regenerate from data, with output as 300 dpi PNG and
vector PDF. Refer to them by number; do not invent new ones without checking.

1. The stutter collision and the two stutter-invariant axes. Schematic.
2. Pipeline architecture, with inputs inherited from MaSTRspy distinguished from project assets.
3. One real locus before and after the peel. C3_T1 at D2S1338, where the minor is homozygous 19/19
   and the major is 20/23, so every minor read sits exactly on the major's n-1 stutter position.
   The locus was selected from the truth columns of the scored table, never from the tool's own
   output about its calls.
4. Delivered against nominal mixture ratio, before and after the read-counting fix.
5. The 3:1 gain, one line per sample pairing, all six rising.
6. The four-way outcome split per contributor, autosomal and Y panels, with a per-locus truth-lost
   grid beneath. Two versions, major and minor.
7. Estimated against true mixture ratio, coloured by which estimator supplied it, sized by wrong
   calls. `C9_P1` labelled.

The palette is blue against orange, validated for colour vision deficiency: worst pairwise
separation 9.2 for the categorical scale and 19.7 for the diverging scale in OKLab distance under
simulated protanopia and deuteranopia, against a target of 8. No figure relies on colour alone.

## Citable sources

- Alsuwaidi, M. S., Albastaki, A., Almulla, H., Omar, A. K. and Almarri, M. A. (2026) Benchmarking
  nanopore sequencing for autosomal and Y-STR profiling on R10.4.1 flowcell across basecalling
  models. bioRxiv, doi:10.64898/2026.07.10.737817. **The author's own prior paper.**
- Hall, C. L., Zascavage, R. R., Sedlazeck, F. J. and Planz, J. V. (2022) Accurate profiling of
  forensic autosomal STRs using the Oxford Nanopore Technologies MinION device. Forensic Sci. Int.
  Genet. 56: 102629. STRspy, which MaSTRspy was inspired by.
- Lennartz, C., Radecke, S., Fremont-Smith, P., Michaleas, A., Petrovick, M., Antunes, J. et al.
  (2027) Direct deconvolution of unknown DNA profiles in a 2-person mixture for use in
  investigative forensic genetic genealogy. Forensic Sci. Int. Genet. 86: 103590. The comparator:
  SNP-based, 10,230 markers, random forest with posterior probabilities, trained on 10,000 in
  silico mixtures. Their minor contributor performance also degrades below 10 percent, which
  independently corroborates the floor found here rather than contradicting it.
- Butler, J. M. (2023) Recent advances in forensic biology and forensic DNA typing: INTERPOL review
  2019-2022. Forensic Sci. Int. Synergy 6: 100311.
- Tytgat, O., Gansemans, Y., Weymaere, J., Rubben, K., Deforce, D. and Van Nieuwerburgh, F. (2020)
  Nanopore sequencing of a forensic STR multiplex reveals loci suitable for single-contributor STR
  profiling. Genes 11: 381.
- Delahaye, C. and Nicolas, J. (2021) Sequencing DNA with nanopores: troubles and biases. PLoS One
  16: e0257521.
- Gettings, K. B., Kiesler, K. M., Faith, S. A., Montano, E., Baker, C. H., Young, B. A. et al.
  (2016) Sequence variation of 22 autosomal STR loci detected by next generation sequencing.
  Forensic Sci. Int. Genet. 21: 15-21.

Do not add citations beyond this list without saying they need checking.

## Why the last draft was rejected

The author said only that they did not like it. These are the observable candidates, not a
diagnosis. Ask which apply.

- **It was long.** Roughly 7,300 words against a 5,000 word budget, so it read as bloated and would
  have needed heavy cutting rather than editing.
- **It was written to a rigid section plan.** Six sections were drafted in parallel against fixed
  word budgets, then stitched. That produces even coverage rather than an argument that builds, and
  the joins may still show.
- **The voice may not be the author's.** The author writes tersely and dislikes prose that restates
  a justification in several places or ends every section on a neat line.
- **It may have front-loaded the wrong material.** The Product section ran to about 1,400 words on
  software design, when the intellectual content of the project is the evaluation: the four-way
  split, the axis stratification and the phi diagnosis.

A better approach may be to draft one section at a time, in the author's own order, with the author
steering after each. The evaluation section is the place to start, since every other section is
written to serve it.

## What already exists in the repository

- `writeup/report-draft.md`, the six fact-checked sections. The author has frozen this and is
  editing it by hand. Do not rewrite it.
- `writeup/report-assembled.md`, the full assembled draft including a 450 word Summary. Rejected,
  but the Summary may be worth salvaging.
- `writeup/report-outline.md`, the section plan with word budgets.
- `writeup/figures/`, the seven figure scripts, the validated palette and a README.
- The course information document, as a Word file.
