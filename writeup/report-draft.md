# MixMaSTR - MSc Project Report (SECTIONS, fact-checked)

> All six sections verified against the repository and analysis/results/calls.tsv.
> Still to add: title page, 450-word Summary, abbreviations, cross-section lead-ins,
> references, appendices, and removal of repetition between sections.

<!-- section 1: 919 words -->
## 1. Introduction and Aims

### 1.1 Mixed profiles and the stutter collision

A two-person sample separated by capillary electrophoresis returns peak heights and no direct evidence of which peaks belong together. Each allele is measured on one axis, fragment length, and the heights are the only handle on who contributed what. The measurement is degraded before it is read: polymerase slippage during PCR across a short tandem repeat leaves an n-1 product one repeat unit below each true allele, at a locus-specific rate. Over the single-source runs used for calibration here, the n-1 stutter ratio ran from 0.0118 at TH01 to 0.1569 at D12S391 across the 21 autosomal loci calibrated, and reached 0.4393 at DYS481.

The collision follows from those two facts. In a 9:1 mixture the minor contributor's alleles carry about a tenth of the reads at a locus, the same order as the major contributor's stutter. Where the minor's allele sits one repeat below the major's, both products have the same length and the instrument returns one peak of the summed height. No stutter filter separates them; a threshold only decides which of the two readings is reported. The limit is informational: one number per fragment cannot distinguish two events that produce the same number.

### 1.2 One read, three axes, two of them stutter-invariant

A nanopore read spanning the entire amplicon is a different kind of observation. Three properties were read off each alignment: the haplotype defined by SNPs in the flanking sequence, the internal structure of the array as an ordered pattern of motif blocks, and the total repeat length that capillary electrophoresis would report. That tuple was termed a molecule here.

Two of the three axes are stutter-invariant. A slippage event changes the count of one block by one unit and copies the rest of the template faithfully, so the stutter product inherits its parent's flanking haplotype and its parent's block pattern. Stutter can therefore only fold back onto a peak sharing both. Where the contributors differ on either axis at a locus, the major's stutter stays inside the major's branch and never reaches the minor's evidence.

The argument makes a prediction that can fail. At a locus where neither axis separates the contributors, the molecule method holds nothing beyond length and depth, and must return what a length-only fit returns. Any gain must then concentrate at loci where an axis is informative, and the comparison was stratified on that variable in section 4.

The platform charged for this. Per-read error leaves single-base evidence weak (Delahaye and Nicolas, 2021), so a flanking haplotype rests on bases that may individually be wrong. Block structure, a pattern spread over several repeat units, is more robust than any single site.

[FIGURE 1: one nanopore read across an STR amplicon annotated with its flanking SNP haplotype, its ordered block pattern and its total repeat length, set beside the same locus reduced to a length axis where the minor allele and the major's n-1 stutter product form a single peak]

Figure 1. The three axes carried by one read. A single alignment spanning the amplicon yields a flanking SNP haplotype, an ordered block pattern and a repeat length. Slippage alters only the third, so a stutter product stays within its parent's haplotype and pattern branch, whereas the length axis alone merges it with a minor contributor's true allele.

### 1.3 What exists, and the gap

Nanopore STR profiling is established for single-source samples. STRspy produced accurate autosomal profiles from MinION data (Hall et al., 2022), and MaSTRspy, the tool this project extends, genotyped single-source samples across the panel's 44 loci under the SUP v5.2 basecalling model that the prior work found best (Alsuwaidi et al., 2026). Neither has any concept of a mixture: both call an allele from normalised read depth, assuming one contributor. Probabilistic genotyping for capillary electrophoresis handles mixtures, but models peak heights on the length axis, the axis the collision destroys. Direct deconvolution has been demonstrated on SNPs rather than STRs, over 10,230 markers from the ForenSeq Kintelligence panel with a random forest trained on 10,000 in silico mixtures (Lennartz et al., 2027), needing a dense marker set and training data. The prior benchmarking work closed by recommending that "future research must involve comprehensive mixture studies varying contributor ratios and DNA quantities" (Alsuwaidi et al., 2026). That recommendation was taken up here.

### 1.4 Aims and objectives

The aim was to establish whether the identity information inside a single nanopore read resolves a two-person STR mixture where fragment length alone does not. Five objectives followed.

1. Build MixMaSTR, a tool assembling MaSTRspy's per-locus aligned reads into molecules, folding stutter within haplotype and block-pattern branches rather than along the number line, and fitting a two-contributor split per locus.
2. Calibrate per-locus stutter ratios and amplification from single-source runs, where each stutter peak's parent comes from truth rather than from peak heights.
3. Generate a benchmark of 21 two-person mixtures from three reference samples at 1:1, 3:1, 9:1 and 19:1 with reciprocals, delivered fractions verified against nominal.
4. Measure per-locus accuracy for both contributors against a length-only baseline that pools molecules by repeat length, scored against independent truth on exact allele pairs.
5. Determine which axis carries any gain, by stratifying that comparison on flanking-SNP informativeness, and establish the ratio envelope in which the method is safe and how it fails outside it.

The research question follows: at which ratios do the two stutter-invariant axes recover minor alleles a length-only fit loses, and where do they stop.

---

<!-- section 2: 781 words -->
## 2. Analysis

### 2.1 Problem statement and requirements capture

The prior benchmarking study closed by naming the work it had not done: comprehensive mixture studies varying contributor ratios and DNA quantities, and a move away from fixed universal thresholds (Alsuwaidi et al., 2026). MaSTRspy genotypes one person at a time. It has no representation of a second contributor, so a locus carrying more than two alleles is either mis-called or discarded.

The obstacle is length degeneracy. Polymerase slippage deposits an n-1 product one repeat below every true allele at a locus-specific rate, measured across the single-source controls at between 0.0118 (TH01) and 0.1569 (D12S391) on the autosomal panel. Once a minor contributor's share approaches that rate, its true allele and the major contributor's stutter product occupy the same fragment length, and a method reading length alone has nothing left with which to separate them. Requirements were written against that obstacle rather than against a feature list.

[TABLE 1: requirements R1-R9, each with the module that implements it and the output file that evidences it]

Table 1. Requirements capture. R1-R9 as fixed before implementation, with the implementing module under `mixmastr/` and the run output that evidences it for a reader holding only the output directory. Deliberate exclusions were recorded at the same time and are listed beneath the table: no likelihood ratio, no support for more than two contributors, no degraded or inhibited template, no allele discovery outside the supplied reference database, and no use of per-base quality.

### 2.2 Why no existing tool family satisfies the requirements

Four families were surveyed. None was rejected for poor performance in its own domain; each was rejected because a requirement in Table 1 lies outside what that family represents. The closest comparator, Lennartz et al. (2027), does deconvolve two-person mixtures directly, but from 10,230 SNPs on a dedicated kit, which is a different question from a 42-locus STR panel that must stay comparable with the CE databases already in use (Butler, 2023).

[TABLE 2: capability matrix, tool family against requirement]

Table 2. Capability matrix. Rows are CE probabilistic genotyping (STRmix, EuroForMix), forensic MPS callers, long-read STR genotypers (STRspy, MaSTRspy, straglr, TRGT), direct SNP deconvolution (Lennartz et al., 2027) and MixMaSTR. Columns are the requirements of Table 1, marked as met, partly met or out of scope, with the reason given in the cell.

### 2.3 What would count as success: the baseline and the rules fixed in advance

The comparator was not a second program. `LengthOnly` in `analysis/score_runs.py` pooled every molecule at a locus by repeat length and handed it back unpeeled; the same deconvolution code, the same mixture proportion and the same calibration tables then acted on that pooled input, with one amplification-dropout decision, taken upstream, inherited by both arms. The two arms differed in their input, not in their inference, and because both received the identical proportion from one QC block, the ratio estimator was held constant and cannot explain a difference between them.

That baseline was unpeeled, which limits what it can be used to claim. Ablating to length only removes the two identity axes and the stutter peel together, so any margin measures the pair. No peeled length-only arm was built. Statements about which axis carries the margin therefore rest on stratifying loci by whether the flanking-SNP panel was informative there, the weaker of the two available arguments, and are presented as such.

The following rules were fixed before results were inspected. Ratios were never pooled: 3:1, 9:1 and 19:1 were reported separately, since pooling would let the easy ratio pay for the hard one. The 1:1 mixtures were excluded from the headline because at a balanced ratio major and minor are not identifiable, an argument that does not depend on the 1:1 numbers. A call counted as correct only on an exact unordered allele pair, with no partial credit, and one scoring function was applied to both arms and both contributors. Truth was read from `assets/truth/` and from nothing the tool wrote. Which contributor was major was taken from the mixture name, that is from the read counts, so the assignment cannot be circular.

One parameter breaks this discipline and is disclosed rather than defended: the rival-split tolerance of 0.0075 was swept against the truth of these same mixtures, and the full sweep is reported in section 5.

[FIGURE 1: the two scoring arms, sharing every stage except the input to the fit]

Figure 1. Scoring design. Both arms take peeled or pooled molecules into one deconvolution routine under a shared mixture proportion, isolating the input representation. The dashed boundary marks what the length-only arm removes: the flanking-SNP haplotype axis, the repeat block-structure axis and the stutter peel.

---

<!-- section 3: 1567 words -->
## 3. Product

### 3.1 Architecture and the stage contract

MixMaSTR was built as a chain of stages rather than a single pass over the reads. Each stage takes
files or the rows before it and hands back rows of its own, and the chain's result is written as
`molecules.tsv` for the peel, the QC and the fit to read back. A stage can therefore be run alone,
its output checked against the reads it came from, or replaced without touching the stages either
side. The decision came out of debugging, where the recurring difficulty was tracing
where an answer had come from.

Three of the inputs are MaSTRspy artefacts rather than MixMaSTR output. The per-locus
BAMs in `<mixture>/iso/` are the intermediate MaSTRspy writes when genotyping a single-source
sample; the per-locus reference FASTAs and structure-variant catalogue under `assets/database/loci`
are its allele database; the whole-genome BAM is its alignment against GRCh38. Calibration reads a
fourth, the single-source summary `assets/single_source/combined_summary_sup5.2.tsv`, produced
under the SUP v5.2 basecalling model that the prior benchmark found best (Alsuwaidi et al., 2026).
Calibration runs offline as a separate console script, and its two products are versioned files in
`config/`.

[FIGURE 2: pipeline DAG showing offline calibration feeding stutter_ratios.tsv and locus_amplification.tsv into the per-mixture chain classify - flank SNPs - join - patterns - phasing - peel - QC - deconvolve, with MaSTRspy inputs entering at classify and flank SNPs and ten output files leaving at the right.]

Figure 2. The MixMaSTR pipeline and its stage contract. Boxes are stages, cylinders are files.
Edges carry rows handed from one stage to the next, and the molecule table is the file the later
stages read back. The two calibration tables are produced by a separate offline run and consumed by
every mixture; the three inputs on the left are MaSTRspy output and are not regenerated here.

### 3.2 Building a molecule: classify, flank SNPs, join

The structure assignment was delegated to the aligner rather than written as a repeat parser. Each
locus's reference FASTA holds one contig per catalogued allele, named so that it carries both
length and block composition, as in
`D21S11_CE31_[TCTA]6_[TCTG]5_[TCTA]3_[ta]1_[TCTA]3_[tca]1_[TCTA]2_[tccata]1_[TCTA]12`. The reads
are remapped to it with `minimap2 -ax map-ont`, and whichever contig a read aligns to best is its
identity. Only primary records are used. The per-locus BAMs carry most reads twice, and
deduplication sits ahead of the aligner rather than after it, because where the two copies
disagreed the aligner's output order silently decided which structure the read received.

The flank-SNP stage pileups the genome BAM at every panel site outside its locus's repeat span. A
base matching neither reference nor catalogued alternate is recorded as missing rather than as a
third allele: treating a miscall as an observation costs the whole read downstream, treating it as
missing costs one position.

The two views are joined on `(locus, read id)`, and a read spanning no panel site keeps an empty
SNP field. Phasing then applies the strict rule: a read is kept only when the bases it saw are
compatible with exactly one haplotype holding at least `min_hap_support` of the locus. Compatible
with several does not pin it, compatible with none is a miscall, and neither is assigned. Sharing
such reads fractionally was rejected because the peel depends on whole counts. The cost was 50,008
reads over the 21 mixtures, 0.89% of all molecules, 32,061 of them at D7S820 alone; each drop is
counted into `locus_status.tsv`.

### 3.3 The peel: folding stutter on the block lattice

Stutter is folded back into its parent inside each `(flank haplotype, structure class)` branch, and
within a branch the peaks are keyed by block vector and length together, not by length alone. Two
consequences follow. A compound repeat has more than one n-1 product, since any block can lose a
repeat, so a parent's stutter is spread over the products observed, weighted by each block's own
repeat count, rather than moved one step along a number line. Two alleles of the same CE composed
differently also stay apart, which is why the motif is carried this far. Length is kept alongside
the blocks because two contigs can spell one block vector at different CE, as D19S433 does at 13.2
and 14.

The peel runs in two passes so that no peak is peeled twice. Pass one walks the branch tallest
first and accepts a peak as a real allele unless a taller accepted neighbour one repeat away
explains its reads at the calibrated ratio plus `stutter_band_sd` = 2.0 standard deviations. In
pass two each real allele reclaims the stutter it threw onto a real co-allele, since stutter lands
on a neighbour whether or not that neighbour is an allele, and peeling it there keeps a
heterozygote balanced. Every peak not accepted hands its whole remaining depth back, split across
its possible parents in proportion to what each was expected to throw. At D21S11 in mixture C3_P1,
7,570 reads entered as 93 atoms and 7,570 left as 75.

[FIGURE 3: D21S11 in C3_P1 before and after the peel, atoms plotted as depth against CE, coloured by block vector.]

Figure 3. One locus before and after the peel. Left, the 93 raw atoms at D21S11 in the 3:1 mixture
C3_P1. Right, the same locus as 75 peeled atoms. CE 30 on the `[TCTA]6_[TCTG]5` vector, 254 reads
before, hands 251 of them to the CE 31 peak of that same vector, while the CE 31 peak on the
`[TCTA]5_[TCTG]6` vector survives at 59.0 reads because the taller `[TCTA]6_[TCTG]5` peaks are not
its neighbours on the lattice and could not have thrown it.

A locus with an amplification row but no stutter row is not called unless `--allow-uncalibrated` is
passed. Measured `sr_minus` runs from 0.0053 at DYS458 to 0.4393 at DYS481 over the 42 calibrated
loci, so no universal value is defensible, and an unpeeled locus reaches the fit carrying a phantom
peak at up to 0.44 of its parent's depth. One locus in the shipped tables, PENTAD, is refused on
this rule.

### 3.4 QC, the mixture ratio and the dosage fit

The contributor count is taken from peeled allele counts: two diploid people show at most four
alleles at an autosomal locus, so the count is the greater of half the autosomal allele count
rounded up and the number of distinct Y alleles, believed only when at least `min_loci_agree` = 2
loci agree. Sex comes from amelogenin read dosage, one X and one Y per man and two X per woman,
with a female flagged below a male fraction of 0.85 and only where the Y alleles have not already
proved two men.

The mixture ratio phi is chosen by priority rather than combined. The Y estimator takes the
depth-weighted mean of the taller peak's share at Y loci showing two peaks, after an IQR fence, and
is gated at `min_y_loci` = 5. Where it does not fire, an autosomal depth fit grid-searches phi over
101 points from 0.500 to 1.000; a flat surface returns nothing rather than the 0.5 a tied grid
would otherwise hand back. The flank-SNP ratio is reported but leads only when asked for, being
biased by zygosity and by ONT SNP error.

Genotypes are fitted conditional on that phi, which is a point estimate and not a parameter of the
fit. One major chromosome copy is predicted to hold phi over the ploidy-weighted denominator of the
locus depth and one minor copy (1 - phi) over the same, so a shared allele is an atom drawing a
copy from both people. Every assignment of copies to contributors is enumerated with
`combinations_with_replacement`, and the split with the least sum of squared error against observed
depth shares wins. A rival within `tolerance` = 0.0075 leaves the locus unresolved, its allele
columns written as ".", and the near-tie genotypes go to `possibilities.tsv`.

### 3.5 Four output states, determinism and verification

A locus ends a run in one of four states, and the outputs were designed so that all four are
distinguishable. It is resolved, with alleles; unresolved, with its alternatives listed; not
applicable, meaning the contributor has no chromosome there, as a woman has none at a Y locus; or
absent from the profile, in which case `locus_status.tsv` says whether the aligner failed, the
reference was missing, amplification fell below its own calibrated share, or no stutter calibration
existed. Exit codes carry the same distinction to a batch harness: 0 profiles written, 1 bad input,
2 no data, 3 fewer than two contributors, 4 more.

[TABLE 3: the ten files written per run, with the columns each carries and the question it answers.]

Table 3. Run outputs. One row per file written to the output directory, from `molecules.tsv`
through `peeled.tsv`, `informative_snps.tsv`, `axis_report.tsv`, `major_profile.tsv`,
`minor_profile.tsv`, `possibilities.tsv`, `assignments.tsv` and `locus_status.tsv` to
`run_manifest.json`.

Provenance is written beside the profiles. `run_manifest.json` records the SHA-256 of the config,
both calibration tables, the panel, the locus BED, the amelogenin BED and the genome BAM, with tool
versions, the QC block and the flags that change which loci get called. The test suite is 150 tests
at 79% statement coverage, and CI runs on a GitHub Actions runner with neither samtools nor
minimap2 installed, deliberately, so a test reaching classify has to supply its own SAM
records. Determinism was verified rather than assumed: two
runs of the same mixture into different directories differ only in the output path recorded inside
the manifest.

---

<!-- section 4: 1750 words -->
## 4. Evaluation

### 4.1 The benchmark, and a defect found inside it

Mixtures were built from the same three reference samples as the single-source benchmark (Alsuwaidi et al., 2026), so component genotypes were known. Replicates of a sample were pooled into one genome BAM and one BAM per locus, each read tagged with a read group so a mixture can be taken apart again. Mixing used `samtools view -s`, which selects reads by hashing the read name. One seed therefore drew identical reads from the genome BAM and from all 44 per-locus BAMs, so the two views the join stage reconciles could not drift apart. Twenty-one mixtures were built, every pairing at 1:1, 3:1, 9:1, 19:1 and the reciprocals, to 320,000 mapped primary reads at seed 42.

[FIGURE 4: mixture construction and seeded subsampling]

Figure 4. Mixture construction. One seed selects identical reads in both views.

The first build was wrong. Each component's read count summed column 3 of `samtools idxstats`, which counts alignment records, secondary and supplementary included, and divided it into a read-denominated target. Promega 2800M carried 96,807 secondary alignments against 34,144 for Control DNA 007 and 38,045 for NIST C, so each component was thinned by its own multi-mapping burden. A nominal 3:1 was delivered as 3.39:1, and the 1:1 mixtures at 0.5317, 0.5038 and 0.5279. The count was replaced with `samtools view -c -F 0x904`, mapped primary records only, and all 21 mixtures rebuilt. Delivered fractions now land within 0.0008 of nominal, counted per read group. The headline result was unchanged.

### 4.2 Autosomal minor recovery against the length-only baseline

The measurement had to isolate what reading the molecule adds over reading the fragment length, so a baseline was computed inside the same run: it pooled every molecule at a locus by its CE allele and returned the counts unpeeled, so the fit saw what a length-based tool would see under the same phi, tolerance and locus set. One function scored both arms. Truth came from `assets/truth/`, not from anything the tool wrote, and the major was whichever component contributed more reads, taken from the mixture name, so the assignment was not circular. A call counted as correct only on an exact unordered allele pair. The 1:1 mixtures were excluded because at a balanced ratio the contributors are not identifiable. Of the 21 mixtures, 19 were scored; C1_T19 and P1_T19 returned exit code 3, fewer than two contributors detected, and produced no calls.

[TABLE 4: autosomal minor calls per method, by ratio]

Table 4. Autosomal minor recovery. Correct calls per method and the net difference.

At 3:1 the molecule method called 73 of 126 autosomal minor loci against 51 for the baseline, a net gain of 22. At 9:1 the arms returned 4 and 2 of 126, and at 19:1 4 and 5 of 84. All six 3:1 mixtures improved: C1_P3 by 4, C1_T3 by 2, C3_P1 by 4, C3_T1 by 5, P1_T3 by 2 and P3_T1 by 5.

[FIGURE 5: net gain over baseline per 3:1 mixture]

Figure 5. Per-pairing consistency at 3:1. Net minor calls gained over the baseline.

A net figure hides traffic in both directions, so every locus was tabulated under both methods.

[TABLE 5: baseline status against molecule status at 3:1]

Table 5. Transition matrix at 3:1. Autosomal minor loci moving between outcomes, n = 126.

Of those 126 loci, 43 were correct under both methods and 27 moved from unresolved to correct, while 7 correct calls became unresolved, 9 unresolved became wrong and 1 correct became wrong. Three wrong calls were rectified, 1 became unresolved and 1 stayed wrong. Thirty loci were gained and 8 given up. The major contributor paid a cost that grew with the ratio: 0 loci at 3:1, both arms calling 119 of 126; 1 locus at 9:1, 125 against 126; and 9 loci at 19:1, 38 against 47.

### 4.3 The four-way split: what "not called" is hiding

A locus not called correctly can have failed in two different ways, and one "not called" count merges them. Because the rejected alternatives were written to `possibilities.tsv`, each unresolved locus was classified further by whether the true genotype was still among them. Four outcomes were tabulated: correct, unresolved with truth retained, unresolved with truth eliminated, and wrong.

[FIGURE 6: four-way outcome split by ratio and contributor]

Figure 6. Four-way outcome split. Autosomal loci per ratio across the four outcomes.

For the autosomal minor the split was 73 / 38 / 4 / 11 at 3:1, 4 / 83 / 30 / 9 at 9:1 and 4 / 3 / 36 / 41 at 19:1. For the major it was 119 / 4 / 0 / 3, then 125 / 1 / 0 / 0, then 38 / 35 / 0 / 11. The 9:1 row was the informative one. Only 4 of 126 minor loci were called, but the truth survived among the alternatives at 83 of them and was eliminated at 30. At that ratio the method was not losing the minor contributor, it was failing to pin it to one split.

Truth was lost, meaning wrong or unresolved with truth eliminated, at a repeating set of loci. Out of six mixtures per ratio, D18S51 lost the minor 3 times at 3:1 and 6 at 9:1, PENTAE 3 and 4, D10S1248 2 and 5, D16S539 2 and 5, FGA 2 and 3, D7S820 0 and 3, and D22S1045 2 and 0. DYS481 was the only Y locus to lose the minor at 3:1, at 2 mixtures, rising to 3 at 9:1, with DYS390 at 0 and 3. On the major autosomal arm only D22S1045, 2 and 0, and PENTAE, 1 and 0, lost truth at all.

### 4.4 Which axis carries the gain

The molecule offered two stutter-invariant axes, the flanking SNP haplotype and the internal repeat block pattern, and the scoring table recorded for each locus whether a panel SNP was informative there. The net gain over the baseline was stratified on that flag.

[TABLE 6: net gain split by flank-SNP informativeness]

Table 6. Gain by axis availability. Net difference against the baseline in each subset.

At 3:1 the informative subset, n = 26, gained 2 calls and the uninformative subset, n = 100, gained 20. At 9:1 the informative subset, n = 24, lost 2 and the uninformative subset, n = 102, gained 4. The repeat block structure axis carried the result. The gain appeared almost entirely at loci where the flank-SNP axis did nothing.

Two independent things accounted for that. The panel was thin at these flanks: 58 sites were usable inside the amplicons across 21 loci, where selecting on superpopulation rather than global minor allele frequency would have given 81 sites across 26 loci. Separately, the flank haplotype branched the peel but never voted in the dosage fit, so even where a SNP was informative it could only sharpen the peeled depths. One caveat bounded the comparison: the baseline was unpeeled, so it ablated the identity axes and the stutter peel together, and the gain of 22 measured both.

### 4.5 The Y panel, against the baseline and with its caveat

The Y results carried a caveat that must come before the numbers. At 177 of 399 locus comparisons, 44.4%, the two men in a mixture carried the same Y allele, so the minor call was free and any method scored it. Results were computed for the full panel and for the subset where the contributors differed.

[TABLE 7: Y minor recovery, full panel and differing subset]

Table 7. Y panel minor recovery. Correct calls per method in each locus set.

Across the full panel the molecule method called 124 of 126 minor Y loci at 3:1 against 81 for the baseline, and 100 of 126 at 9:1 against 40. Restricted to the 70 loci per ratio where the two men differed, the figures were 70 against 64 at 3:1 and 53 against 38 at 9:1. At 19:1 that subset collapsed, at 0 of 47 correct against 1 for the baseline. The major Y arm was called at 126 of 126 by both methods at 3:1 and at 9:1. Y loci are haploid, so the fit divided locus depth two ways rather than four.

### 4.6 Where it breaks: the ratio estimator, not the detection floor

A failure at high ratio could be a detection floor, too few minor reads to see, or a failure of the mixture ratio phi on which the fit is conditioned. The two were separable because the QC stage recorded which estimator produced phi: the Y ratio led, gated by `min_y_loci = 5`, and an autosomal depth grid fit stood in whenever that gate was not met.

[FIGURE 7: called phi against truth by estimator source]

Figure 7. Called phi against truth. One point per mixture, marked by estimator source.

[TABLE 8: per-mixture phi, source and minor wrong-call rate]

Table 8. Ratio estimation and its consequence. Deviation from truth against wrong-call share.

phi was Y-sourced in all six 3:1 mixtures and in five of the six 9:1 mixtures. There the deviation from truth ran from -0.0353 to +0.0202, and the minor arm was wrong at 11 of 126 loci at 3:1, 8.7%, and 3 of 105 at 9:1, 2.9%. phi fell back to the autosomal depth fit in the other five mixtures, C9_P1 and all four 19:1 mixtures, where it returned 0.560 to 0.750 against a truth of 0.900 to 0.950, a deviation of -0.150 to -0.390. The minor was wrong at 6 of 21 loci in C9_P1, 29%, and at 41 of 84 across the 19:1 mixtures, 49%.

C9_P1 served as a natural control: the same nominal 9:1 ratio and depth as five other mixtures, differing only in that the Y estimator did not fire. phi came back at 0.750 against 0.900, and the mixture produced 6 wrong minor calls on its 21 autosomal loci, against 3 across the 105 loci of the other five 9:1 mixtures.

The behaviour below that floor must be reported plainly. At 19:1 the minor genotype was wrong at 41 of 84 loci, and those calls were written to `minor_profile.tsv` with the same resolved status as any other. The tool did not decline. The 1:1 mixtures showed the same weakness from the other side: the Y estimator read 0.5361, 0.5330 and 0.5445 against a true 0.5, but the balanced branch substituted the autosomal depth fit, returning 0.5800, 0.5850 and 0.5750, worse than the estimate it replaced in all three cases.

---

<!-- section 5: 734 words -->
## 5. Discussion

### 5.1 Was the product's functionality as predicted?

The central prediction held. A stutter-invariant axis recovered minor alleles colliding in length with a major contributor's stutter product: at 3:1 the molecule method called 73 of 126 autosomal minor loci correctly against 51 for the length-only baseline, with 30 loci gained against 8 given up. The gain reproduced in all six pairings, at +4, +2, +4, +5, +2 and +5 calls.

The first wrong prediction concerned the axis. The flanking SNP haplotype had been designed as the discriminator and the repeat block structure as its support, and the stratification reversed that ordering. At 3:1 the 26 loci with an informative panel SNP gained a net 2 calls against 20 across the 100 without, and at 9:1 the informative subset lost 2 while the uninformative gained 4. Two structural causes were found: 58 usable in-amplicon sites across 21 of the 42 loci, and a flank haplotype that branched the peel without entering the dosage fit.

The second concerned the shape of the failure, expected to be loss of the minor from the data. At 9:1 the truth instead survived among the written alternatives at 83 of 126 loci and was absent at only 30, so the minor was retained and could not be pinned to a single split. At 19:1 the mode changed again and the tool asserted, calling 41 of 84 minor loci wrong behind an autosomal-depth phi of 0.560 to 0.615 against a true 0.950.

One outcome over-delivered: the major profile lost 0 loci at 3:1 and 1 at 9:1.

### 5.2 The failing loci were already known to fail

The loci lost in mixture were the loci MaSTRspy had already flagged in single-source material (Alsuwaidi et al., 2026). Counted over the 6 mixtures per ratio, the minor truth was lost at D18S51 in 3 at 3:1 and 6 at 9:1, D10S1248 in 2 and 5, PENTAE in 3 and 4, FGA in 2 and 3, D22S1045 in 2 and 0, and DYS481 in 2 and 3, the only Y locus losing truth at 3:1. D18S51 was built from AGAA repeats and FGA from AAAG repeats, and both carried elevated noise across every basecaller tested. D10S1248 dropped out under normalisation, and PENTAE carried an allelic imbalance intrinsic to the kit chemistry. DYS481, a CTT trinucleotide repeat, carried a calibrated n-1 stutter ratio of 0.4393, the highest of any locus in the panel, against 0.1927 for the next highest Y locus. Only D16S539, lost in 2 and 5 mixtures, was absent from the prior list. Mixture failure was therefore inherited from single-source locus quality rather than created by deconvolution, so the remedy lay upstream in chemistry and basecalling, and the pattern supported the earlier recommendation of locus-specific thresholds.

### 5.3 Context, and what the method cannot claim

[TABLE 9: the method's limitations, each with the design decision that produced it and the result it constrains]

Table 9. Limitations of MixMaSTR. Each row gives a limitation, the implementation choice responsible, and the reported result it bounds, covering the least-squares inference, the point estimate of phi, the discarding of ambiguous reads, the two-contributor assumption, the tolerance of 0.0075 swept against the truth of these same mixtures, the three reference profiles and single chemistry, and the length-only baseline, which ablates the identity axes and the stutter peel together so that the +22 at 3:1 measured both.

The nearest published comparator deconvolved 2-person mixtures from 10,230 SNPs of the ForenSeq Kintelligence panel using a random forest over 9 genotype combinations trained on 10,000 in silico mixtures, and returned a posterior probability with every call (Lennartz et al., 2027). MixMaSTR used 42 loci, no training data and a deterministic fit, and returned a genotype with no probability attached. Their minor-contributor performance also degraded below 10% of the mixture, with the most significant loss of true positive loci below 60% and roughly 50% loss at 5-20%. That two methods sharing no marker type, no inference procedure and no data shared a floor at a similar contributor fraction was the strongest external support available for the floor reported in Section 4. It also fixed what the tool could not claim: genotypes were reported and weight of evidence was not, so this was not probabilistic genotyping in the SWGDAM sense, and a likelihood ratio would require both a likelihood and the SNP-STR haplotype frequencies that the repository did not ship.

---

<!-- section 6: 338 words -->
## 6. Conclusions and Further Work

### 6.1 Conclusions against the aims

Aim 1 was met: a deterministic seven-stage pipeline recording SHA-256 of seven inputs, nine output tables per run, and 150 tests at 79% coverage under aligner-free continuous integration.

Aim 2 was met at one ratio: at 3:1, 73 of 126 autosomal minor genotypes were recovered against 51 for the length-only baseline, in all six pairings, at no cost to the major, and 124 against 81 on the Y panel.

Aim 3 was met as a boundary. At 9:1 the net gain was two loci, but the truth survived among the alternatives at 83 of 126, so the minor was retained without being pinned. At 19:1 the method failed, with 41 of 84 minor calls wrong and nine major loci lost, because those mixtures fell back to the autosomal depth fit, returning phi of 0.560 to 0.615 against 0.950.

Aim 4 was met against expectation. Repeat block structure carried the gain; the flank-SNP axis added almost none of it.

### 6.2 Further work, in the order the evaluation points to

Phi was the first target, since the estimator and not the evidence was what failed. It came from the Y ratio where that applied and from an autosomal depth grid otherwise, which produced every large error. Fitting phi jointly with the contributor split, or refusing to call when no Y estimate is available, would turn the 41 wrong calls at 19:1 into refusals.

Second, the flank-SNP axis was untested rather than refuted. It should vote in the dosage fit instead of only branching the peel, and panel sites should be chosen on superpopulation minor allele frequency, which gave 81 usable in-amplicon sites against 58.

Third, a peeled length-only baseline would separate the axis contribution from the stutter peel, which the present ablation removed together.

Fourth, a count likelihood would replace least squares, giving a goodness of fit and an interval on each call.

Fifth, more than two contributors, more donors, and the tolerance re-selected on held-out mixtures.

---

<!-- BODY TOTAL: 6089 words (target 5000, over by 1089) -->