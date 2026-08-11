# MixMaSTR: deconvolution of two-person STR mixtures from nanopore reads using stutter-invariant sequence axes

**[NAME]**

**[STUDENT NUMBER]**

**MSc Bioinformatics**

Supervisor: **[SUPERVISOR]**

A report submitted in partial fulfilment of the requirements for the MSc Bioinformatics Degree at The University of Glasgow

August 2026

---

## Summary

Forensic identification rests on short tandem repeats, stretches of the genome in which a short motif is repeated a variable number of times. The standard instrument separates them by fragment length alone. During amplification the copying enzyme slips, leaving a by-product one repeat shorter than each true allele, at a rate that reached 0.4393 of the parent signal at the worst locus measured here. When two people contribute to one sample in unequal amounts, the smaller contributor's true allele and the larger contributor's slippage by-product can be the same length, and no measurement of length can separate them.

A nanopore sequencer reads each molecule end to end rather than measuring its size, so one read carries three things at once: the pattern of single-letter variants in the sequence flanking the repeat, the internal arrangement of repeat blocks, and the repeat length. Slippage changes only the third. Two of the three properties are therefore unaffected by it, and a by-product can be mistaken for a true allele only where it matches its parent on both.

A tool, MixMaSTR, was built to exploit that. It assembles each read into a three-part identity, folds slippage products back into their parents within each identity branch rather than along the length axis, estimates the ratio between the two contributors, and fits the best two-person split of the read depths at every locus. Per-locus slippage rates were measured beforehand from single-source material of known genotype.

Twenty-one two-person mixtures were built from three reference samples at 1:1, 3:1, 9:1 and 19:1 including reciprocals, with delivered proportions verified to within 0.0008 of the intended value. Accuracy was compared against a baseline given the same data reduced to length and depth, scored on exact allele pairs against independent reference genotypes.

At 3:1 the method recovered 73 of 126 minor-contributor autosomal genotypes against 51 for the length-only baseline, gaining 30 loci and giving up 8, improving in all six sample pairings at no cost to the major contributor. On the male-specific panel it recovered 124 of 126 against 81. At 9:1 the correct answer survived among the tool's own listed alternatives at 83 of 126 loci without being pinned to one. At 19:1 the method failed, calling 41 of 84 minor genotypes wrongly.

The gain came almost entirely from loci where the flanking variants were uninformative, so the internal block arrangement carried the result. The failure at 19:1 traced to the contributor-ratio estimator rather than to any shortage of minor reads: where the male-specific estimator was unavailable, the fallback returned 0.560 to 0.615 against a true 0.950, and the tool asserted wrong genotypes instead of declining to call. That behaviour is the main obstacle to practical use.

---

## Abbreviations

| Abbreviation | Expansion |
|---|---|
| BAM | Binary Alignment Map, the compressed form of aligned sequencing reads |
| BED | Browser Extensible Data, a plain-text format for genomic intervals |
| CE | capillary electrophoresis |
| CI | continuous integration |
| DNA | deoxyribonucleic acid |
| FASTA | plain-text format for nucleotide sequences |
| GRCh38 | Genome Reference Consortium human build 38 |
| IQR | interquartile range |
| MPS | massively parallel sequencing |
| ONT | Oxford Nanopore Technologies |
| PCR | polymerase chain reaction |
| QC | quality control |
| SHA-256 | Secure Hash Algorithm, 256-bit digest |
| SNP | single nucleotide polymorphism |
| STR | short tandem repeat |
| SUP | super-accurate, the highest-accuracy ONT basecalling model class |
| SWGDAM | Scientific Working Group on DNA Analysis Methods |
| TSV | tab-separated values |
| Y-STR | short tandem repeat on the Y chromosome |

---

## 1. Introduction and Aims

<!-- 806 words (+81 in figure and table legends) -->

### 1.1 Mixed profiles and the stutter collision

A two-person sample separated by capillary electrophoresis returns peak heights and no direct evidence of which peaks belong together. Each allele is measured on one axis, fragment length. The measurement is degraded before it is read: polymerase slippage during PCR across a short tandem repeat leaves an n-1 product one repeat unit below each true allele, at a locus-specific rate. Over the single-source runs used for calibration here, the n-1 stutter ratio ran from 0.0118 at TH01 to 0.1569 at D12S391 across the 21 autosomal loci calibrated, and reached 0.4393 at DYS481.

The collision follows from those two facts. In a 9:1 mixture the minor contributor's alleles carry about a tenth of the reads at a locus, the same order as the major contributor's stutter. Where the minor's allele sits one repeat below the major's, both products have the same length and the instrument returns one peak of the summed height. A stutter filter cannot separate them, and a threshold only decides which of the two readings is reported.

### 1.2 One read, three axes, two of them stutter-invariant

A nanopore read spanning the entire amplicon is a different kind of observation. Three properties were read off each alignment: the haplotype defined by SNPs in the flanking sequence, the internal structure of the array as an ordered pattern of motif blocks, and the total repeat length that capillary electrophoresis would report. That tuple was termed a molecule here.

Two of the three axes are stutter-invariant. A slippage event changes the count of one block by one unit and copies the rest of the template faithfully, so the stutter product inherits its parent's flanking haplotype and its parent's block pattern. Stutter can therefore only fold back onto a peak sharing both. Where the contributors differ on either axis at a locus, the major's stutter stays inside the major's branch and never reaches the minor's evidence.

The argument makes a prediction that can fail. At a locus where neither axis separates the contributors, the molecule holds nothing beyond length and depth and must return what a length-only fit returns, so any gain has to concentrate where an axis is informative. The comparison was stratified on that variable in section 4.4.

The platform charged for this. Per-read error leaves single-base evidence weak (Delahaye and Nicolas, 2021), so a flanking haplotype rests on bases that may individually be wrong, whereas block structure is a pattern spread over several repeat units.

[FIGURE 1: one read carrying its three axes, beside the same locus reduced to length, where the minor allele and the major's stutter merge into one peak]

Figure 1. The three axes carried by one read. A read spanning the amplicon yields a flanking SNP haplotype, an ordered block pattern and a repeat length. Slippage alters only the third, so a stutter product stays inside its parent's branch, whereas the length axis alone merges it with a minor contributor's true allele.

### 1.3 What exists, and the gap

Nanopore STR profiling is established for single-source samples. STRspy produced accurate autosomal profiles from MinION data (Hall et al., 2022), a subset of loci was shown to suit single-contributor nanopore profiling (Tytgat et al., 2020), and MaSTRspy, the tool this project extends, genotyped single-source samples under the SUP v5.2 basecalling model the prior work found best (Alsuwaidi et al., 2026). None of them has any concept of a mixture: each calls an allele from normalised read depth, assuming one contributor. Sequence carries allelic resolution beyond length in massively parallel sequencing of the same loci (Gettings et al., 2016), where it has subdivided alleles rather than separated contributors. Probabilistic genotyping for capillary electrophoresis does handle mixtures, and models peak heights on the length axis, the axis the collision destroys. Direct deconvolution has been demonstrated on SNPs rather than STRs, over 10,230 markers with a random forest trained on 10,000 in silico mixtures (Lennartz et al., 2027), which needs a dense marker set and training data. The prior benchmarking work closed by recommending that "future research must involve comprehensive mixture studies varying contributor ratios and DNA quantities" (Alsuwaidi et al., 2026). That recommendation was taken up here.

### 1.4 Aims and objectives

The aim was to establish whether the identity information inside a single nanopore read resolves a two-person STR mixture where fragment length alone does not. Five objectives followed.

1. Build MixMaSTR, assembling MaSTRspy's per-locus aligned reads into molecules, folding stutter within haplotype and block-pattern branches, and fitting a two-contributor split per locus.
2. Calibrate per-locus stutter ratios and amplification from single-source runs, where each stutter peak's parent came from truth rather than from peak heights.
3. Generate a benchmark of 21 two-person mixtures at 1:1, 3:1, 9:1 and 19:1 with reciprocals, delivered fractions verified against nominal.
4. Measure per-locus accuracy for both contributors against a length-only baseline, scored against independent truth on exact allele pairs.
5. Determine which axis carries any gain, and establish the ratio envelope in which the method is safe and how it fails outside it.

The research question follows: at which ratios do the two stutter-invariant axes recover minor alleles a length-only fit loses, and where do they stop. Answering it required a specification, a comparator and a rule for what would count as success, which section 2 sets out.

---

## 2. Analysis

<!-- 559 words (+181 in figure and table legends) -->

The aim of section 1.4 fixed the question. It did not fix what had to be built, or how the answer would be judged, and both were settled before implementation began.

### 2.1 Problem statement and requirements capture

MaSTRspy genotypes one person at a time. It has no representation of a second contributor, so a locus carrying more than two alleles is either mis-called or discarded. The obstacle behind that limitation is the length degeneracy of section 1.1: once a minor contributor's share approaches the local stutter rate, its true allele and the major contributor's stutter product occupy the same fragment length. Nine functional requirements were derived from it, covering molecule construction, calibration, stutter removal, contributor count, ratio estimation, the fit, near-ties, provenance and determinism.

[TABLE 1: requirements R1-R9, each with the module that implements it and the output file that evidences it]

Table 1. Requirements capture. R1-R9 as fixed before implementation, with the implementing module under `mixmastr/` and the run output that evidences it. Deliberate exclusions are listed beneath the table: no likelihood ratio, no more than two contributors, no degraded or inhibited template, no allele discovery outside the supplied reference database, and no per-base quality weighting.

### 2.2 Why no existing tool family satisfies the requirements

Four families were surveyed, and none was rejected for poor performance in its own domain. Probabilistic genotyping software for capillary electrophoresis models mixtures, and models them on peak height at a fragment length. Forensic MPS callers report sequence-resolved alleles for a single source. Long-read STR genotypers target disease-associated expansions or single-source forensic panels. The closest comparator, Lennartz et al. (2027), does deconvolve two-person mixtures directly, and does so from 10,230 SNPs on a dedicated kit, which is a different question from a 42-locus STR panel that must stay comparable with the CE databases already in use (Butler, 2023).

[TABLE 2: capability matrix, tool family against requirement]

Table 2. Capability matrix. Rows are CE probabilistic genotyping, forensic MPS callers, long-read STR genotypers, direct SNP deconvolution (Lennartz et al., 2027) and MixMaSTR; columns are the requirements of Table 1, marked met, partly met or out of scope with the reason in the cell.

### 2.3 What would count as success: the baseline and the rules fixed in advance

The comparator was not a second program. `LengthOnly` in `analysis/score_runs.py` pooled every molecule at a locus by repeat length and returned it unpeeled, and the same deconvolution code, the same mixture proportion and the same gate on which loci carried a stutter calibration then acted on that pooled input. The two arms differed in their input and not in their inference, so the ratio estimator could not explain a difference between them.

That baseline was unpeeled, which limited what it could be used to claim. Ablating to length only removed the two identity axes and the stutter peel together, so any margin measured the pair rather than the axes alone. A peeled length-only arm was not built. Statements about which axis carried the margin therefore rested on stratifying loci by whether the flanking-SNP panel was informative there, the weaker of the two available arguments, and were presented as such.

The following rules were fixed before results were inspected. Ratios were never pooled, since pooling would let the easy ratio pay for the hard one. The 1:1 mixtures were excluded from the headline because at a balanced ratio major and minor are not identifiable. A call counted as correct only on an exact unordered allele pair, and one scoring function was applied to both arms and both contributors. Truth was read from `assets/truth/` and from nothing the tool wrote, and which contributor was major was taken from the mixture name, that is from the read counts, so the assignment could not be circular.

One parameter broke this discipline and was disclosed rather than defended: the rival-split tolerance of 0.0075 was swept against the truth of these same mixtures. The sweep is recorded in `config/default.toml` and revisited in section 5.3.

[FIGURE 2: the two scoring arms, sharing every stage except the input to the fit]

Figure 2. Scoring design. Both arms take peeled or pooled molecules into one deconvolution routine under a shared mixture proportion, isolating the input representation. The dashed boundary marks what the length-only arm removes: both identity axes and the stutter peel.

With the requirements and the standard of proof fixed, the implementation can be described in the order the data passes through it.

---

## 3. Product

<!-- 1,219 words (+203 in figure and table legends) -->

Nine requirements and one comparator specified what MixMaSTR had to do. What follows is what was built, in the order a mixture travels through the pipeline.

### 3.1 Architecture and the stage contract

MixMaSTR was built as a chain of stages rather than a single pass over the reads. Each stage takes files or rows and returns rows, which the driver writes to tab-separated files, so a stage can be run alone, checked against the reads it came from, or replaced without touching the stages either side. The decision came out of debugging, where the recurring difficulty was tracing where an answer had come from. Three inputs are MaSTRspy artefacts rather than anything MixMaSTR produces: the per-locus BAMs in `<mixture>/iso/`, the per-locus reference FASTAs and structure-variant catalogue, and the whole-genome alignment to GRCh38. Calibration reads a fourth, a single-source summary produced under the SUP v5.2 basecalling model (Alsuwaidi et al., 2026).

[FIGURE 3: pipeline graph, offline calibration feeding the per-mixture chain classify - flank SNPs - join - peel - QC - deconvolve, with MaSTRspy inputs on the left and ten output files on the right]

Figure 3. The MixMaSTR pipeline and its stage contract. Boxes are stages, cylinders are files, and edges carry rows handed from one stage to the next and written out by the driver. The calibration tables come from a separate offline run and are consumed by every mixture.

### 3.2 Calibration, run offline and versioned

Stutter ratios were measured from the single-source runs, where the genotype is known, so the parent of a stutter peak was looked up in `assets/truth/` rather than inferred from peak heights. A Y locus is haploid and gives one clean parent and an autosomal homozygote gives one; a heterozygote gives two unless its alleles sit within one repeat of each other, where each stands in the other's stutter, and `MIN_GAP` = 2 excluded that case. The ratio was written per direction as stutter bin reads over parent bin reads, with a standard deviation and an observation count per locus. A second table holds each locus's share of a run's reads as an interquartile mean over barcodes, so a locus falling far below its calibrated share is dropped as an amplification dropout rather than called.

### 3.3 Building a molecule: classify, flank SNPs, join

The structure assignment was delegated to the aligner rather than written as a repeat parser. Each locus's reference FASTA holds one contig per catalogued allele, named so that it carries both length and block composition, as in `D12S391_CE18_[AGAT]11_[AGAC]6_[AGAT]1`, and reads were remapped with `minimap2 -ax map-ont` so that the best-matching contig became the read's identity. Only primary records were used, and deduplication sat ahead of the aligner, because the per-locus BAMs carry every read twice and where the two copies disagreed the aligner's output order decided which structure the read received.

The flank-SNP stage pileups the genome BAM at every panel site outside its locus's repeat span, recording a base matching neither reference nor catalogued alternate as missing rather than as a third allele. The two views were joined on `(locus, read id)`, and a read was kept only where the bases it saw were compatible with exactly one haplotype holding at least `min_hap_support` of the locus. Sharing ambiguous reads fractionally was rejected because the peel depends on whole counts, at a cost of 50,008 reads over the 21 mixtures, 0.89% of all molecules, 32,061 of them at D7S820 alone.

### 3.4 The peel: folding stutter on the block lattice

Stutter was folded back into its parent inside each `(flank haplotype, structure class)` branch, and within a branch the peaks were keyed by block vector and length together. A compound repeat has more than one n-1 product, since any block can lose a repeat, so a parent's stutter was spread over the products observed, weighted by each block's own repeat count, rather than moved one step along a number line. Length was kept alongside the blocks because two contigs can spell one block vector at different CE, as D19S433 does at 13.2 and 14.

The peel ran in two passes so that no peak was peeled twice. Pass one walked the branch tallest first and accepted a peak as a real allele unless a taller accepted neighbour one repeat away explained its reads at the calibrated ratio plus `stutter_band_sd` = 2.0 standard deviations. In pass two each real allele reclaimed the stutter it had thrown onto a real co-allele, since stutter lands on a neighbour whether or not that neighbour is an allele; every peak not accepted handed its remaining depth back, split across its possible parents in proportion to what each was expected to throw. At D21S11 in mixture C3_P1, 7,570 reads entered as 93 atoms and 7,570 left as 75.

[FIGURE 4: D21S11 in C3_P1 before and after the peel, depth against CE, coloured by block vector]

Figure 4. One locus before and after the peel. Left, the 93 raw atoms at D21S11 in the 3:1 mixture C3_P1; right, the same locus as 75 peeled atoms. CE 30 on the `[TCTA]6_[TCTG]5` vector, 254 reads before, hands 251 to the CE 31 peak of that vector, while the CE 31 peak on `[TCTA]5_[TCTG]6`, 52 reads before, survives at 59.0.

A locus with an amplification row but no stutter row was not called unless `--allow-uncalibrated` was passed. Measured `sr_minus` ran from 0.0053 at DYS458 to 0.4393 at DYS481 over the 42 calibrated loci, so no universal value is defensible, and an unpeeled locus reaches the fit carrying a phantom peak at up to 0.44 of its parent's depth. One locus in the shipped tables, PENTAD, is refused on this rule.

### 3.5 QC, the mixture ratio and the dosage fit

The contributor count was taken from peeled allele counts, as the greater of half the autosomal allele count rounded up and the number of distinct Y alleles, believed only where at least `min_loci_agree` = 2 loci agree. Sex came from amelogenin read dosage, with a female flagged below a male fraction of 0.85.

The mixture ratio phi was chosen by priority rather than combined. The Y estimator takes the depth-weighted mean of the taller peak's share at Y loci showing two peaks, after an IQR fence, and is gated at `min_y_loci` = 5. Where it did not fire, an autosomal depth fit grid-searched phi over 101 points from 0.500 to 1.000. The flank-SNP ratio is reported and leads only when asked for, being biased by zygosity and by ONT SNP error.

Genotypes were fitted conditional on that phi, a point estimate and not a parameter of the fit. One major chromosome copy was predicted to hold phi over the ploidy-weighted denominator of the locus depth and one minor copy (1 - phi) over the same, so a shared allele is an atom drawing a copy from both people. Every assignment of copies to contributors was enumerated, and the split with the least sum of squared error against observed shares won. A rival within `tolerance` = 0.0075 left the locus unresolved and sent the near-tie genotypes to `possibilities.tsv`.

### 3.6 Output states, determinism and verification

A locus ends a run resolved with alleles, unresolved with its alternatives listed, not applicable where the contributor has no chromosome there, or absent, in which case `locus_status.tsv` says whether the aligner failed, the reference was missing, amplification fell below its calibrated share, or no stutter calibration existed. Exit codes carry the same distinction to a batch harness: 0 profiles written, 1 bad input, 2 no data, 3 fewer than two contributors, 4 more.

[TABLE 3: the ten files written per run, with the columns each carries and the question it answers]

Table 3. Run outputs. One row per file written to the output directory, from `molecules.tsv` and `peeled.tsv` through the two profiles and `possibilities.tsv` to `run_manifest.json`.

`run_manifest.json` records the SHA-256 of the config, both calibration tables, the panel, the locus BED, the amelogenin BED and the genome BAM, with tool versions and the QC block. The test suite is 150 tests at 79% statement coverage, and CI runs on a GitHub Actions runner with neither samtools nor minimap2 installed, deliberately, so a test reaching classify has to supply its own alignment records. Determinism was verified rather than assumed: two runs of the same mixture into different directories differ only in the output path recorded inside the manifest.

A tool that runs deterministically is not thereby a tool that is right, and the benchmark built to test that is the subject of section 4.

---

## 4. Evaluation

<!-- 1,446 words (+267 in figure and table legends) -->

Nothing in section 3 establishes that the molecule beats the length axis. That needed mixtures of known composition, a baseline computed on the same data, and the scoring rules already fixed in section 2.3.

### 4.1 The benchmark, and a defect found inside it

Mixtures were built from the same three reference samples as the single-source benchmark (Alsuwaidi et al., 2026), so component genotypes were known. Replicates were pooled into one genome BAM and one BAM per locus, each read tagged with a read group so a mixture can be taken apart again. Mixing used `samtools view -s`, which selects reads by hashing the read name, so one seed drew identical reads from the genome BAM and from all 44 per-locus BAMs and the two views could not drift apart. Twenty-one mixtures were built, every pairing at 1:1, 3:1, 9:1, 19:1 and the reciprocals, to a target of 320,000 mapped primary reads at seed 42.

[FIGURE 5: delivered against nominal minor fraction for all 21 mixtures, before and after the read-counting correction]

Figure 5. Mixture construction and its correction. Delivered minor fraction against nominal for all 21 mixtures, under the original alignment-record count and under the corrected primary-read count, measured per read group.

The first build was wrong. Each component's read count summed column 3 of `samtools idxstats`, which counts alignment records including secondary and supplementary, and divided it into a read-denominated target. Promega 2800M carried 96,807 secondary alignments against 34,144 for Control DNA 007 and 38,045 for NIST C, so each component was thinned by its own multi-mapping burden. A nominal 3:1 was delivered as 3.39:1, and the 1:1 mixtures at 0.5317, 0.5038 and 0.5279. The count was replaced with `samtools view -c -F 0x904`, mapped primary records only, and all 21 mixtures were rebuilt. Delivered fractions then landed within 0.0008 of nominal, and the headline result was unchanged.

Of the 21 mixtures, 19 were scored. C1_T19 and P1_T19 returned exit code 3, fewer than two contributors detected, and produced no calls; both are 19:1 with NIST C as major.

### 4.2 Autosomal minor recovery against the length-only baseline

The length-only baseline of section 2.3 was computed inside the same run, under the same phi, tolerance and locus set, so the fit saw what a length-based tool would see.

[TABLE 4: autosomal minor calls per method, by ratio]

Table 4. Autosomal minor recovery. Correct calls per method and the net difference, per ratio, over 21 autosomal loci per mixture.

At 3:1 the molecule method called 73 of 126 autosomal minor loci against 51 for the baseline, a net gain of 22. At 9:1 the arms returned 4 and 2 of 126, and at 19:1 4 and 5 of 84. All six 3:1 mixtures improved: C1_P3 by 4, C1_T3 by 2, C3_P1 by 4, C3_T1 by 5, P1_T3 by 2 and P3_T1 by 5.

[FIGURE 6: net gain over baseline per 3:1 mixture]

Figure 6. Per-pairing consistency at 3:1. Net minor calls gained over the baseline in each of the six sample pairings.

A net figure hides traffic in both directions, so every locus was tabulated under both methods.

[TABLE 5: baseline status against molecule status at 3:1]

Table 5. Transition matrix at 3:1. Autosomal minor loci moving between outcomes, n = 126.

Of those 126 loci, 43 were correct under both methods, 27 moved from unresolved to correct and 3 from wrong to correct, while 7 correct calls became unresolved, 1 correct became wrong and 9 unresolved became wrong. Thirty loci were gained and 8 given up. The major contributor paid a cost that grew with the ratio: 0 loci at 3:1, both arms calling 119 of 126; 1 locus at 9:1, 125 against 126; and 9 loci at 19:1, 38 against 47.

### 4.3 The four-way split: what "not called" is hiding

A locus not called correctly could have failed in two ways, and a single "not called" count merged them. The rejected alternatives were written to `possibilities.tsv`, so each unresolved locus was classified further by whether the true genotype was still among the splits being chosen between: correct, unresolved with truth retained, unresolved with truth eliminated, or wrong.

[FIGURE 7: four-way outcome split by ratio and contributor]

Figure 7. Four-way outcome split. Autosomal loci per ratio across the four outcomes, minor and major arms.

For the autosomal minor the split was 73 / 38 / 4 / 11 at 3:1, 4 / 83 / 30 / 9 at 9:1 and 4 / 3 / 36 / 41 at 19:1. For the major it was 119 / 4 / 0 / 3, then 125 / 1 / 0 / 0, then 38 / 35 / 0 / 11. The 9:1 row was the informative one: only 4 of 126 minor loci were called, the truth survived among the alternatives at 83 of them, and it was eliminated at 30. At that ratio the minor contributor was retained in the evidence and left unpinned to one split.

Truth was lost, meaning wrong or unresolved with truth eliminated, at a repeating set of loci. Out of six mixtures per ratio, D18S51 lost the minor 3 times at 3:1 and 6 at 9:1, PENTAE 3 and 4, D10S1248 2 and 5, D16S539 2 and 5, FGA 2 and 3, D7S820 0 and 3, and D22S1045 2 and 0. DYS481 was the only Y locus to lose the minor at 3:1, at 2 mixtures, rising to 3 at 9:1, with DYS390 at 0 and 3. On the major autosomal arm only D22S1045, 2 and 0, and PENTAE, 1 and 0, lost truth.

### 4.4 Which axis carries the gain

The scoring table recorded for each locus whether more than one flank haplotype was resolved there, and the net gain over the baseline was stratified on that flag.

[TABLE 6: net gain split by flank-SNP informativeness]

Table 6. Gain by axis availability. Net difference against the baseline in the informative and uninformative subsets, autosomal minor arm.

At 3:1 the informative subset, n = 26, gained 2 calls and the uninformative subset, n = 100, gained 20. At 9:1 the informative subset, n = 24, lost 2 and the uninformative subset, n = 102, gained 4. The gain appeared almost entirely at loci where the flank-SNP axis did nothing, so the repeat block structure axis carried the result.

Two independent things account for that. The panel is thin at these flanks: 58 sites were usable inside the amplicons across 21 loci, where selecting on superpopulation rather than global minor allele frequency would have given 81 sites across 26 loci. Separately, the flank haplotype branched the peel and never voted in the dosage fit, so even where a SNP was informative it could only sharpen the peeled depths. The unpeeled baseline of section 2.3 bounds the reading further.

### 4.5 The Y panel, against the baseline and with its caveat

The Y results carried a caveat that had to come before the numbers. At 177 of 399 locus comparisons, 44.4%, the two men in a mixture carried the same Y allele, so the minor call was free and any method scored it. Results were therefore computed for the full panel and for the subset where the contributors differed.

[TABLE 7: Y minor recovery, full panel and differing subset]

Table 7. Y panel minor recovery. Correct calls per method in each locus set, per ratio.

Across the full panel the molecule method called 124 of 126 minor Y loci at 3:1 against 81 for the baseline, and 100 of 126 at 9:1 against 40. Restricted to the 70 loci per ratio where the two men differ, the figures were 70 against 64 at 3:1 and 53 against 38 at 9:1. At 19:1 that subset collapsed, at 0 of 47 correct against 1. Both methods called the major Y arm at 126 of 126 at 3:1 and at 9:1. Y loci are haploid, so locus depth was divided two ways rather than four.

### 4.6 Where it breaks: the ratio estimator, not the detection floor

A failure at high ratio could be a detection floor, too few minor reads to see, or a failure of the mixture ratio phi on which the fit is conditioned. The two were separable because the QC stage recorded which estimator produced phi.

[FIGURE 8: called phi against truth by estimator source]

Figure 8. Called phi against truth. One point per mixture, marked by estimator source, against the identity line.

[TABLE 8: per-mixture phi, source and minor wrong-call rate]

Table 8. Ratio estimation and its consequence. Per-mixture deviation from truth against the share of minor autosomal loci called wrongly.

phi was Y-sourced in all six 3:1 mixtures and in five of the six 9:1 mixtures. There the deviation from truth ran from -0.0353 to +0.0202, and the minor arm was wrong at 11 of 126 loci at 3:1, 8.7%, and 3 of 105 at 9:1, 2.9%. phi fell back to the autosomal depth fit in the other five, C9_P1 and all four 19:1 mixtures, where it returned 0.560 to 0.750 against a truth of 0.900 to 0.950. The minor was wrong at 6 of 21 loci in C9_P1, 29%, and at 41 of 84 across the 19:1 mixtures, 49%.

C9_P1 served as a natural control: the same nominal ratio and depth as five other 9:1 mixtures, differing only in that the Y estimator was gated out by `min_y_loci` = 5. phi came back at 0.750 against 0.900, and the mixture produced 6 wrong minor calls on its 21 autosomal loci against 3 across the 105 loci of the other five.

The behaviour below that floor must be reported plainly. Those 41 wrong calls were written to `minor_profile.tsv` with the same resolved status as any other, and the tool did not decline. The 1:1 mixtures, excluded from the headline because major and minor are not identifiable there, showed the same weakness from the other side: the Y estimator read 0.5361, 0.5330 and 0.5445 against a true 0.5, and the balanced branch substituted the autosomal depth fit, returning 0.5800, 0.5850 and 0.5750, worse in all three cases than the estimate it replaced.

Those results answer the research question at three ratios and expose two things the design had not predicted, which section 5 takes in turn.

---

## 5. Discussion

<!-- 612 words (+179 in figure and table legends) -->

Section 4 reported what happened. What it means for the design, for the loci that failed, and for what may be claimed on the strength of it is treated here.

### 5.1 Was the product's functionality as predicted?

The central prediction held. A stutter-invariant axis recovered minor alleles colliding in length with a major contributor's stutter product: at 3:1 the molecule method called 73 of 126 autosomal minor loci correctly against 51 for the length-only baseline, with 30 loci gained against 8 given up, reproducing in all six pairings.

The first wrong prediction concerned the axis. The flanking SNP haplotype had been designed as the discriminator and the repeat block structure as its support, and the stratification of section 4.4 reversed that ordering. Two structural causes were found: 58 usable in-amplicon sites across 21 loci, and a flank haplotype that branched the peel without entering the dosage fit. The axis was therefore untested rather than refuted, since the design never gave it a vote in the quantity being fitted.

The second concerned the shape of the failure, which had been expected to be loss of the minor from the data. At 9:1 the truth instead survived among the written alternatives at 83 of 126 loci and was absent at only 30, so the evidence reached the fit and the fit could not discriminate. At 19:1 the mode changed again and the tool asserted, calling 41 of 84 minor loci wrong behind an autosomal-depth phi of 0.560 to 0.615 against a true 0.950.

One outcome over-delivered. The major profile had been expected to lose several loci at every ratio and lost 0 at 3:1 and 1 at 9:1.

### 5.2 The failing loci were already known to fail

The loci lost in mixture were the loci MaSTRspy had already flagged in single-source material (Alsuwaidi et al., 2026). D18S51 is built mostly from AGAA repeats and, with FGA, carried elevated noise across every basecaller tested there. D10S1248 dropped out at every normalisation threshold, and PENTAE carried an allelic imbalance intrinsic to the kit chemistry. DYS481, a CTT trinucleotide repeat, carried a calibrated n-1 stutter ratio of 0.4393, the highest in the panel, against 0.1927 for DYS576 as the next highest. Of the loci losing the minor here, only D16S539 was absent from the prior list. Mixture failure was therefore inherited from single-source locus quality rather than created by deconvolution, so the remedy lies upstream in chemistry and basecalling, and the pattern supports the earlier recommendation of locus-specific thresholds.

### 5.3 Context, and what the method cannot claim

[TABLE 9: the method's limitations, each with the design decision that produced it and the result it constrains]

Table 9. Limitations of MixMaSTR. Each row gives a limitation, the implementation choice responsible, and the result it bounds: least-squares inference with no goodness of fit and no interval, so "resolved" means only that no rival split fell within tolerance; phi as a point estimate from three estimators of maximum type; ambiguous reads dropped rather than shared and base quality unused; a contributor count from allele counts and Y loci with a flat 10% share floor rather than a test against the stutter-and-error null; two contributors only; the tolerance of 0.0075, swept against the truth of these same mixtures over 120 minor calls, where 0.015 returned 71 correct, 6 wrong and 43 unresolved against 82, 7 and 31 at the shipped value, and 0.004 bought six further correct calls while moving the error rate from 8% to 9.3%; three reference profiles, one chemistry and one basecalling model; and the length-only baseline, which ablated the identity axes and the stutter peel together.

The nearest published comparator deconvolved two-person mixtures from 10,230 SNPs of the ForenSeq Kintelligence panel using a random forest over 9 genotype combinations trained on 10,000 in silico mixtures, and returned a posterior probability with every call (Lennartz et al., 2027). MixMaSTR used 42 loci, no training data and a deterministic fit, and returned a genotype with no probability attached. Their minor-contributor performance also degraded below 10% of the mixture, with the most significant loss of true positive loci below 60% and roughly 50% loss at 5-20%. That two methods sharing no marker type, no inference procedure and no data shared a floor at a similar contributor fraction is the strongest external support available for the floor of section 4.6. It also fixes what the tool cannot claim: genotypes were reported and weight of evidence was not, so this is not probabilistic genotyping in the SWGDAM sense, and a likelihood ratio would require both a likelihood and the SNP-STR haplotype frequencies the repository does not ship.

What the work established, and what it leaves to be done, are set against the original objectives in section 6.

---

## 6. Conclusions and Further Work

<!-- 440 words -->

The five objectives of section 1.4 were met unevenly, and the pattern of which held and which did not is itself the result.

### 6.1 Conclusions against the objectives

Objectives 1 and 2 were met. A deterministic seven-stage pipeline was delivered, recording the SHA-256 of seven inputs, writing nine output tables and a manifest per run, and passing 150 tests at 79% coverage under aligner-free continuous integration, with stutter ratios and amplification calibrated from single-source runs against known truth over 42 loci.

Objective 3 was met with a correction recorded rather than hidden. Twenty-one mixtures were delivered within 0.0008 of nominal after an alignment-record count was replaced by a primary-read count.

Objective 4 was met at one ratio and bounded at the others. At 3:1, 73 of 126 autosomal minor genotypes were recovered against 51 for the length-only baseline, in all six pairings, at no cost to the major, and 124 against 81 on the Y panel. At 9:1 the net gain was two loci and the truth survived among the alternatives at 83 of 126. At 19:1 the method failed, with 41 of 84 minor calls wrong and nine major loci lost.

Objective 5 was met against expectation. Repeat block structure carried the gain, the flank-SNP axis contributed nothing measurable, and the safe envelope ended between 9:1 and 19:1 for reasons traced to the ratio estimator rather than to the evidence.

### 6.2 Further work, in the order the evaluation points to

Phi is the first target, since the estimator and not the evidence was what failed at 19:1. Fitting phi jointly with the contributor split, or refusing to call where no Y estimate is available, would turn the 41 wrong calls at 19:1 into refusals, which is the change that matters most for any evidential use.

Second, the flank-SNP axis should vote in the dosage fit instead of only branching the peel, and panel sites should be chosen on superpopulation minor allele frequency, which would give 81 usable in-amplicon sites against 58.

Third, a peeled length-only arm would separate the axis contribution from the stutter peel, which the present ablation removes together.

Fourth, a count likelihood would replace least squares, giving a goodness of fit and an interval on each call, and is the prerequisite for any likelihood ratio.

Fifth, the design extends past two contributors only once all three phi estimators are replaced, and the tolerance should be re-selected on held-out mixtures.

The method as it stands recovers a minor contributor at 3:1 that a length-only fit loses, holds the true genotype among its listed alternatives at 9:1, and returns wrong genotypes at 19:1 without warning.

---

## References

Alsuwaidi, M.S., Albastaki, A., Almulla, H., Omar, A.K. and Almarri, M.A. (2026) Benchmarking nanopore sequencing for autosomal and Y-STR profiling on R10.4.1 flowcell across basecalling models. bioRxiv preprint. doi: 10.64898/2026.07.10.737817

Butler, J.M. (2023) Recent advances in forensic biology and forensic DNA typing: INTERPOL review 2019-2022. Forensic Sci. Int. Synergy 6: 100311

Delahaye, C. and Nicolas, J. (2021) Sequencing DNA with nanopores: troubles and biases. PLoS One 16: e0257521

Gettings, K.B., Kiesler, K.M., Faith, S.A., Montano, E., Baker, C.H., Young, B.A., Guerrieri, R.A. and Vallone, P.M. (2016) Sequence variation of 22 autosomal STR loci detected by next generation sequencing. Forensic Sci. Int. Genet. 21: 15-21

Hall, C.L., Zascavage, R.R., Sedlazeck, F.J. and Planz, J.V. (2022) Potential applications of nanopore sequencing for forensic analysis: accurate profiling of forensic autosomal STRs using the Oxford Nanopore Technologies MinION device. Forensic Sci. Int. Genet. 56: 102629

Lennartz, C., Radecke, S., Fremont-Smith, P., Michaleas, A., Petrovick, M., Antunes, J., Snedecor, J., Padmabandu, G., Stephens, K. and Damaso, N. (2027) Direct deconvolution of unknown DNA profiles in a 2-person mixture for use in investigative forensic genetic genealogy. Forensic Sci. Int. Genet. 86: 103590

Tytgat, O., Gansemans, Y., Weymaere, J., Rubben, K., Deforce, D. and Van Nieuwerburgh, F. (2020) Nanopore sequencing of a forensic STR multiplex reveals loci suitable for single-contributor STR profiling. Genes 11: 381

---

## Appendices

Appendix A. Source code. The complete MixMaSTR repository, `mixmastr/`, `tests/` and `analysis/`, is supplied in the appended archive rather than reproduced in the text.

Appendix B. Requirements specification in full, R1 to R9 with acceptance criteria, the recorded exclusions, and the capability matrix of Table 2 with the reason given in every cell.

Appendix C. Calibration tables as shipped: `config/stutter_ratios.tsv`, 42 loci with n-1 and n+1 ratios, standard deviations and observation counts, and `config/locus_amplification.tsv`.

Appendix D. Full scoring table, `analysis/results/calls.tsv`, 1,596 rows and 21 columns covering 19 mixtures, 42 loci and both contributors under both methods.

Appendix E. Per-mixture QC record: contributor count, sex call, all three phi estimates with the estimator selected, and the delivered read counts per read group for all 21 mixtures.

Appendix F. Reproducibility record: one complete `run_manifest.json`, `environment.yml`, the aligner-free continuous integration workflow, the pytest output for all 150 tests with the 79% coverage report, and the exact commands to rebuild the mixtures and rescore end to end.

---

Notes for the author (not part of the report):

- Body prose across sections 1-6 is 5,082 words; figure and table placeholders plus legends add 911, for 5,993 total if a word processor counts them. Per-section comments give both numbers so the budget can be audited either way. Summary is 447 words.
- Numbers were verified against the repository rather than taken from the drafts: `/Users/malszer/Desktop/MASTERS/MixMaSTR/analysis/results/calls.tsv` (all recovery counts, transition matrix, four-way splits, axis stratification, per-locus failures, phi and wrong-call rates) and `/Users/malszer/Desktop/MASTERS/MixMaSTR/config/stutter_ratios.tsv` (42 loci; `sr_minus` 0.0053 DYS458 to 0.4393 DYS481; autosomal 0.0118 TH01 to 0.1569 D12S391; DYS576 0.1927 next-highest Y).
- Three conflicts between the drafted sections were resolved against the files. The stutter range quoted in draft section 2.1 as the calibration span was full-panel, not autosomal, so section 1.1 now carries the autosomal range and section 3.4 the full-panel one, stated once each. The 1:1 delivered fractions are 0.5317 / 0.5038 / 0.5279 (as in `writeup/report-draft.md`), not the 0.5295 / 0.5018 / 0.5278 in the drafted section 4. The tolerance sweep is recorded in `config/default.toml` as 120 minor calls on the three skewed mixtures, which is now stated.
- Figures and tables were renumbered into one sequence: Figures 1-8, Tables 1-9. The drafts had two different "Figure 1"s.
- Deduplicated: the stutter collision is explained only in 1.1 and referred back to from 2.1; the baseline definition and the scoring rules live only in 2.3; the unpeeled-baseline caveat is stated in full once (2.3) and referred to in one clause each in 4.4 and 5.3.
- Working file: `/tmp/mixmastr_report.md`.