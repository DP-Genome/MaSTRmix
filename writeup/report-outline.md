# MixMaSTR - Final Report Outline

**BIOL5173P MSc Bioinformatics Project, University of Glasgow, 2025/26. Computing project format.**

---

## Title

**Proposed:** MixMaSTR: within-read repeat structure recovers minor-contributor STR genotypes from two-person Oxford Nanopore mixtures

**Alternative 1:** MixMaSTR: stutter-invariant, molecule-level deconvolution of two-person STR mixtures from Oxford Nanopore long reads

**Alternative 2:** Beyond fragment length: recovering a minor contributor from two-person STR mixtures using whole-locus nanopore reads

The proposed title is singular about the axis on purpose. The report's central finding is that one axis did the work and the other did not; a title promising "axes" is contradicted by section 4.4.

---

## Numbers corrected against the repository before drafting

Every figure below was re-derived from `analysis/results/calls.tsv` (21 columns, 1,596 data rows) and from the working tree. The following supersede the project notes and must not be quoted in their old form.

| Claim in circulation | Correct value | Source |
|---|---|---|
| 5,592 lines of Python | **3,131** lines in `mixmastr/`; **5,905** across the tree excluding `build/` (tests 1,936, analysis 838) | `find . -name '*.py' \| xargs wc -l` |
| 18 test modules | **17** modules, 150 tests, 79% coverage | `ls tests/*.py` |
| 21 mixtures scored | **21 built, 19 scored.** 1,596 rows = 19 mixtures x 42 loci x 2 contributors | `calls.tsv` |
| 9:1 gain +6 (README) | **+2** (4 against 2). README is stale - see action items | `calls.tsv` |
| Major costs 2-3 loci per ratio (README) | **0 at 3:1, 1 at 9:1, 9 at 19:1** | `calls.tsv` |
| Y result is 124/126 and 100/126 | True, but the comparison that matters is **124 against 81** at 3:1 and **100 against 40** at 9:1 for length-only | `calls.tsv` |
| Per-pairing 3:1 gains "+4,+5,+4,+5,+2,+2" | Correct multiset, wrong attribution. **C1_P3 +4, C1_T3 +2, C3_P1 +4, C3_T1 +5, P1_T3 +2, P3_T1 +5** | `calls.tsv` |
| 1:1 phi reads 0.533-0.545 | `calls.tsv` records **0.575-0.585**, `phi_source = balanced`. Verify against `run_manifest.json` before quoting either | `calls.tsv` |

**Three action items to close before submission.**

1. **Regenerate `README.md` from the current `calls.tsv`.** The README quotes 74/52 at 3:1, 7 against 1 at 9:1, 31 gained against 9 given up, and a major cost of 2-3 loci per ratio. The re-scored table gives 73/51, 4 against 2, 30 against 8, and 0/1/9. Fix the artefact so it agrees with the report; do not disclose the drift in the report body.
2. **Commit the leave-one-out script and regenerate `results/leave_one_out.tsv` against the current 19-mixture set.** The README states the file's generating script is not in the repository and that the analysis ran on a superseded four-mixture set. A report whose central engineering claim is SHA-256 provenance cannot cite an unreproducible table. If it cannot be regenerated in time, report the hold-out in Appendix E explicitly labelled as a result from the earlier mixture set, and say so in one clause.
3. **Check `structure_informative = 0` at 3:1.** That stratum is n = 7 and the molecule method wins 5 against 0, which should not happen if the flag means what it says. Either the flag is derived differently from the peel's branching or the peel is branching on haplotype at those loci. Resolve it before writing 4.4; if unresolved, report the stratum and state the anomaly rather than smoothing it.

---

## Front matter (not counted toward the 5,000 words)

**FM.1 Title page.** Title, name, student number, MSc Bioinformatics, supervisor(s). Verbatim at the foot: "A report submitted in partial fulfilment of the requirements for the MSc Bioinformatics Degree at The University of Glasgow". Then month and year.

**FM.2 Summary (450 words maximum).** Self-contained, no references, no undefined abbreviations. Plan it as five movements:

- Capillary electrophoresis measures fragment length only, so a major contributor's stutter product and a minor contributor's real allele at the same length are one observation.
- A nanopore read spans the locus and carries the flanking haplotype, the internal repeat block structure and the length together; stutter moves a block count and leaves the first two untouched.
- What was built: a deterministic seven-stage pipeline with a hashed input manifest, 150 tests, and a 19-mixture benchmark from three commercial reference samples whose delivered ratios land within 0.0008 of nominal.
- What was measured: at 3:1, 73 of 126 autosomal minor genotypes recovered against 51 for the same fit on length alone, holding independently in all six sample pairings, at no cost to the major contributor; on the Y panel, 124 against 81.
- What was not delivered: the gain came almost entirely from loci where no flanking SNP was informative; the inference is least squares with no confidence attached to any call; and below a 10% minor the ratio estimator fails and the tool returns confident wrong answers rather than refusing.

**FM.3 Abbreviations.** CE, ONT, MPS, SNP, MAF, LUS, SSE, LR, SWGDAM, QC, phi. DNA, PCR and STR treated as standard and omitted.

**FM.4 Table of contents, list of figures, list of tables.** Optional under the rubric; include, because the body carries seven figures, nine tables and six appendices.

---

# Body: 5,000 words

Running total is shown after each section heading.

---

## 1. Introduction and Aims - **750 words** *(running total: 750)*

*What the marker is looking for: the mechanism argument stated once, cleanly, ending on numbered aims - not a literature survey and not a tutorial on what an STR is.*

### 1.1 Mixed profiles and the stutter collision - **190 words**

- Open on the ambiguity, not on definitions: a two-person mixture puts up to four alleles at one autosomal locus, and PCR stutter places an n-1 peak one repeat unit below every true allele at a locus-specific ratio.
- Give the measured range from this project's own calibration rather than a textbook figure: `config/stutter_ratios.tsv` holds per-locus `sr_minus` from 0.0739 (CSF1PO) to 0.1569 (D12S391), with per-locus standard deviations.
- State the collision in one sentence: at a skewed ratio the minor's true allele and the major's stutter product land at the same fragment length, and CE returns a single peak for both.
- Name the consequence in forensic terms - inconclusive calls at the minor contributor - and state that this is an informational limit of a one-dimensional measurement, not a thresholding failure that a better filter could fix.

### 1.2 One read, three axes, two of them stutter-invariant - **240 words** *(Figure 1)*

- Define the molecule as the tuple read off one alignment: flanking SNP haplotype, internal repeat block vector, CE length. Stress co-observation - these are not three assays to be phased together afterwards.
- Give the invariance argument in two sentences: a slip changes one block's count; it does not change the flank haplotype and it does not change the block pattern, so a stutter product can only fold back into a peak sharing both.
- State the payoff: a minor's real allele survives beside a major's stutter at the same length whenever the two differ on at least one invariant axis.
- **Graft the falsifiability sentence.** State that the claim is falsifiable in its own terms: where the axes carry no information at a locus, the molecule method must equal the length-only baseline there, and section 4.4 tests exactly that. This converts the report's biggest negative result into a prediction the work went on to test.
- Name the cost of the platform in one clause - per-read basecalling error makes single-base evidence weak - which is why base quality and ambiguous-read handling recur as limitations in 5.3.
- Introduce "molecule method" and "length-only baseline" here and use only those terms thereafter.

### 1.3 What exists, and the gap - **150 words**

- One sentence each on three families: continuous probabilistic genotyping of the STRmix and EuroForMix class models peak heights on a length axis and returns a likelihood ratio; forensic MPS callers resolve sequence-level isoalleles but from reads that mostly do not span a compound locus with its flanks; long-read STR genotypers of the straglr, TRGT and tandem-genotypes class size expansions in single-source diploid genomes.
- State the gap in one sentence: no published tool consumes per-molecule co-observation of haplotype, structure and length in a two-person mixture inference. The detailed comparison is Table 2 in section 2.2, so this stays short.
- State what is deliberately not attempted, so the Discussion is not read as a failure to deliver it: no likelihood ratio, no probabilistic genotyping in the SWGDAM sense, no more than two contributors.

### 1.4 Aims and objectives - **170 words**

- **Aim 1.** Implement a deterministic, provenance-recording pipeline that assembles per-read molecules, folds stutter within stutter-invariant branches, and assigns alleles to two contributors.
- **Aim 2.** Quantify, against a like-for-like length-only baseline sharing the same fit, whether the added axes recover minor genotypes that length alone loses.
- **Aim 3.** Establish the detection envelope in mixture ratio and characterise the failure mode at each ratio, rather than reporting one accuracy figure.
- **Aim 4.** Attribute any gain to a specific axis, and report the attribution whichever way it falls.
- Close with a hinge into Analysis: meeting these aims first required the problem to be turned into testable requirements and a comparison whose fairness was fixed before any result existed.

---

## 2. Analysis - **680 words** *(running total: 1,430)*

*What the marker is looking for: evidence the problem was specified and the evaluation pre-registered, so section 4 cannot read as reverse-engineered from the tool's own outputs.*

### 2.1 Problem statement and requirements capture - **180 words** *(Table 1)*

- Inputs fixed by the data: one indexed whole-genome BAM plus 44 per-locus BAMs per sample, hg38, ONT reads basecalled with SUP 5.2.
- Output contract: `major_profile.tsv` and `minor_profile.tsv` with an explicit `.` for an unresolved call, plus `possibilities.tsv` holding the genotypes the fit was choosing between, so a non-call stays informative.
- Functional requirements R1-R5: consume all three axes in one fit; peel only within a (haplotype, block-pattern) branch; enumerate every chromosome-copy assignment for two diploid contributors; publish alternatives for every non-call; refuse to write profiles when the contributor count is not two, with the reason in `locus_status.tsv`.
- Non-functional R6-R9: determinism, two runs differing only in the recorded output path; SHA-256 of six inputs in `run_manifest.json`; calibration separable from inference so it can be held out; a test suite that passes on a runner with no aligner installed.
- Deliberate exclusions recorded as decisions with reasons, not as caveats: no likelihood ratio, no base-quality weighting (`min_baseq = 0`), two contributors only because all three phi estimators are structurally two-person.

### 2.2 Why no existing tool family satisfies the requirements - **180 words** *(Table 2)*

- **Graft the capability matrix.** Score three families against R1-R9 in a table rather than surveying them in prose - table text is excluded from the word count and this discharges the background-survey obligation as an engineering artefact.
- CE probabilistic genotyping (STRmix, EuroForMix, LRmix Studio): the model's input is peak heights on a length axis, so there is no slot for a per-molecule haplotype. Fails R1 in principle, not merely in practice.
- Forensic MPS callers (FDSTools, STRait Razor v3, STRinNGS, toaSTR): resolve isoalleles, but from reads that mostly do not span a long compound locus with its flanks, and handle mixtures by noise-model filtering rather than deconvolution. Partial R1, fails R2.
- Long-read STR genotypers (straglr, tandem-genotypes, TRGT, vamos): single-source diploid sizing; none accepts a mixture ratio and none emits a two-person split. Fails R1 and R3.
- One-sentence gap statement, then hand off. Do not repeat the sentence from 1.3.

### 2.3 What would count as success: the baseline, and the rules fixed in advance - **320 words**

- **The baseline, defended here and nowhere else.** Length-only means the same candidate enumeration, the same phi, the same calibration, the same `max_candidates = 8` cap and the same least-squares fit, applied to molecules pooled at each locus by CE. The only difference between arms is the presence of the two invariant axes. Implemented as the `LengthOnly` path in `analysis/score_runs.py`, and carried in adjacent columns of the same `calls.tsv` row, so no comparison is assembled by hand.
- **Why the baseline is unpeeled, stated rather than assumed.** Peeling requires an axis to peel within; granting the baseline a peel would credit it with the mechanism under test. This is the single most attackable choice in the report and it is answered before any number appears.
- **The rejected comparator.** Benchmarking against a published CE-based tool was declined because it would confound chemistry, panel and reference data with the mechanism, and because those tools cannot be run on these reads at all.
- **Never pool ratios**, with the measured consequence: pooling was tried once and the dead 19:1 cell cancelled the 3:1 gain, making the method read as a wash.
- **The four-way outcome taxonomy**, defined here and produced as a code-level output state in 3.5: correct; unresolved with truth among the enumerated alternatives; unresolved with truth absent; wrong. `truth_in_possibilities` in `calls.tsv` is set from `possibilities.tsv` at scoring time, so the split is machine-readable and not a judgement call.
- **Truth-first figure selection.** Every showcase locus is chosen from the truth columns of `calls.tsv`, never from `assignments.tsv`. Record that an earlier figure set was discarded for exactly this reason, because selecting illustrative cases from the tool's own output guarantees its mistakes get captioned as successes.
- **Success threshold, agreed in advance:** a net gain in correct autosomal minor calls at a fixed skewed ratio that reproduces independently in all six sample pairings.
- Hinge into Product: these rules fixed what had to be built and how it would be judged.

---

## 3. Product - **1,200 words** *(running total: 2,630)*

*What the marker is looking for: the design decisions and rejected alternatives a reader could not recover by reading the code - not a module tour. Source is Appendix A.*

### 3.1 Architecture and the stage contract - **190 words** *(Figure 2, Table 3)*

- Seven stages: `calibrate` offline, then classify, flank SNPs, join, peel, QC, deconvolve, orchestrated by `mixmastr/run.py`, across 3,131 lines in `mixmastr/` and 5,905 across the tree.
- The contract that makes a run inspectable: every stage consumes and emits plain row tuples and writes exactly one TSV, so any stage can be re-run or diffed in isolation and no BAM handle is held open across stages.
- Exit codes are part of the public interface - 0 profiles written, 1 bad input, 2 no data, 3 fewer than two contributors, 4 more than two - and on 3 and 4 the profiles are written empty with the reason in `locus_status.tsv`, so a consumer never distinguishes absent from refused.
- Separation that made the evaluation possible: `analysis/` is not part of the installable package, so the tool cannot see the truth tables at run time.
- Do not enumerate module filenames. Table 3 carries the nine outputs; Figure 2 carries the flow.

### 3.2 Building a molecule: classify, flank SNPs, join - **240 words**

- `classify` remaps each locus's reads to a per-CE reference whose contig names encode length and motif together (`D12S391_CE18_[AGAT]11_[AGAC]6_AGAT`), so the length and structure axes come from one alignment decision rather than two.
- **Include the `patterns.py` anecdote.** Y-reference SNP annotations embedded in contig names (`_+14T>A`, `_+3AAAG>-`, `[38T>C]`) made the motif unparseable and silently cost those loci their structure axis entirely. The defect surfaced only because `axis_report.tsv` showed those loci as single-motif. This is the one story that proves the axis report is a working diagnostic instrument rather than decoration.
- `flank_snps` piles up the genome BAM at panel sites outside the repeat tract from `assets/panels/final_panel_hg38.tsv`. Quote the number that carries the argument - **58 usable in-amplicon sites over the 21 autosomal loci** under `min_maf = 0.05` and `min_minor = 0.05` - not the panel's raw 22,651 rows. The raw figure invites the reader to conclude the code failed; the usable figure is the honest finding.
- `join` keeps a read only when its observed bases pin it to exactly one flank haplotype. Ambiguous reads are dropped and counted rather than fractionally shared, a deliberate depth cost taken for auditability and recorded in `locus_status.tsv`.
- The stage product is `molecules.tsv`: one row per identity (locus, snp_haplotype, structure_class, motif, CE, n_reads), and the last point at which reads are individually visible.

### 3.3 The peel: folding stutter on the block lattice - **300 words** *(Figure 3)*

- Calibration first, because the peel cannot run without it. `mixmastr-calibrate` derives per-locus `sr_minus`, `sr_plus` and their SDs from the nine single-source barcodes, anchoring each observed peak to a known truth allele in `assets/truth/` rather than inferring parentage from peak height. A haploid Y locus gives one clean parent, an autosomal homozygote one, a heterozygote two unless its alleles sit within one repeat, where each stands in the other's stutter. `config/stutter_ratios.tsv` covers 42 loci.
- **The algorithmic core.** `stutter.neighbours()` moves on the block lattice, not the number line: for a compound repeat any single block may gain or lose a unit, so one stutter step has several products weighted by block length. A read whose motif failed to parse falls back to a bare CE step of plus or minus one - which is what the tool did everywhere before the motif was carried through.
- Folding is confined to a matching (flank haplotype, block pattern) branch. This is precisely where the invariance argument of 1.2 becomes an algorithm: a peak survives when no candidate parent shares its branch.
- Acceptance: a small peak must clear the level its parent's calibrated ratio predicts by `stutter_band_sd = 2.0` standard deviations to be retained as a real allele.
- The guard worth stating: a locus with an amplification row but no stutter row is not called at all, because unpeeled stutter reaches the fit looking like a minor allele. `--allow-uncalibrated` exists, defaults off, and its documented failure mode is a homozygote emerging as a heterozygous minor.
- Figure 3 carries the mechanism at a real locus. The text gives rationale and outcome only, and must not restate the depths in the figure.

### 3.4 QC, the mixture ratio, and the dosage fit - **260 words**

- QC settles three things before any genotype is attempted: contributor count, sex from amelogenin windows, and phi. Contributor count is not model-based - allele counts plus Y loci against a flat 10% share floor.
- phi is chosen by declared priority (`ratio_priority = "Y"`, then the informative flank-SNP ratio, then autosomal depth), with `min_y_loci = 5` deciding when the Y estimate is trusted. Across the 1,596 scored rows this resolved to Y for 924, autosomal for 420 and balanced for 252.
- **Flag the fallback here, because section 4.6 turns on it.** The fallback from Y to autosomal depth is the pipeline's single most consequential control-flow branch, and the report will show it is where the tool breaks.
- `deconvolve` takes the top `max_candidates = 8` peeled atoms by depth - two diploid people carry at most four real alleles - and enumerates every way of handing chromosome copies to two contributors, allowing an atom to take a copy from both people as a shared allele.
- One major chromosome copy predicts `phi/2` of locus depth, one minor copy `(1 - phi)/2`; the winning split minimises sum of squared error against observed shares. All three axes and phi enter one fit. An earlier design that read one axis at a time produced artefacts and was abandoned.
- State the asymmetry that returns in 4.4 and 5.3: the flank haplotype branches the peel and is written per allele, but it never votes in the dosage fit, which sees depth alone.

### 3.5 Four output states, determinism and verification - **210 words**

- **Introduce the four-way taxonomy here as a designed output state, not later as a scoring device.** A rival split within `tolerance = 0.0075` leaves the locus unresolved, writing `.` to the profile and its rivals to `possibilities.tsv`. That is what makes "not called" decompose into truth-retained and truth-absent, and it is a property of the code before it is a property of the analysis.
- `LocusFit` solves each locus once and all four call-related outputs read off it, replacing a design in which the same peel and enumeration ran four times per locus and a change had to be made in four places.
- Status is decided on CE alone, so two splits agreeing on length but differing on haplotype or blocks count as the same call, with identity columns left blank. State this conservatism plainly.
- `run_manifest.json` records version, resolved config, every option that changes a call, SHA-256 of six inputs, tool versions and the QC block. Determinism was engineered, not observed: sort keys are stringified so ties break identically every run.
- 150 tests across 17 modules at 79% statement coverage, run on every push by GitHub Actions with ruff, ruff format and `mixmastr --help`, on a runner with **no aligner installed on purpose** so the suite cannot depend on one developer's machine.
- Hinge into Evaluation: a verified tool is a separate question from a tool that beats the baseline.

---

## 4. Evaluation - **1,470 words** *(running total: 4,100)*

*What the marker is looking for: outcomes stated with their rationale, negative results at full strength, and the worst number in the study reported in the body rather than left in an appendix. Rationale and outcome here; interpretation belongs in section 5.*

### 4.1 The benchmark, and a defect found inside it - **220 words** *(Figure 4)*

- `analysis/build_mixtures.py` subsamples with `samtools view -s`, whose read-name hash makes one seed select identical reads from the genome BAM and from all 44 per-locus BAMs, so the two views of a read cannot drift apart without any read list being passed between them.
- 21 mixtures built from three commercial reference samples (ControlDNA007 C, Promega2800M P, NISTC T; all male, three barcodes each) at 1:1, 3:1, 9:1 and 19:1 with reciprocals, each 320,000 mapped primary reads over 42 loci. **19 were scored**; the two at 19:1 with NISTC as major (`C1_T19`, `P1_T19`) produced no ratio, so no call was attempted. `analysis/samples.tsv` and `analysis/mixtures.tsv` hold the sample and locus names, so the builder itself knows neither.
- **The defect:** `read_count` summed `samtools idxstats` column 3, which counts alignment records including secondary and supplementary, then divided a target expressed in reads by it.
- **The consequence, measured not asserted:** Promega2800M carries 96,807 secondary alignments against ControlDNA007's 34,144, so each component was thinned by its own multi-mapping burden. A nominal 3:1 was delivered as 3.39:1 and the 1:1 mixtures as 0.53:0.47.
- **The fix:** `samtools view -c -F 0x904`, mapped primary only. All 21 mixtures were rebuilt and every delivered fraction now lands within 0.0008 of nominal. A regression test now covers the counting path.
- State the epistemic point: the +22 headline survived the correction unchanged, which is evidence the gain tracks the method rather than ratio drift. Note that it was found by a full audit of the analysis scripts, not by a failing test.

### 4.2 Autosomal minor recovery against the length-only baseline - **300 words** *(Table 4, Table 5, Figure 5)*

- The headline, never pooled: at 3:1, n = 126, molecule 73 correct against length-only 51, net **+22**; at 9:1, n = 126, 4 against 2, net **+2**; at 19:1, n = 84, 4 against 5, net **-1**.
- The gain is not carried by one pair of people. It reproduces independently in all six pairings at 3:1: C1_P3 +4, C1_T3 +2, C3_P1 +4, C3_T1 +5, P1_T3 +2, P3_T1 +5.
- It is not a superset of what length alone gets right. The transition matrix (Table 5) gives 30 loci gained - 27 unresolved becoming correct and 3 wrong becoming correct - against 8 given up, 7 correct becoming unresolved and 1 correct becoming wrong, with a further 9 unresolved becoming wrong.
- State the rationale that reading gives: the dominant transition is unresolved to correct, so the axes break ties the length-only fit could not break rather than overturning answers it had already committed to.
- **The complete cost ledger, including its worst row.** The major contributor costs 0 loci at 3:1 and 1 at 9:1 - but **-9 at 19:1**, where the molecule method calls 38 correctly against 47 for length-only. Report it here, in the same table as the gain. An examiner reading Appendix D will find it, and it is fully explained by section 4.6.
- 1:1 is excluded from the headline because major and minor are not identifiable at a balanced ratio (`balanced = 0.05`), and this was fixed as a rule before results were inspected. The 1:1 rows remain in `calls.tsv` and in Appendix D.

### 4.3 The four-way split: what "not called" is hiding - **240 words** *(Figure 6)*

- Minor autosomal outcomes, correct / unresolved-truth-present / unresolved-truth-absent / wrong: **3:1 = 73 / 38 / 4 / 11**; **9:1 = 4 / 83 / 30 / 9**.
- The 9:1 row is the finding of this subsection: in 83 of 126 loci the truth survives inside the enumerated alternatives. At 9:1 the method is not losing the minor; it is failing to pin it.
- That localises the 9:1 failure to phi and to the tolerance inside `deconvolve`, not to the peel or to the axes - a diagnosis that binary called-versus-not-called scoring cannot produce, which is why the taxonomy is a contribution in its own right and not a presentational choice.
- The truth-absent cell is the only one that indicts the peel, and it stays small where the method works: 4 of 126 at 3:1 against 30 of 126 at 9:1.
- Name the loci from the truth-lost grid rather than leaving them to the figure. At 9:1 the truth is lost most often at D18S51 (6 of 6 mixtures), D10S1248 (5), D16S539 (5) and PENTAE (4); at 3:1 the same loci lead with 3, 2, 2 and 3. These are long, high-stutter loci, and D18S51 and PENTAE appear at both ratios.
- Major autosomal for contrast, one clause: 119 / 4 / 0 / 3 at 3:1 and 125 / 1 / 0 / 0 at 9:1. Full composition is Figure A1.

### 4.4 Which axis carries the gain - **230 words** *(Table 6)*

- Stratify autosomal minor calls on `snp_informative`. At 3:1: informative n = 26, molecule 15 against 13, net **+2**; uninformative n = 100, 58 against 38, net **+20**.
- **Extend the claim to every ratio, which the 3:1 stratum alone cannot support.** At 9:1 the informative stratum is n = 24 and net **-2** (0 against 2), while the uninformative stratum is n = 102 and net **+4**. At 19:1 the informative stratum is n = 16 and net 0. The flank-SNP axis did not help at any ratio tested.
- State it without hedging: the repeat block structure axis carries the result. The complementary stratification supports it positively as well as by elimination - at 3:1, `structure_informative = 1` gives n = 119 and net **+17**. Report the `structure_informative = 0` stratum (n = 7, net +5) and its anomaly honestly rather than omitting it, per the action item above.
- **Separate the two explanations rather than conflating them.** (a) The panel is thin at these flanks: 58 usable in-amplicon sites over 21 autosomal loci, and superpopulation MAF selection would take that to 81 sites over 26 loci. (b) Independently, the flank haplotype branches the peel but never enters the dosage fit, so the SNP axis could not have voted regardless of panel density. The second is a fixable architectural gap, not a biological finding. Do not assert one cause.
- Cross-reference `axis_report.tsv` as the pre-registered measure of what each axis had to work with, computed before any call was attempted, so the attribution is not post hoc.

### 4.5 The Y panel, against the baseline and with its caveat - **200 words** *(Table 7)*

- State the caveat before the numbers: at **44.4%** of Y loci the two men carry the same allele, so the call is free and any raw Y accuracy is inflated by construction.
- **Report Y against the baseline, not as raw accuracy - this is the largest effect in the dataset and the free loci are free for the baseline too.** Minor Y: **124 against 81 at 3:1 (net +43)** and **100 against 40 at 9:1 (net +60)**.
- Restricted to loci where the two contributors genuinely differ (n = 70): **70 against 64 at 3:1 (+6)** and **53 against 38 at 9:1 (+15)**. The honest number, and still a clear gain.
- Explain why Y does better rather than only noting it: a Y locus is haploid, so the fit splits depth two ways rather than four, which collapses the enumeration and removes most near-ties.
- Major Y is 126 of 126 for both methods at 3:1 and 9:1, so it discriminates nothing - and it is circular in any case, because phi is estimated off the Y loci. State the circularity rather than claiming the number.
- At 19:1 the differ-subset is 0 of 47 correct, which reproduces the autosomal detection floor on an independent panel.

### 4.6 Where it breaks: the ratio estimator, not the detection floor - **280 words** *(Figure 7, Table 8)*

- **This subsection replaces the vague statement that "neither method works at 5%". Retract, explicitly, the claim that the tool refuses rather than guesses - it is false at 19:1.**
- The outcome at 19:1, autosomal minor: 4 correct, 3 truth-present, 36 truth-absent, **41 wrong of 84 - 49%**. The length-only baseline is wrong at 37 of 84. Below the detection floor the tool returns confident wrong answers. For a forensic-adjacent tool this is a safety property and it belongs in the body.
- **The cause is identifiable from `calls.tsv` and it is the ratio estimator.** phi error is negligible where the Y estimator supplies it - 3:1, all six mixtures Y-sourced, error -0.030 to +0.020. Where the pipeline falls back to autosomal depth, phi collapses toward balanced: all four 19:1 mixtures are autosomal-sourced with phi 0.560 to 0.615 against a truth of 0.950, an error of -0.335 to -0.390.
- **The wrong-call rate tracks the estimator, not the ratio.** At 9:1 the five Y-sourced mixtures produced 3 wrong calls between them across 105 autosomal minor loci; the single mixture that fell back to autosomal depth, `C9_P1` with phi 0.750 against 0.900, produced 6 wrong on its own 21 loci. The same fallback explains the major contributor's -9 at 19:1: the fit is conditioned on a ratio saying the mixture is near-balanced, so it hands the minor alleles it does not have.
- Name the mechanism as a hypothesis with its check: `min_y_loci = 5` gates the Y estimator, and at a 5% minor too few Y loci carry a clean minor peak to clear it. Confirm the clean-Y-locus count against the QC block of `run_manifest.json` before asserting this.
- State the envelope as a boundary: a clear gain at a 25% minor, retained-but-unpinned at 10%, and unsafe at 5%, where the failure is in the ratio estimate rather than in the evidence.

---

## 5. Discussion - **600 words** *(running total: 4,700)*

*What the marker is looking for: the rubric's own questions answered - was the functionality as predicted, if not why, what problems needed solving, could they have been avoided. Analysis only; every number here must already appear in section 4.*

### 5.1 Was the product's functionality as predicted? - **220 words**

- **Predicted and confirmed:** a stutter-invariant axis recovers minor alleles that collide with major stutter. Demonstrated at 3:1, reproducing in all six pairings and costing the major nothing.
- **Predicted wrongly - which axis.** The design treated the flanking SNP haplotype as the discriminating axis and the block structure as support. The stratification reversed that at every ratio. Explain why: heterozygosity at a single site is a weak discriminator between two individuals compared with the combinatorial space of block vectors at a shared length, and the panel was built on global MAF, leaving 58 usable in-amplicon sites. Add the architectural half - the haplotype never votes in the fit - so the axis is untested here rather than refuted.
- **Predicted wrongly - the shape of the failure.** The expectation was that the minor would be peeled away with the stutter. Instead the truth survives to the alternatives at 83 of 126 loci at 9:1, and at 19:1 the tool fails by asserting rather than by omitting. Neither was anticipated.
- **Over-delivered:** the major contributor was expected to cost several loci at every ratio and cost nothing at 3:1 and one locus at 9:1.
- Workarounds tried and rejected on measurement rather than taste: a count likelihood exists on the `likelihood-fit` branch and scored worse on these mixtures; per-allele LUS stutter lost to per-locus calibration.

### 5.2 Failing to pin, then failing unsafely - **190 words**

- Read the 9:1 four-way split as a localisation: the peel delivered the true allele to the fit in 83 of 126 cases and the fit could not discriminate it from a rival split, so the loss is in inference, not in evidence extraction.
- Attribute it to two named components: phi is a point estimate from a max-type estimator biased away from 0.5, and at phi = 0.9 a small error moves predicted minor dosage by more than `tolerance = 0.0075` separates rival splits.
- Then distinguish the 19:1 failure from it, because they are different diseases. At 9:1 the fit is conditioned on a nearly right ratio and cannot choose; at 19:1 it is conditioned on a ratio wrong by 0.35 to 0.39 and chooses confidently. Only the second is a safety problem, and only the second is fixed by gating rather than by better inference.
- **Avoidable problems, named.** The `idxstats` defect would have been caught by asserting delivered ratio against nominal at build time, which the builder now does. The first figure set was rejected because showcase loci were selected from the tool's own output. Both are process failures with process fixes.

### 5.3 Context, and what the method cannot claim - **190 words** *(Table 9)*

- Against continuous probabilistic genotyping: those models compute likelihood ratios from peak heights under a full likelihood; this selects a split by squared error and reports genotypes. It is complementary to probabilistic genotyping, not a replacement, and is not probabilistic genotyping in the SWGDAM sense.
- Against sequence-based MPS typing: isoallele resolution at a shared length is not new. What is added is that the split can be consumed end to end by a per-locus dosage fit, on molecules spanning the whole locus, measured against a like-for-like length-only baseline.
- Draw the implication the negative result licenses: if the value of a long read in mixtures sits mostly inside the repeat, panels for this purpose should be designed for structural discrimination rather than flank capture.
- Position the four-way outcome taxonomy as a reporting contribution independent of this tool - an inconclusive that retains the truth and one that has lost it are different results, and current reporting conflates them.
- Table 9 carries the limitations - least squares not likelihood, no LR, phi as a biased point estimate, ambiguous reads dropped, base quality unused, haplotype does not vote, global-MAF panel, two contributors only, contributor count not model-based, tolerance selected on the evaluation data - each with what it blocks and what would lift it. Disclose the tolerance sweep in the body text, not only in the table.

---

## 6. Conclusions and Further Work - **300 words** *(running total: 5,000)*

*What the marker is looking for: a direct verdict on each numbered aim and a further-work list ordered by what the evaluation localised, not by what would be interesting. No new results.*

### 6.1 Conclusions against the aims - **150 words**

- **Aim 1 met.** A deterministic seven-stage pipeline with SHA-256 provenance over six inputs, nine documented outputs per run, 150 tests at 79% coverage under aligner-free CI.
- **Aim 2 met at 3:1.** 73 correct autosomal minor calls against 51 for the same fit on length alone, reproducing in all six pairings, at no cost to the major; on the Y panel 124 against 81 and, restricted to loci where the two men differ, 70 against 64.
- **Aim 3 met, with the envelope stated as a boundary.** A clear gain at a 25% minor; at 10% the truth is retained at 83 of 126 loci but not pinned; at 5% the ratio estimator fails and the method returns wrong minor genotypes at 49% of loci.
- **Aim 4 met, against expectation.** The repeat block structure axis carries the gain; the flank-SNP axis contributes nothing at any ratio tested.
- The research question is answered yes, for one axis, at one ratio, on three people.

### 6.2 Further work, in the order the evaluation points to - **150 words**

- **First, gate the ratio estimator.** The 19:1 failure is a fallback to an estimator that returns 0.56-0.615 against a truth of 0.95. Refusing a call when phi comes from the autosomal fallback at low minor share would convert 41 wrong calls into refusals, which is the single highest-value change and the cheapest.
- **Second, address pinning.** Marginalise genotypes over an interval in phi, or fit phi jointly with the split, since 83 of 126 minor calls at 9:1 already contain the truth.
- **Third, replace the SSE with a calibrated count likelihood** so near-ties can be ranked and a goodness-of-fit reported. The branch exists and currently loses; it would gain from the phi treatment above.
- **Fourth, let the flank haplotype vote in the fit** and soft-assign ambiguous reads with base-quality weighting, which together are the prerequisite for lowering the panel MAF floor from 58 to 81 usable sites.
- **Fifth, validate outside these three people** - independent donors, a female contributor to test the Y-first estimator's fallback, and a second basecaller - and re-select the tolerance on held-out data.
- **Sixth, extend past two contributors**, which requires a weight-vector estimator rather than a larger enumeration.

---

# Figures

Every figure carries a legend that lets it stand alone, per the rubric.

| Fig | Subsection | Content and legend sketch |
|---|---|---|
| **1** | 1.2 | *The stutter collision and the two stutter-invariant axes.* Three-panel schematic drawn to real allele values from `assets/truth/`: (a) one locus in the length domain, the major's n-1 stutter product and the minor's real allele at a single fragment length; (b) the same reads separated by flank haplotype and block pattern; (c) folding restricted to a matching branch, leaving the minor allele standing. **Legend must state the invariance argument in full** - stutter changes a block count, not the haplotype and not the block pattern, so a stutter product can only fold back into a peak sharing both. |
| **2** | 3.1 | *MixMaSTR pipeline architecture and data flow.* Stage DAG from `calibrate` (offline, dashed) through classify, flank SNPs, join, peel, QC and deconvolve, each edge labelled with the TSV it writes, inputs at the top (genome BAM, 44 per-locus BAMs, panel, locus catalogue), exit codes annotated on the QC branch. Legend names the stage contract: one TSV per stage, no state held across stages. |
| **3** | 3.3 | *The peel at one real locus, before and after.* **D2S1338 in mixture C3_T1.** Major truth 20/23, minor truth 19/19, so the minor's true allele sits exactly at the major's n-1 position. Left: depth by CE from `molecules.tsv`, where 19 is indistinguishable from stutter. Right: the same reads split into the five distinct block structures present at the modal length and peeled within each branch, leaving 19 as a surviving atom. Annotate the calibrated `sr_minus` for D2S1338 and the 2.0 SD band. Legend states that the length-only baseline leaves this locus unresolved while the molecule method calls 19/19, and that **the locus was selected from the truth columns of `calls.tsv`, never from `assignments.tsv`.** |
| **4** | 4.1 | *Delivered against nominal minor fraction, before and after the read-counting correction.* All 21 mixtures, `idxstats`-based counts against `samtools view -c -F 0x904` counts, identity line, with the 3:1 point at 3.39:1 and the 1:1 points at 0.53:0.47 labelled. Legend states the deviation tracked each sample's secondary-alignment burden (96,807 against 34,144) and that all mixtures now land within 0.0008 of nominal. |
| **5** | 4.2 | *Per-pairing consistency of the 3:1 gain.* Paired slope chart, one line per pairing, length-only correct minor autosomal calls to molecule-method correct calls, all six lines rising: C1_P3 +4, C1_T3 +2, C3_P1 +4, C3_T1 +5, P1_T3 +2, P3_T1 +5. Legend states that ratios are never pooled and that n = 21 loci per pairing. |
| **6** | 4.3 | *Four-way outcome for the minor contributor.* Exists as `analysis/figures/out/outcomes_minor.png`; regenerate with counts on every segment. Stacked bars by ratio, autosomal and Y panels adjacent (correct / unresolved with truth among alternatives / unresolved with truth absent / wrong), per-locus truth-lost grid underneath on a sequential ramp, 0-6 mixtures. **Legend must carry the Y caveat** (44.4% of Y loci share the allele) and state that the 19:1 autosomal bar is 41 of 84 wrong. |
| **7** | 4.6 | *The ratio estimator, not the ratio, predicts failure.* Scatter of `phi_called` against `phi_truth` for all 19 scored mixtures, points coloured by `phi_source` (Y / autosomal / balanced) and sized by the mixture's wrong autosomal minor calls, with the identity line. Legend states that every Y-sourced mixture sits within 0.035 of truth while every autosomal-sourced mixture sits 0.15 to 0.39 below it, and that all 41 wrong minor calls at 19:1 and 6 of the 9 at 9:1 come from autosomal-sourced mixtures. **This is the figure that converts the worst result in the study into a diagnosis.** |
| **A1** | Appendix D | *Four-way outcome for the major contributor.* Exists as `analysis/figures/out/outcomes_major.png`. Moved out of the body because the major is near-saturated at 3:1 and 9:1; the body needs only the cost ledger, but the 19:1 composition (38 / 35 / 0 / 11) belongs on record. |

# Tables

| Table | Subsection | Content |
|---|---|---|
| **1** | 2.1 | *Requirements and where each is met.* R1-R9 with statement, implementing module, output file that evidences it, and test module that guards it. Deliberate exclusions listed with reasons. |
| **2** | 2.2 | *Capability matrix: existing tool families against R1-R9.* Rows for CE probabilistic genotyping (STRmix, EuroForMix, LRmix Studio), forensic MPS callers (FDSTools, STRait Razor v3, STRinNGS, toaSTR), long-read STR genotypers (straglr, tandem-genotypes, TRGT, vamos), and MixMaSTR. Discharges the background survey as an engineering artefact at no word cost. |
| **3** | 3.1 | *Run outputs.* The nine files written to `<out>/<mix>/`, the question each answers, and the module that writes it. Note that `possibilities.tsv` carries call status so a settled contributor's rows read as context, and that `run_manifest.json` holds SHA-256 of six inputs. |
| **4** | 4.2 | *Autosomal calls, molecule method against the length-only baseline, by ratio, never pooled.* Minor rows: 3:1 n=126, 73 vs 51, +22; 9:1 n=126, 4 vs 2, +2; 19:1 n=84, 4 vs 5, -1. Per-pairing 3:1 block beneath. **Major cost rows complete: 0 at 3:1, -1 at 9:1, -9 at 19:1.** Legend states why 1:1 is excluded and why ratios are never pooled. |
| **5** | 4.2 | *Transition matrix at 3:1, autosomal minor, n = 126.* Length-only status (rows) against molecule status (columns): correct 43/7/1, unresolved 27/34/9, wrong 3/1/1. 30 gained, 8 given up. |
| **6** | 4.4 | *Axis stratification, autosomal minor.* `snp_informative` at 3:1 (n=26, +2 / n=100, +20), 9:1 (n=24, -2 / n=102, +4) and 19:1 (n=16, 0 / n=68, -1); `structure_informative` at 3:1 (n=119, +17 / n=7, +5) and 9:1. n, molecule correct, length-only correct and net per stratum. |
| **7** | 4.5 | *Y minor calls, all loci against loci where the contributors differ.* 3:1 and 9:1, molecule and length-only, with the four-way composition: all loci 124 vs 81 and 100 vs 40; differ-only (n=70) 70 vs 64 and 53 vs 38. 19:1 differ-only 0 of 47. Sourced from `outcomes_minor.tsv`. |
| **8** | 4.6 | *Mixture ratio estimation and the wrong-call ledger.* One row per scored mixture: `phi_truth`, `phi_called`, `phi_source`, error, wrong autosomal minor calls, wrong major calls. Shows the 19:1 rows at 0.560-0.615 against 0.950 and `C9_P1` at 0.750 against 0.900. |
| **9** | 5.3 | *Known limitations, what each blocks, and what would lift it.* Least-squares inference; no LR; phi as a biased point estimate; ambiguous reads dropped; base quality unused; haplotype does not vote in the fit; global-MAF panel selection; two contributors only; contributor count not model-based; tolerance selected on evaluation data. Carried as a table because table text is excluded from the word count. |

# Appendices

Appendices do not count toward the word limit. The rubric explicitly permits source code as an appended compressed file and explicitly invites negative and failed outcomes.

- **Appendix A - Source code.** The complete `mixmastr` package (3,131 lines) plus `tests/` and `analysis/` (5,905 lines in total), supplied as an appended compressed archive with the repository URL and the exact commit SHA the reported results were produced from. Include a one-page module map at the front so an examiner can navigate without unpacking.
- **Appendix B - Command-line reference and configuration.** Full flag table for `mixmastr` and `mixmastr-calibrate`, the exit-code contract 0-4, and `config/default.toml` reproduced with the rationale for every threshold: `noise 0.10`, `ratio_floor 0.10`, `min_amplification 0.20`, `min_maf 0.05`, `min_minor 0.05`, `min_hap_support 0.01`, `anchor 0.02`, `min_baseq 0`, `min_mapq 0`, `stutter_band_sd 2.0`, `max_candidates 8`, `tolerance 0.0075`, `min_loci_agree 2`, `min_y_loci 5`, `female_cutoff 0.85`, `balanced 0.05`, `ratio_priority "Y"`. Document the packaging limitation - assets and config are not in the wheel, so the tool must be run from a checkout or given explicit paths.
- **Appendix C - Calibration, loci and panel.** `config/stutter_ratios.tsv` (42 loci with `sr_minus`, `sr_plus`, SDs, `n_obs`) and `config/locus_amplification.tsv` in full; the 42 scored loci with chromosome and repeat structure; the flank-SNP panel with its MAF filters and the count of usable in-amplicon sites; `axis_report.tsv` giving motif count and top-motif depth share at the modal CE per locus, as the pre-registered measure of what each axis had to work with.
- **Appendix D - Complete scored results.** Schema and full contents of `analysis/results/calls.tsv` (21 columns, 1,596 rows), plus Figure A1 and the three truth-lost grids in tabular form.
- **Appendix E - Parameter selection and rejected alternatives.** The tolerance sweep in full (0.015 gave 71 correct / 6 wrong / 43 unresolved; 0.0075 gives 82 / 7 / 31; 0.004 buys six more correct while the error rate moves from 8% to 9.3%), the calibration hold-out record, and the two branches that were built and lost: `likelihood-fit` (a count likelihood, ranks worse than the SSE on these mixtures) and `stutter-lus` (per-allele LUS stutter, lost to per-locus). **If the hold-out script cannot be committed and re-run, label the hold-out result as deriving from the superseded four-mixture set.**
- **Appendix F - Reproducibility record.** One complete `run_manifest.json`, `environment.yml`, the GitHub Actions workflow showing the deliberately aligner-free runner, the pytest output for all 150 tests with the 79% coverage report, the mixture manifest with seeds and delivered read counts, and the exact commands to rebuild the 21 mixtures and rescore end to end.

---

## Writing order

Draft section 4 first, from `calls.tsv` directly, because every other section is written to serve it and its numbers must be settled before anything cites them. Then section 3, which is written from memory of decisions and only needs 4 to know which components to foreground. Then 5 and 6, which are interpretation of 4 and cannot be written earlier without inventing a diagnosis. Then 2, once the requirements' real consequences are visible in 3 and 4. Then 1, cut to 750 words against a finished argument rather than a hoped-for one. Write the 450-word Summary last, from the finished body. Build Figure 3 and Figure 7 early - both are load-bearing, and Figure 7 may still change the framing of 4.6.