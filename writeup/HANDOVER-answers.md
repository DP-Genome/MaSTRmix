# Answers to the questions on the writeup handover

Everything below was checked against the repository on 6 August 2026. Each answer is marked:

- **[repo]** verified from files in the repository, reproducible by the command given.
- **[author]** not recorded anywhere in the repository. The author must supply it.
- **[discrepancy]** the repository contradicts a number currently in circulation. Resolve before
  the report is submitted.

---

## 1. Data provenance and chemistry

### 1.1 Kit name and version, and the marker list

**[author]** The kit is named nowhere in the repository. `PowerSeq`, `46GY` and `ForenSeq` return
no match across all tracked files. The prior paper states PowerSeq 46GY (22 autosomal, 23 Y-STR),
but MixMaSTR's own assets neither confirm nor cite it, so the report must take the kit name from the
paper and say so, or the author must confirm it independently.

**[repo] The marker reconciliation.** Four different counts are in play and each has a distinct
cause. Numbers are exact.

| count | value | what it is |
|---|---|---|
| rows in `assets/database/DB.bed` | 46 | locus coordinate rows |
| distinct loci in the catalogue | 44 | `*_Structure_Variant.tsv` files |
| loci with an amplification row | 43 | `config/locus_amplification.tsv` |
| loci with a stutter row | 42 | `config/stutter_ratios.tsv` |
| loci in each truth profile | 45 | `assets/truth/DNA007.tsv` |
| **loci actually scored** | **42** | distinct loci in `analysis/results/calls.tsv` |

The reconciliation, one sentence each:

- **46 to 44.** DB.bed carries three rows for DYS385: `DYS385a` (chrY:18680604-18680700),
  `DYS385b` (chrY:18639700-18639784) and a combined `DYS385` span. The catalogue holds one entry.
  Net effect, two extra bed rows.
- **44 to 43.** DYS385 has a catalogue entry but no amplification row.
- **43 to 42.** PENTAD has an amplification row but **no stutter row**, so it is dropped by the
  uncalibrated rule. Its per-run status line reads `PENTAD uncalibrated no row in the stutter
  table, cannot peel`. It was classified successfully first: `PENTAD classified 10757 reads` in
  C3_T1, so this is a calibration gap and not an amplification failure.
- **45 truth loci to 42 scored.** The truth profiles name `DYS385A`, `DYS385B` and `PENTAD` in
  addition to the 42.

**Exclusions and the rule for each:**

| marker | rule | where |
|---|---|---|
| DYS385 | hard-coded exclusion list. Multicopy, so its two peaks are not two alleles and the two-person model is wrong there | `mixmastr/loci.py:20`, `EXCLUDE = {"DYS385"}`. Status line: `excluded, on the exclude list` |
| PENTAD | no stutter calibration row, so it cannot be peeled | `mixmastr/run.py` drop-uncalibrated path |
| amelogenin | never a scored locus. It is a sex marker read separately from `assets/database/amelogenin.bed` (chrX:11296000-11297500, chrY:6869000-6870500) for the X:Y dosage | `mixmastr/loci.py:16`, `mixmastr/qc.py` |

The 42 scored loci split exactly 21 autosomal and 21 Y.

Reproduce:

    cut -f4 assets/database/DB.bed | sort -u | wc -l
    ls assets/database/loci/*_Structure_Variant.tsv | wc -l
    tail -n+2 config/stutter_ratios.tsv | wc -l
    tail -n+2 analysis/results/calls.tsv | cut -f9 | sort -u | wc -l

### 1.2 Identity and supplier of the three control DNAs

**[author]** The repository holds only short codes and truth genotypes. It records:

- `C` = ControlDNA007, truth file `assets/truth/DNA007.tsv`
- `P` = Promega2800M, truth file `assets/truth/2800M.tsv`
- `T` = NISTC, truth file `assets/truth/NISTC.tsv`

Supplier, catalogue number and lot are recorded nowhere. From the prior paper these are standard
commercial controls, and 2800M is a Promega product, but the report should not assert suppliers the
repository cannot evidence.

**All three are male: [repo], indirectly but firmly.** Every one of the 21 Y loci carries a
genotype in all three truth profiles, and the pipeline's contributor-count logic reports two males
and zero females on every mixture. A female control would produce no Y genotypes.

### 1.3 Were the runs generated for this project or reused?

**[author].** The repository points at an external path, `input_data_drafts/Pluto_Sup5.2_Q10/
Data/Star_SUP_5.2/3_prepped/` (`HANDOVER.md:66-67`), which is outside the repository and carries
the same basecaller string as the prior paper's best model. That is strong circumstantial evidence
of reuse, but the repository contains no statement of provenance and no run identifiers.

This matters for the report and for the viva. If these are the same libraries the prior paper
analysed, the report must say so, and should state which of that paper's figures and tables they
also underpin. Reuse is entirely legitimate and cheap to disclose. Undisclosed reuse is not.

### 1.4 Flowcell chemistry, device, run count, barcoding

**[repo, partial].** The single-source summary table carries exactly nine barcodes: `barcode10`
through `barcode18`, three per sample, matching `analysis/samples.tsv`:

    barcode10, barcode11, barcode12  ->  C (ControlDNA007)
    barcode13, barcode14, barcode15  ->  P (Promega2800M)
    barcode16, barcode17, barcode18  ->  T (NISTC)

**[author]** Flowcell chemistry, sequencing device, number of sequencing runs, and whether the three
barcodes per sample were technical replicates from one library or three separate libraries are all
absent from the repository. The prior paper describes MinION R10.4.1 with a Flongle repeat and
triplicate sequencing, but MixMaSTR's assets do not record which of those produced this data.

The replicate question has a direct bearing on a number in the report. Stutter calibration reports
`n_obs` per locus, up to 15, and the report currently says that counts libraries rather than people.
Whether those nine barcodes are nine libraries or three libraries times three barcodes changes what
the calibration spread means.

### 1.5 Basecaller and quality filter used by this project

**[repo].** The calibration the pipeline ships reads
`assets/single_source/combined_summary_sup5.2.tsv`, and the source path recorded in the project
notes is `Pluto_Sup5.2_Q10/Data/Star_SUP_5.2/`. Both agree on:

- **basecaller model: SUP v5.2**
- **read quality filter: Q10**

Two other tables are kept for comparison and are read by nothing:
`combined_summary_hyp5.0.tsv` and `combined_summary_hyp5.2.tsv`.

**[author]** The exact Dorado version is not recorded. The prior paper used Dorado v1.0.2. The
report should not assert a version the repository cannot show.

This is worth stating plainly in the Methods: the prior paper found HYPv5.0 Q20 best on noise
reduction, but MixMaSTR calibrates and runs on **SUP v5.2 Q10**, the model that paper found
recovered all loci at a 0.4 threshold. If that choice was deliberate, say why.

### 1.6 Read yields and whether 320,000 is achievable

**[repo].** Per pooled sample, all three barcodes merged:

| sample | mapped primary reads | all alignment records |
|---|---|---|
| C ControlDNA007 | 403,586 | 438,971 |
| P Promega2800M | 430,758 | 529,018 |
| T NISTC | 414,323 | 454,020 |

The gap between the two columns is the secondary and supplementary burden that caused the mixture
defect. Promega2800M carries 96,807 extra records against ControlDNA007's 34,144.

**The 320,000 target is achievable at every ratio with margin.** The largest demand is the major
component of a 19:1 mixture, 304,000 reads:

| ratio | major needs | fraction of C | of P | of T |
|---|---|---|---|---|
| 1:1 | 160,000 | 0.396 | 0.371 | 0.386 |
| 3:1 | 240,000 | 0.595 | 0.557 | 0.579 |
| 9:1 | 288,000 | 0.714 | 0.669 | 0.695 |
| 19:1 | 304,000 | 0.753 | 0.706 | 0.734 |

No component ever needs more than 75.3 percent of its pool, so nothing hits the take-all ceiling
and every mixture is a genuine random subsample.

---

## 2. The annotated database

### 2.1 Schema and controlled vocabulary

**[repo].** One file per locus, `assets/database/loci/<LOCUS>_Structure_Variant.tsv`, six columns:

    Locus  Full_Motif  CE  STRUCTURE_TYPE  Annotation  LUS

Example rows, D2S1338:

    D2S1338  [GGAA]10_[GGCA]5   15  Simple  .  10
    D2S1338  [GGAA]10_[GGCA]6   16  Simple  .  10
    D2S1338  [GGAA]12_[GGCA]4   16  Simple  .  12

Note rows two and three: the same CE, 16, reached by two different block vectors. That is the
structure axis doing its work, and it is why the peel keys on the block vector rather than on
length.

**946 catalogue entries across the 44 loci.** Each becomes one contig in the per-locus reference
that `classify` maps to, so the contig name carries both the length and the motif.

- **`Full_Motif`** is the ordered block vector in the repository's own notation, blocks joined by
  underscore, each written `[MOTIF]count`.
- **`CE`** is the conventional repeat number the allele would be reported as.
- **`STRUCTURE_TYPE`** is **not a small controlled vocabulary**. It takes **86 distinct values**
  across the catalogue. The distribution is heavily skewed: `Simple` accounts for 597 of 946
  entries, then `Terminal_AGAT` 41, `TCTG_interruption` 29, `Terminal_TAGA` 27,
  `Terminal_TA_TCTA` 24, `GGAC_interruption` 24, and a long tail in which 40 values occur once.
  Three entries are `Uncategorized`. The naming pattern is `<MOTIF>_interruption`,
  `Terminal_<MOTIF>`, `<MOTIF>_prefix`, plus a few lowercase forms (`tt_tail`, `cctt_interruption`,
  `cctg_interruption`) that suggest the vocabulary grew by hand rather than from a fixed list.
- **`Annotation`** is `.` for 876 of 946 entries. The non-empty values are a mix of the same
  structure-type strings and a few variant notations such as `+7G>A` and `-16G>A`.
- **`LUS`** is the longest uninterrupted stretch.

**Important for the report:** `STRUCTURE_TYPE` is *not* what the peel branches on. The peel branches
on the parsed block vector from `Full_Motif`. `structure_class` in the run output is derived from
the motif, not read from this column. Do not describe the 86 values as the structure axis.

### 2.2 Where the annotation came from

**[author].** The repository contains no provenance for the catalogue: no source URL, no citation,
no generating script. `assets/README.md` documents what reads each file but not where any of it came
from.

**This is the single most important question on the list.** If the block annotations were called
from the same reads later scored, the structure axis is circular and the headline result is
compromised. If they came from a published nomenclature such as STRSeq or Gettings et al. (2016), or
were derived from the reference sequences, there is no circularity.

The prior paper says the MaSTRspy database used "FASTA files containing validated allele sequences
compiled from both NIST and Hoogenboom datasets", which points to an external nomenclature rather
than to these reads. That is the likely answer and it is a good one, but the repository does not
evidence it and the author must confirm it. Until confirmed, the report should not claim the axis is
independent of the data.

### 2.3 Structure classes per locus

**[repo].** Distinct `STRUCTURE_TYPE` values per locus:

| classes | number of loci |
|---|---|
| 1 | 6 |
| 2 | 11 |
| 3 | 10 |
| 4 | 7 |
| 5 | 5 |
| 6 | 2 |
| 7 | 1 |
| 8 | 1 |
| 10 | 1 |

**Six loci have only one class, so the structure axis can carry no information there by
construction:** DYS19, DYS389I, DYS392, DYS439, DYS576, DYS643. All six are Y-STRs.

This is a genuine prediction the report can test and should: at those six loci the molecule method
must equal the length-only baseline, because neither axis separates anything. Note that the axis
count that matters for a given run is the number of classes *observed in that sample*, which the
pipeline writes per locus to `axis_report.tsv`, not the catalogue-wide count above.

### 2.4 Alleles present in the sample but absent from the database

**[repo, partial].** A read can only be assigned a catalogue CE, because `classify` maps to a
reference built from the catalogue and reads the CE off the contig name. An allele absent from the
catalogue therefore cannot be called: its reads map to the nearest available contig or fail to map.

The pipeline does count and report reads it cannot resolve. Ambiguous reads are dropped and counted
in `locus_status.tsv`, and one run reported 2,111 reads dropped as ambiguous over five loci. What
the repository does **not** provide is a check that every truth allele in the three reference
profiles exists in the catalogue.

**Recommended before submission:** verify that all 45 truth alleles per sample appear in the
catalogue. If any is missing, that locus cannot be called correctly for that sample by construction
and the affected cells should be excluded or flagged. This is a short script and it closes an
obvious viva question.

---

## 3. SNP panel

### 3.1 Construction rule

**[repo, partial].** Four panel files ship:

| file | rows | role |
|---|---|---|
| `panels/final_panel_hg38.tsv` | 22,651 | the panel every run reads |
| `panels/merged_panel_hg38.tsv` | 22,651 | the superset the final was cut from |
| `panels/1kgp_panel_hg38.tsv` | 3,376 | 1000 Genomes sites before the in-amplicon filter |
| `panels/y_panel_1kgp_hg38.tsv` | 654 | Y sites, read by nothing |

The final and merged panels have identical row counts, so no cut is visible between them.

Schema, 17 columns:

    locus  chr_hg38  pos_hg38  rsid  ref  alt  dist_to_STR_bp  abs_dist_bp  reachability
    AF_global  MAF_global  exp_het_global  AF_AFR  AF_AMR  AF_EAS  AF_EUR  AF_SAS

Build is hg38. Superpopulation allele frequencies are already present for all five 1000 Genomes
superpopulations.

**[author]** The source file versions for 1000 Genomes and gnomAD, how the two were combined when
they disagree, and whether biallelic-only or indel-exclusion filters were applied are recorded
nowhere. No panel-building script is in the repository. This is the same class of gap as the
catalogue provenance and should be documented or the script committed.

### 3.2 Window definition

**[repo].** Two different things are involved and they should not be conflated.

**What the code does at runtime** (`mixmastr/stages/flank_snps.py:50-95`): a site is kept as a flank
if it is **outside the repeat span** taken from `DB.bed`, using `span[0] < pos <= span[1]` to mean
inside. The comment records that the boundary was deliberate: a SNP at `pos == start` sits one base
to the left of the repeat and is a flank, and an earlier `<=` counted it as inside and dropped it.
The code applies **no reachability filter at all** and no distance ceiling. Any panel row outside
the repeat, above the MAF floor, on a locus present in the bed, is loaded.

**What the panel file distinguishes** is a separate `reachability` column with five values:

| value | rows |
|---|---|
| `flank_2kb` | 16,740 |
| `extended_amplicon` | 3,818 |
| `current_amplicon` | 1,686 |
| `longer_amplicon_future` | 348 |
| `extend_reference` | 59 |

So "in-amplicon" in the report means `reachability == current_amplicon`, a property annotated in
the panel file, **not** something the runtime code enforces. Any figure or count restricted to
in-amplicon sites is applying a filter the pipeline itself does not apply. The report must state
which of the two it means wherever it gives a panel count.

### 3.3 Final counts

**[repo].** Applying the code's actual filter (outside repeat, `MAF_global >= 0.05`, locus in the
bed, deduplicated by position):

- **356 sites over 35 loci.**

Restricted further to `current_amplicon`:

- **33 sites over 15 loci**, distributed:

| locus | sites | locus | sites |
|---|---|---|---|
| D7S820 | 5 | D5S818 | 2 |
| vWA | 5 | TPOX | 2 |
| D2S441 | 4 | DYS389I | 1 |
| D10S1248 | 2 | DYS391 | 1 |
| D13S317 | 2 | DYS437 | 1 |
| D16S539 | 2 | PentaD | 1 |
| D1S1656 | 2 | PentaE | 1 |
| D2S1338 | 2 | | |

Note the panel spells vWA, PentaD and PentaE differently from the scored loci (VWA, PENTAD,
PENTAE). Case is folded on comparison, so this does not break anything, but it will trip a naive
join.

### 3.4 The 58 sites over 21 loci and 81 over 26 claim

**[discrepancy]. Neither number reproduces from the shipped panel under any obvious rule.**

Tested combinations, all applying the outside-repeat and dedup rules:

| reachability | MAF floor | source | sites | loci |
|---|---|---|---|---|
| current_amplicon | 0.05 | global | 33 | 15 |
| current_amplicon | 0.05 | superpop max | 48 | 20 |
| current_amplicon | 0.01 | global | 64 | 23 |
| current_amplicon | 0.01 | superpop max | 82 | 25 |
| current + extended | 0.05 | global | 60 | 22 |
| current + extended | 0.05 | superpop max | 90 | 34 |

The closest to the claimed 81 over 26 is superpopulation MAF at a **0.01** floor giving 82 over 25,
which is suggestive but not a match, and it uses a floor five times lower than the shipped
`min_maf = 0.05`.

**Recommendation.** Either recompute both numbers under a stated rule and use the new values, or
remove the claim. It currently appears in the limitations as a quantified statement about what
superpopulation MAF selection would buy, and it cannot be reproduced. This is exactly the kind of
number an examiner may ask to see derived.

The honest replacement, computed above and reproducible: at the shipped `min_maf = 0.05`,
switching from global to superpopulation maximum MAF raises in-amplicon coverage from **33 sites
over 15 loci to 48 sites over 20 loci**.

### 3.5 How many sites were ever actually informative

**[repo]. This is the number that matters for section 4.4, and it is very small.**

Across all 21 runs, `informative_snps.tsv` contains:

- **10 distinct sites**
- **over 5 loci: D13S317, D16S539, D5S818, D7S820, VWA**

So of the 33 in-amplicon panel sites above the MAF floor, **10 were ever informative in any mixture,
and 23 never were**. Of the 21 autosomal loci scored, the flanking SNP axis contributed a usable
haplotype at **five**.

That is a far stronger and more concrete way to state the section 4.4 finding than the current
phrasing. The axis is not merely weak, it is essentially absent: it was live at five loci out of 21,
in a panel of 22,651 catalogued sites.

Reproduce:

    cat output/runs/*/informative_snps.tsv | grep -v '^locus' | cut -f3 | sort -u | wc -l
    cat output/runs/*/informative_snps.tsv | grep -v '^locus' | cut -f1 | sort -u

---

## 4. Mixtures

### 4.1 Seed

**[repo].** **One seed, 42, for every mixture.** It is a single argparse default,
`--seed`, `analysis/build_mixtures.py:236`, passed unchanged to `mix()` and then to every
`samtools view -s` call for both the genome alignment and all 44 per-locus alignments.

The subsample argument is constructed as `f"{seed}.{int(fraction * 1e6):06d}"`, so the integer part
is the seed and the fractional part is the sampling rate. Because samtools hashes the read name, one
seed selects the same reads from every view of the same sample, which is what keeps the genome and
per-locus alignments consistent.

**A consequence worth stating in the report:** because the seed is shared across mixtures, the same
sample at the same fraction contributes an identical read set to different mixtures. C contributes
exactly 159,615 reads to both C1_P1 and C1_T1, and exactly 303,779 to both C19_P1 and C19_T1. The
six pairings at a given ratio are therefore not fully independent draws. This does not invalidate
the per-pairing consistency result, but it should be disclosed rather than discovered.

### 4.2 Delivered ratios, all 21 mixtures

**[repo].** Measured by counting mapped primary records per read group after the fix. Full table in
`writeup/figures/out/delivered_ratios.tsv`.

| mixture | nominal minor | delivered minor | error |
|---|---|---|---|
| C19_P1 | 0.0500 | 0.050029 | +0.000029 |
| C19_T1 | 0.0500 | 0.050192 | +0.000192 |
| C1_P19 | 0.0500 | 0.050243 | +0.000243 |
| C1_T19 | 0.0500 | 0.050241 | +0.000241 |
| P19_T1 | 0.0500 | 0.050181 | +0.000181 |
| P1_T19 | 0.0500 | 0.050015 | +0.000015 |
| C1_P9 | 0.1000 | 0.099985 | -0.000015 |
| C1_T9 | 0.1000 | 0.099942 | -0.000058 |
| C9_P1 | 0.1000 | 0.099966 | -0.000034 |
| C9_T1 | 0.1000 | 0.099741 | -0.000259 |
| P1_T9 | 0.1000 | 0.099849 | -0.000151 |
| P9_T1 | 0.1000 | 0.099667 | -0.000333 |
| C1_P3 | 0.2500 | 0.249486 | -0.000514 |
| C1_T3 | 0.2500 | 0.249774 | -0.000226 |
| C3_P1 | 0.2500 | 0.249916 | -0.000084 |
| C3_T1 | 0.2500 | 0.249568 | -0.000432 |
| P1_T3 | 0.2500 | 0.250051 | +0.000051 |
| P3_T1 | 0.2500 | 0.249416 | -0.000584 |
| C1_P1 | 0.5000 | 0.499218 | -0.000782 |
| C1_T1 | 0.5000 | 0.499875 | -0.000125 |
| P1_T1 | 0.5000 | 0.499343 | -0.000657 |

Worst absolute error 0.000782. Every mixture holds 319,310 to 320,025 mapped primary reads against
the 320,000 target; the residual is the granularity of name-hash subsampling, not bias.

### 4.3 Wet lab, and how the components were combined

**[repo]. No wet-lab mixture was ever prepared.** Every mixture is produced in silico by
`analysis/build_mixtures.py` from already-sequenced single-source material.

The method is **subsample then merge, with no re-mapping**. In detail: the three barcodes per sample
are merged once into a pooled genome alignment and one pooled alignment per locus, each tagged with
a read group naming the sample (`samtools addreplacerg`), and cached. Mixing then runs
`samtools view -s` on each pooled alignment at the required fraction and `samtools merge` on the
results. Alignments are inherited from the single-source run; nothing is re-aligned at mixture
build time.

Two consequences the report should state:

- The mixture inherits the single-source alignment exactly, so any mapping artefact in the
  single-source data is present unchanged.
- The read group tag makes each mixture decomposable after the fact, which is what allowed the
  delivered ratios above to be measured rather than assumed. The pipeline itself never reads the
  read group, so it cannot cheat on it.

---

## 5. Figures

### 5.1 Is there a per-locus SNP or MAF panel figure?

**[repo]. No.** Nothing in `writeup/figures/` draws the SNP panel. The word "panel" appears in
several scripts but always meaning the autosomal or Y locus panel, not the SNP set.

A new script would draw from either of two files:

**For panel design**, `assets/panels/final_panel_hg38.tsv`, columns as listed in 3.1. The relevant
ones are `locus`, `pos_hg38`, `dist_to_STR_bp`, `reachability`, `MAF_global` and the five `AF_*`
superpopulation columns. Any figure must state which reachability class it restricts to, since the
runtime code applies none.

**For what was actually informative**, `output/runs/<mix>/informative_snps.tsv`, six columns:

    locus  index  pos  rsid  ref  alt

Given the finding in 3.5, the more useful figure is the second: 10 sites over 5 loci, against 33
in-amplicon candidates over 15 loci and 21 autosomal loci scored. A simple per-locus bar of
candidate sites against informative sites would make the section 4.4 argument visually in one panel.

### 5.2 Is a validated sequential ramp available?

**[repo]. Yes**, `SEQUENTIAL` in `writeup/figures/palette.py`, a seven-step blue ramp whose first
step is the page surface so a zero cell reads as blank. It is already used for the truth-lost grid
in Figure 6.

Validation over the six non-white steps, OKLab distance times 100, protanopia and deuteranopia
simulated with Machado-Oliveira-Fernandes 2009 at severity 1.0:

| measure | value |
|---|---|
| worst all-pairs, simulated | **7.0** |
| worst all-pairs, unsimulated | 7.8 |
| worst adjacent, simulated | 7.0 |
| lightness, step 1 to 6 | 0.929, 0.858, 0.764, 0.671, 0.575, 0.433 |

**Read this honestly.** A separation of 7.0 sits in the 6 to 8 warning band, not the 8-plus target.
For a sequential ramp that is expected and acceptable, because adjacent steps of a magnitude scale
are *meant* to be similar and the reader decodes order from lightness, which is strictly monotone
across all six steps. The condition attached to the warning band is that colour must not carry the
meaning alone, and it does not: every cell in the truth-lost grid prints its own count.

If a future figure uses the ramp **without** printed values, either widen the step spacing or add
labels. Do not use this ramp for categorical identity; use `CATEGORICAL`, which clears all-pairs at
9.2 simulated and 24.0 unsimulated.

---

## Summary of what the author must supply

Nine items cannot be answered from the repository and three numbers in circulation are wrong.

**Author knowledge required:**

1. Kit name and version, confirmed independently of the prior paper.
2. Supplier, catalogue number and lot for the three control DNAs.
3. Whether these runs were generated for this project or reused from Alsuwaidi et al. (2026), and if
   reused, which figures and tables in that paper they also underpin.
4. Flowcell chemistry and sequencing device.
5. Number of sequencing runs.
6. Whether the three barcodes per sample are technical replicates from one library or separate
   libraries.
7. Exact Dorado version.
8. **Provenance of the structure annotation in the locus catalogue.** The circularity question. Most
   important item on this list.
9. Source file versions and combination rule for the SNP panel, or the panel-building script.

**Numbers to correct or drop:**

10. The panel claim of 58 in-amplicon sites over 21 loci, and 81 over 26 under superpopulation MAF.
    Neither reproduces. Computed replacements: 33 over 15, rising to 48 over 20.
11. Any description of `STRUCTURE_TYPE` as the structure axis. The peel branches on the parsed block
    vector, not on that column, which holds 86 loosely controlled values.
12. Any statement that treats the six mixtures at a ratio as independent draws. One seed is shared,
    so identical read sets recur across mixtures.

**Checks worth running before submission:**

13. Confirm every truth allele appears in the locus catalogue.
14. Test the prediction that the six single-class loci (DYS19, DYS389I, DYS392, DYS439, DYS576,
    DYS643) show no molecule-method gain, since neither axis separates anything there.
