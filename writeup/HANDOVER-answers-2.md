# Answers, second round

Checked against the repository on 6 August 2026. Tags as before: **[repo]** verified and
reproducible, **[author]** not recorded anywhere, **[finding]** something the audit turned up that
changes what the report can claim.

**Read section 4 first.** It contains a result that invalidates a claim the report currently makes.

---

## 1. Is Full_Motif parsed into a canonical form?

**[repo]. Parsed, not string-compared.** `mixmastr/motif.py:23-52`, `parse()` returns a list of
`(unit, count)` blocks. Three notations are handled because the catalogue uses all three:
`[AGAT]11` bracketed with a trailing count, `AGAT[11]` run together, a bare `AGAT` meaning one
copy, and an empty `[]` spacer that carries no block. The string is split on underscore first,
because `TAGA_CAGA_TAGA` is three one-copy blocks and running them together would read as one
twelve-base unit.

Two derived keys come from one parse:

- **`motif.structure_class(blocks)`**, `motif.py:55-58`. The block pattern with counts dropped,
  written `<UNIT>n` per block joined by underscore. This branches the peel.
- **`motif.allele(blocks)`**, `motif.py:61-63`. A canonical `[UNIT]count` string. This is the atom
  identity, so two spellings of one allele collapse to one atom.

Equivalent structures in different notation do resolve to the same canonical form. Verified:

| entry A | entry B | canonical |
|---|---|---|
| `[TAGA]11_[CAGA]4` | `TAGA[11]_CAGA[4]` | `[TAGA]11_[CAGA]4` |
| `[AGAT]11_[AGAC]6_AGAT` | `[AGAT]11_[AGAC]6_[AGAT]1` | `[AGAT]11_[AGAC]6_[AGAT]1` |
| `[ATCT]7` | `[]_[ATCT]7` | `[ATCT]7` |

All three pairs compare equal after parsing and unequal as raw strings.

Reproduce:

    python -c "from mixmastr import motif; \
      print(motif.allele(motif.parse('[TAGA]11_[CAGA]4')) == motif.allele(motif.parse('TAGA[11]_CAGA[4]')))"

## 2. The exact structure_class for the three D2S1338 rows

**[repo].** All three resolve to the **same** class:

| Full_Motif | blocks | `structure_class` | canonical allele |
|---|---|---|---|
| `[GGAA]10_[GGCA]5` | GGAA×10, GGCA×5 | **`GGAAn_GGCAn`** | `[GGAA]10_[GGCA]5` |
| `[GGAA]10_[GGCA]6` | GGAA×10, GGCA×6 | **`GGAAn_GGCAn`** | `[GGAA]10_[GGCA]6` |
| `[GGAA]12_[GGCA]4` | GGAA×12, GGCA×4 | **`GGAAn_GGCAn`** | `[GGAA]12_[GGCA]4` |

Rows two and three share a CE of 16 but are different atoms, which is exactly the discrimination
the method depends on.

**Naming the axis correctly in the report.** There are three distinct things and the report must
not confuse them:

1. **`STRUCTURE_TYPE`** in the catalogue file. 86 loosely controlled values such as `Simple`,
   `TCTG_interruption`. **Read by nothing in the pipeline.** Do not call this the structure axis.
2. **`structure_class`** written to `molecules.tsv` and `peeled.tsv`. Derived at runtime by
   `motif.structure_class()` from the motif in the contig name, which `patterns.py:11-12` strips
   out of the contig with `PREFIX` and `ANNOTATION` regexes. **This branches the peel.**
3. **The block vector**, `tuple(blocks)`, paired with CE as the atom key in `stutter.py:115`.

The derivation chain: contig name → `patterns.py` strips locus, CE and any Y SNP annotation →
`motif.parse()` → `motif.structure_class()`. Nothing consults the catalogue's `STRUCTURE_TYPE`
column at any point.

## 3. Observed structure classes per locus, against the catalogue

**[repo].** Observed counts taken from `structure_class` in `molecules.tsv` across all 21 runs,
excluding the unparsed marker `?`. Min, max and median over runs.

The observed count is systematically **lower** than the catalogue-wide count, because a sample only
shows the classes its two contributors carry.

| locus | min | max | median | | locus | min | max | median |
|---|---|---|---|---|---|---|---|---|
| CSF1PO | 2 | 4 | 3 | | DYS389II | 3 | 4 | 4 |
| D10S1248 | 1 | 2 | 2 | | DYS390 | 3 | 3 | 3 |
| D12S391 | 3 | 4 | 3 | | DYS391 | 1 | 1 | 1 |
| D13S317 | 3 | 4 | 4 | | DYS392 | 1 | 1 | 1 |
| D16S539 | 3 | 3 | 3 | | DYS393 | 1 | 2 | 1 |
| D18S51 | 4 | 5 | 5 | | DYS437 | 1 | 2 | 2 |
| D19S433 | 6 | 7 | 6 | | DYS438 | 2 | 4 | 2 |
| D1S1656 | 5 | 7 | 6 | | DYS439 | 1 | 1 | 1 |
| D21S11 | 4 | 7 | 6 | | DYS448 | 3 | 3 | 3 |
| D22S1045 | 1 | 1 | 1 | | DYS456 | 2 | 2 | 2 |
| D2S1338 | 4 | 5 | 5 | | DYS458 | 4 | 6 | 5 |
| D2S441 | 3 | 4 | 3 | | DYS481 | 2 | 3 | 3 |
| D3S1358 | 5 | 5 | 5 | | DYS533 | 2 | 2 | 2 |
| D5S818 | 1 | 2 | 2 | | DYS549 | 3 | 3 | 3 |
| D7S820 | 2 | 3 | 2 | | DYS570 | 3 | 3 | 3 |
| D8S1179 | 4 | 4 | 4 | | DYS576 | 1 | 1 | 1 |
| DYS19 | 1 | 1 | 1 | | DYS635 | 2 | 3 | 2 |
| DYS389I | 1 | 1 | 1 | | DYS643 | 1 | 1 | 1 |
| FGA | 9 | 11 | 11 | | PENTAD | 2 | 2 | 2 |
| PENTAE | 5 | 6 | 6 | | TH01 | 3 | 3 | 3 |
| TPOX | 1 | 2 | 2 | | VWA | 4 | 5 | 4 |
| YGATAH4 | 3 | 3 | 3 | | | | | |

**The set of loci where the axis is dead in practice is larger than the catalogue suggests.**
Catalogue-wide, six loci have one class. Observed, ten loci hit one class in at least one run:
the six plus D10S1248, D5S818, DYS393, DYS437, TPOX, D22S1045. D22S1045 and the original six show
one class in **every** run.

`axis_report.tsv` is the pipeline's own per-run record of this, with columns `motifs_at_modal_ce`,
`top_motif_share`, `motifs_total` and `structure_types_total`.

---

## 4. The single-class check. **[finding] The prediction fails.**

The report's falsifiability argument says: where neither axis carries information, the molecule
method must equal the length-only baseline. That prediction was tested and **it does not hold**.

### 4.1 The six catalogue single-class loci

228 scored rows across DYS19, DYS389I, DYS392, DYS439, DYS576, DYS643. Every one has exactly one
observed structure class and **zero** informative flank haplotypes.

**The two arms differ at 43 of 228 rows.**

The differences are not noise and they are not symmetric. Counting the 43: 30 are the molecule
method winning (`unresolved` or `wrong` becoming `correct`), 13 are it losing. Examples:

| mixture | locus | contributor | ratio | length only | molecule |
|---|---|---|---|---|---|
| C1_P3 | DYS392 | minor | 3:1 | wrong | **correct** |
| C1_P3 | DYS439 | minor | 3:1 | wrong | **correct** |
| C3_T1 | DYS576 | minor | 3:1 | unresolved | **correct** |
| C9_P1 | DYS19 | minor | 9:1 | correct | **wrong** |
| C1_P19 | DYS576 | minor | 19:1 | correct | **wrong** |

### 4.2 Generalised to every no-information row

Taking every scored row where the observed structure classes are ≤1 **and** the observed flank
haplotypes are ≤1, so neither axis can separate anything:

- **354 such rows.**
- **The arms differ at 72 of them.**

### 4.3 What this means, and how much of the headline it accounts for

There is only one thing left that can differ between the arms at those rows: **the peel**. The
length-only baseline pools by CE and is handed back unpeeled, so at a locus with no axis
information the molecule arm is still stutter-peeled and the baseline is not.

Quantified on the ratios the report uses:

| ratio | subset | n | molecule | length only | net |
|---|---|---|---|---|---|
| 3:1 autosomal minor | axis informative | 120 | 69 | 51 | +18 |
| 3:1 autosomal minor | **no axis information** | 6 | 4 | 0 | **+4** |
| 9:1 autosomal minor | axis informative | 117 | 3 | 2 | +1 |
| 9:1 autosomal minor | **no axis information** | 9 | 1 | 0 | **+1** |

Over all scored rows at 3:1 and 9:1, both contributors, both panels:

| subset | n | molecule | length only | net |
|---|---|---|---|---|
| axis informative | 786 | 595 | 507 | +88 |
| **no axis information** | 222 | 202 | 164 | **+38** |

**So 4 of the headline +22 at 3:1, and 38 of the +126 total gain, come from rows where neither
axis carried any information at all.** That portion is attributable to the peel alone. The
remainder is confounded, because the baseline lacks the axes and the peel together and the two
cannot be separated in the present design.

### 4.4 What the report must do

1. **Retract the falsifiability claim as currently worded.** It is presented as a prediction the
   work went on to confirm. It was tested here and it failed.
2. **Run the CE-peeled third arm.** This was previously listed as a should-do. It is now a
   must-do: it is the only way to state what the axes contribute. The change is confined to
   `analysis/score_runs.py`, adding a class beside `LengthOnly` that pools by CE and runs the
   existing peel, since `stutter.py:28` and `stutter.py:115` already handle bare-CE keys.
3. **Report the stratification honestly either way.** The finding is not fatal. A stutter peel that
   works on CE alone is still a contribution, and the axis stratification in the previous answers
   document already showed the SNP axis contributing almost nothing. The defensible claim after the
   third arm is run may be "the peel carries most of the gain and the block structure axis adds to
   it", which is a different paper from the one currently written but an equally publishable one.

---

## 5. Do all truth alleles appear in the catalogue?

**[repo]. Yes, for every scored locus.** 3 samples × 45 loci checked. Twelve truth alleles have no
catalogue entry, and all twelve are the same two markers:

| sample | locus | alleles |
|---|---|---|
| DNA007 | DYS385A / DYS385B | 11, 14 |
| 2800M | DYS385A / DYS385B | 13, 16 |
| NISTC | DYS385A / DYS385B | 13, 15 |

DYS385 is on the hard exclusion list at `loci.py:20` as multicopy, and the catalogue holds a single
combined `DYS385` entry rather than A and B. Neither is scored, so **no scored cell is affected**.

The 42 scored loci have every truth allele present in the catalogue. This closes the concern raised
in the previous answers document.

## 6. Truth granularity

**[repo]. Length only.** Each truth file is three columns: locus, allele 1, allele 2, integers or
decimals such as `15.2`. No sequence, no block structure.

    CSF1PO    11    12
    D10S1248  12    15

**Consequence the report must state explicitly: structure correctness is never scored, only CE.**
The block structure axis is used to separate contributors during inference, and the profile writes
the block counts each allele was called from, but nothing checks those block counts against a
sequence-level truth. A call is correct when its CE pair matches. This is a limitation of the
available truth data, not of the method, and it should be named in the limitations rather than
discovered.

---

## 7. The 10 ever-informative SNP sites

**[repo].** All ten are `current_amplicon`. `dist` is signed distance to the repeat in bp,
negative meaning upstream.

| locus | position | rsid | dist | MAF | pairs separated |
|---|---|---|---|---|---|
| vWA | 5,983,970 | . | -41 | 0.110 | C:P, C:T |
| vWA | 5,984,116 | . | +105 | 0.110 | C:P, C:T |
| vWA | 5,984,121 | . | +110 | 0.110 | C:P, C:T |
| vWA | 5,984,134 | . | +123 | 0.110 | C:P, C:T |
| D13S317 | 82,148,069 | . | +22 | 0.410 | C:P, C:T, P:T |
| D7S820 | 84,160,161 | . | -91 | 0.080 | C:T, P:T |
| D7S820 | 84,160,204 | rs7789995 | -48 | 0.088 | C:P, C:T, P:T |
| D7S820 | 84,160,286 | . | +34 | 0.140 | C:P, C:T |
| D16S539 | 86,352,761 | . | +37 | 0.260 | C:P, C:T, P:T |
| D5S818 | 123,775,612 | rs25768 | +34 | 0.208 | C:P, P:T |

Only two of the ten carry an rsid. Three sites separated all three contributor pairs; the rest
separated two.

### Per-locus table, the input for Fig. H

Candidate means outside the repeat and above the 0.05 global MAF floor, deduplicated by position,
which is exactly what the runtime loader keeps. In-amplicon further restricts to
`reachability == current_amplicon`. Informative means it appeared in `informative_snps.tsv` in at
least one run.

| locus | candidate | in-amplicon | informative |
|---|---|---|---|
| CSF1PO | 12 | 0 | 0 |
| D10S1248 | 16 | 2 | 0 |
| D12S391 | 23 | 0 | 0 |
| D13S317 | 7 | 2 | 1 |
| D16S539 | 26 | 2 | 1 |
| D18S51 | 7 | 0 | 0 |
| D19S433 | 9 | 0 | 0 |
| D1S1656 | 22 | 2 | 0 |
| D21S11 | 9 | 0 | 0 |
| D22S1045 | 10 | 0 | 0 |
| D2S1338 | 11 | 2 | 0 |
| D2S441 | 36 | 4 | 0 |
| D3S1358 | 2 | 0 | 0 |
| D5S818 | 8 | 2 | 1 |
| D7S820 | 14 | 5 | 3 |
| D8S1179 | 17 | 0 | 0 |
| FGA | 4 | 0 | 0 |
| PENTAE | 21 | 1 | 0 |
| TH01 | 13 | 0 | 0 |
| TPOX | 26 | 2 | 0 |
| VWA | 30 | 5 | 4 |
| **TOTAL** | **323** | **29** | **10** |

Note: the in-amplicon total here is 29 over the 21 autosomal scored loci, against the 33 over 15
loci quoted in the previous answers document. The difference is four sites on Y loci and PentaD,
which the earlier count included. Use 29 when speaking about the autosomal panel and 33 when
speaking about the whole panel, and say which.

**Eleven of the 21 autosomal loci have no in-amplicon candidate at all.** The axis was structurally
unavailable at more than half the panel before any read was looked at.

## 8. The 19 in-amplicon sites that were never informative

**[repo, partial].** Of 29 autosomal in-amplicon candidates, 10 were ever informative and 19 never
were.

The repository cannot cleanly separate the two failure modes you asked about. `informative_snps.tsv`
records only the sites that passed, and no run output enumerates the candidates that were loaded
and then rejected, or says why. The counted-and-reported quantity is reads dropped as ambiguous,
which is a different thing.

What can be said from the per-locus table: the 19 sit at D10S1248 (2), D1S1656 (2), D2S1338 (2),
D2S441 (4), PENTAE (1), TPOX (2), D7S820 (2), D16S539 (1), D5S818 (1), VWA (1), D13S317 (1). Since
these loci did produce molecules in every run, coverage is unlikely to be the explanation for most
of them, which points at the second failure mode: covered but not segregating between the two
contributors in that pair.

**To answer this properly**, `flank_snps.py` would need to emit a per-site record of loaded
candidates with coverage and observed base counts. That is a small change and it would let the
report distinguish "the panel site was never sequenced" from "the two donors happened to share that
base", which are different arguments. The second is a sample-size problem that more donors would
fix; the first is a panel design problem that they would not.

## 9. gnomAD

**[repo]. No trace of gnomAD anywhere.** No column names it, no file in `assets/` mentions it, and
the five allele-frequency columns are the 1000 Genomes superpopulations `AF_AFR`, `AF_AMR`,
`AF_EAS`, `AF_EUR`, `AF_SAS`. `AF_global` and `MAF_global` carry no source annotation, and
`assets/panels/1kgp_panel_hg38.tsv` is named for 1000 Genomes.

**On the evidence in the repository, the shipped panel is 1000 Genomes only and gnomAD contributed
nothing.** If the report says otherwise it is asserting something the assets do not support. Either
correct the claim or produce the panel-building script.

## 10. The flank SNP loading rules, with line numbers

**[repo].** All in `mixmastr/stages/flank_snps.py`, function `load_flank_snps`, lines 50 to 95.

| rule | line | code |
|---|---|---|
| MAF floor | **77** | `maf_ok = float(f[maf_at]) >= config.min_maf` |
| floor value | `config/default.toml:9` | `min_maf = 0.05` |
| floor bounds | `mixmastr/config.py:19` | `"min_maf": (0.0, 0.5)` |
| distance rule | **76** | `in_str = span and span[0] < int(pos) <= span[1]` |
| dedup | **78** | `(chrom, pos) in seen`, with `seen.add((chrom, pos))` at 79 |
| locus exclusion | **78** | `loci.is_excluded(locus)` |
| missing span | **70-72** | locus absent from `DB.bed` is skipped and reported |

The distance rule is a **span test, not a distance threshold**. There is no maximum distance from
the repeat: a site 2 kb away passes if it is above the MAF floor and its locus is in the bed. The
comment at lines 74-75 records that the boundary was deliberate, since a SNP at `pos == start` sits
one base left of the repeat and an earlier `<=` wrongly counted it as inside.

**No reachability filter is applied at runtime.** Any restriction to in-amplicon sites is an
analysis choice made outside the pipeline.

## 11. Per-locus depth in the pooled single-source samples

**[repo].** Mapped primary reads per locus in each pooled sample, three barcodes merged. This is
the depth the mixtures were subsampled from. Totals: C 758,848; P 782,896; T 767,324.

| locus | C | P | T | | locus | C | P | T |
|---|---|---|---|---|---|---|---|---|
| CSF1PO | 6,826 | 7,520 | 6,756 | | DYS437 | 5,022 | 4,896 | 5,698 |
| D10S1248 | 3,492 | 4,368 | 4,066 | | DYS438 | 1,208 | 1,266 | 1,200 |
| D12S391 | 1,602 | 2,694 | 2,026 | | DYS439 | 1,924 | 3,194 | 1,516 |
| D13S317 | 21,656 | 17,890 | 20,188 | | DYS448 | 22,156 | 19,770 | 25,518 |
| D16S539 | 18,038 | 21,296 | 19,512 | | DYS456 | 1,540 | 2,162 | 1,746 |
| D18S51 | 11,012 | 14,386 | 12,782 | | DYS458 | 6,826 | 6,518 | 7,510 |
| D19S433 | 30,722 | 25,854 | 31,234 | | DYS481 | 1,952 | 2,272 | 3,072 |
| D1S1656 | 4,158 | 3,994 | 3,414 | | DYS533 | 46,372 | 39,814 | 34,912 |
| D21S11 | 19,576 | 19,488 | 19,886 | | DYS549 | 18,904 | 17,000 | 18,604 |
| D22S1045 | 984 | 1,744 | 1,142 | | DYS570 | 2,606 | 3,464 | 5,226 |
| D2S1338 | 48,112 | 54,450 | 36,018 | | DYS576 | 5,614 | 5,202 | 3,728 |
| D2S441 | 4,024 | 3,274 | 2,524 | | DYS635 | 3,900 | 3,094 | 3,192 |
| D3S1358 | 22,732 | 26,810 | 26,288 | | DYS643 | 13,250 | 10,860 | 19,818 |
| D5S818 | 11,890 | 13,606 | 11,538 | | FGA | 23,164 | 16,040 | 24,008 |
| D7S820 | 22,920 | 22,602 | 26,146 | | PENTAD | 28,982 | 33,040 | 22,060 |
| D8S1179 | 28,952 | 33,124 | 31,914 | | PENTAE | 10,690 | 10,884 | 14,158 |
| DYS19 | 6,732 | 6,108 | 7,876 | | TH01 | 21,510 | 21,066 | 16,742 |
| DYS385 | 66,926 | 76,346 | 74,720 | | TPOX | 16,898 | 19,970 | 23,916 |
| DYS389I | 49,862 | 56,882 | 48,216 | | VWA | 17,214 | 22,470 | 19,602 |
| DYS389II | 49,886 | 56,904 | 48,282 | | YGATAH4 | 39,666 | 32,134 | 37,932 |
| DYS390 | 32,154 | 29,028 | 34,746 | | | | | |
| DYS391 | 2,402 | 2,940 | 3,048 | | | | | |
| DYS392 | 2,880 | 3,356 | 3,382 | | | | | |
| DYS393 | 1,912 | 3,116 | 1,462 | | | | | |

**Depth is extremely uneven, spanning nearly two orders of magnitude.** D22S1045 has 984 reads in
sample C while DYS385 has 66,926. Ten loci sit below 3,000 reads in at least one sample: D22S1045,
D12S391, DYS391, DYS393, DYS438, DYS439, DYS456, DYS481, D2S441, DYS570.

**This connects directly to the failure analysis.** D22S1045 is the lowest-depth autosomal locus
and is one of only two loci that ever cost the major contributor. DYS481, already known from the
prior paper for the highest stutter of any Y-STR, is also among the lowest-depth. Depth and the
observed failures are not independent, and the report should say so rather than attributing
everything to stutter.

Note these per-locus totals sum to roughly 1.9× the genome-alignment primary counts, because a read
spanning a locus appears in that locus's own alignment and the reads were counted per file.

## 12. Read filtering beyond Q10

**[repo].** Q10 was applied at basecalling, upstream, and is inherited. Within the pipeline:

| filter | where | shipped value |
|---|---|---|
| secondary and supplementary excluded, flank SNP pileup | `flank_snps.py:133` | always |
| mapping quality, flank SNP pileup | `flank_snps.py:137` | `min_mapq = 0` |
| base quality, flank SNP pileup | `flank_snps.py:127` | `min_baseq = 0` |
| secondary and supplementary excluded, amelogenin | `qc.py:346` | always |
| mapping quality, amelogenin | `qc.py:348` | `amel_min_mapq = 20` |
| duplicate read records dropped before alignment | `classify.py`, `_feed_unique` | always |

**Both quality thresholds ship at zero**, so no read is filtered on base or mapping quality when
building flank haplotypes. The module docstring at `flank_snps.py:5` records that this was tested:
raising MAPQ to 20 removed a further 0.6 percent of reads and every call stayed the same, because
`min_hap_support` already discards a haplotype below a share of the locus.

**No length filter** is applied anywhere in the pipeline.

The amelogenin count is the one place a real MAPQ threshold is applied, at 20, because the X and Y
homologs are similar enough that low-quality mappings would corrupt the sex dosage.

---

## What changed as a result of this round

**One claim must be retracted and one experiment must be run.**

The falsifiability prediction in section 1.2 of the report fails: at 354 rows where neither axis
carries information the arms still differ at 72, and 38 of the 126 total net gain comes from such
rows. That gain is the peel, not the axes. The CE-peeled third arm moves from should-do to
must-do, because without it the report cannot say what the axes contribute.

**Three further items for the limitations.**

- Truth is length only, so structure correctness is never scored.
- The flank SNP loader applies no distance ceiling and no reachability filter, so any in-amplicon
  count in the report is an analysis choice the pipeline does not make.
- Base and mapping quality thresholds ship at zero for the flank pileup.

**Two things worth adding to the Analysis or Methods.**

- Per-locus depth spans 984 to 66,926 reads and correlates with the observed failures, which gives
  a second explanation alongside stutter for D22S1045 and DYS481.
- Eleven of 21 autosomal loci have no in-amplicon SNP candidate at all, so the flank axis was
  unavailable at more than half the panel before sequencing.

**One thing to state as a clean negative.**

The panel is 1000 Genomes only. gnomAD appears nowhere in the assets.
