# Existing figures found outside the repository

Location: `/Users/malszer/Desktop/Phase2/FIRST/Worplace/mixmastr/presentation/`

This is a **different codebase** from `Desktop/MASTERS/MixMaSTR`. It uses a `src/mixmastr/` layout
with `profile/`, `estimate/` and `deconvolve/` subpackages, and its README describes the tool as
"a general tool for blind mixtures". It appears to be a parallel or later implementation. No
plotting code exists in it, so the figures below were produced by something not kept.

Two sets exist, both usable in the report, and one of them corrects an answer given previously.

---

## 1. Flank-SNP maps, 24 loci

`presentation/snp_maps/*.png`, 24 files, plus `snp_maps.html`, a self-contained gallery.

**This is the Fig. H described in the previous answers document as needing to be built.** It
already exists and is better than the specification given there.

Each figure is one locus on a horizontal genomic axis: a purple block for the STR, tick marks for
every catalogued flanking SNP, positioned by distance from the STR edge and coloured by minor
allele frequency in three bands. Locus name top left, chromosome top right, axis labelled
`distance from STR edge (bp)`.

The gallery's own caption states the construction rule verbatim:

> Merged 1KGP + gnomAD, MAF >= 0.05, within +/-400 bp of the STR. Distance measured from the STR
> edge (generic 50 bp block). 24 loci.

and it splits them as **19 autosomal and 5 Y**. MAF colour bands are 0.05 to 0.2, 0.2 to 0.4, and
0.4 and above.

Loci covered: CSF1PO, D10S1248, D12S391, D13S317, D16S539, D19S433, D1S1656, D21S11, D2S1338,
D2S441, D3S1358, D5S818, D7S820, D8S1179, DYS389I, DYS389II, DYS437, DYS570, DYS635, FGA, PentaD,
PentaE, TPOX, vWA.

### 1.1 This corrects the gnomAD answer

The previous answers document said, on the evidence of the MASTERS assets, that the panel was 1000
Genomes only and gnomAD contributed nothing. **That was right about the MASTERS assets and wrong
about the panel's actual provenance.** The gallery title and caption both state a merged
1KGP + gnomAD panel.

The correct statement is narrower and should be used instead: the panel shipped in
`assets/panels/final_panel_hg38.tsv` **records no source annotation**, so gnomAD's contribution
cannot be traced from that file, but the panel was built from a merge of 1000 Genomes and gnomAD.
The report can cite the merge. It cannot cite versions, because neither codebase records them.

### 1.2 The figures do not match the MASTERS panel exactly

Applying the gallery's stated rule to `assets/panels/final_panel_hg38.tsv`:

| rule | sites | loci | autosomal | Y |
|---|---|---|---|---|
| +/-400 bp, MAF >= 0.05 | 69 | 21 | 17 | 4 |
| +/-500 bp, MAF >= 0.05 | 89 | 25 | 20 | 5 |
| gallery, as captioned | not stated | **24** | **19** | **5** |

The +/-400 bp rule on the MASTERS panel gives 21 loci, not 24. The gallery includes D19S433,
D21S11, DYS389II and DYS635, which the MASTERS panel has no qualifying site for at that window; and
it omits DYS391, which the MASTERS panel does qualify.

**The two panels are therefore not the same file.** The gallery's merged panel is larger and covers
four more loci. That is consistent with gnomAD contributing sites the 1000 Genomes set lacks.

This matters for the limitations section. The report currently argues that better panel selection
would improve flank-SNP coverage, using numbers that could not be reproduced. Here is direct
evidence that a merged panel does cover more loci, from the author's own earlier work. Either
adopt the merged panel and re-run, or state plainly that the shipped panel is the narrower of the
two available and quantify the difference.

### 1.3 How to use them

For the report, the honest framing is a per-locus availability figure with three quantities, since
that is what the section 4.4 argument needs:

- catalogued flanking SNPs in the panel
- of those, how many fell in the amplicon actually sequenced
- of those, how many were ever informative in a mixture, which is 10 sites over 5 loci

The gallery gives the first. The per-locus table in the previous answers document gives all three
for the MASTERS panel. A composite would be stronger than either alone: the maps show *where* the
sites sit relative to the repeat, which explains why so few were reachable, and the table shows how
few survived to do any work.

Note the spelling differences before joining anything: the gallery and panel use `vWA`, `PentaD`,
`PentaE`; the scored results use `VWA`, `PENTAD`, `PENTAE`.

---

## 2. Stutter model figures

`presentation/stutter/`, four PNGs and one TSV.

### 2.1 `lus_vs_ce_refit.png`

Two panels side by side, n-1 stutter ratio against parent allele length (CE) on the left and
against LUS, the longest uninterrupted stretch, on the right. **132 observations, pooled.** Fitted
lines and R-squared printed on each.

| predictor | fit | R-squared |
|---|---|---|
| CE | rate = 0.040 + 0.0056 x | **0.178** |
| LUS | rate = -0.025 + 0.0122 x | **0.170** |

**This quantifies a decision the MASTERS project recorded only as a verdict.** `HANDOVER.md` says
the `stutter-lus` branch "lost to per-locus" without a number. Here is the number: as a pooled
predictor LUS explains slightly less variance than CE, 0.170 against 0.178, and both are weak.

Two things follow that the report should say. First, the choice of per-locus calibration over a
pooled predictor is supported, because neither pooled predictor explains even a fifth of the
variance. Second, the negative intercept on the LUS fit, -0.025, is not physically meaningful for a
ratio, which is a further reason not to use it.

### 2.2 `stutter_fit_C1_P3.png`

The stutter model for one mixture, C1_P3, 34 loci in the fit. n-1 stutter ratio against parent CE,
autosomal and Y points distinguished, with the fitted line `rate = 0.0533 + 0.0048 x`.

Three annotated features are directly useful to the report:

- **An upper filter at 0.35**, drawn as a dashed line, labelled "ratios >= 0.35 excluded (real
  allele, not stutter)". Three loci sit above it and are shown as open circles marked "dropped:
  minor allele in n-1 slot": **D8S1179, D3S1358 and DYS481**.
- **A lower clamp at 0.02.**
- DYS481 appears at roughly 0.44, above the exclusion line.

That DYS481 value independently corroborates the MASTERS calibration, which measures its n-1
stutter ratio at **0.4393**, and the prior paper's finding of the highest mean stutter of any
Y-STR. Three separate measurements, same locus, same conclusion.

The dropped points are also a clean illustration of the core problem: at those three loci in that
mixture, the minor contributor's allele sits in the n-1 slot and the ratio is too high to be
stutter. That is the collision the whole method exists to resolve, visible as a data artefact in
the calibration itself.

### 2.3 The other two

`fit_CE_C1_P3.png` and `fit_LUS_C1_P3.png` are the single-mixture versions of the two panels in
2.1. `stutter_points_C1_P3.tsv` is the underlying point data, 1.7 kB, which means the C1_P3 stutter
figures can be regenerated without re-running anything.

---

## 3. What to do with these

**They are not reproducible as they stand.** No script produced them that either codebase keeps,
and the SNP maps were built from a panel that is not the one the MASTERS pipeline reads. Using them
in the report as they are would mean shipping figures whose inputs the repository cannot supply,
which is exactly the objection the figure work in `writeup/figures/` was written to avoid.

Three options, in order of preference:

1. **Rebuild the SNP maps from the MASTERS panel** using the gallery's stated rule, +/-400 bp and
   MAF >= 0.05, and add them to `writeup/figures/` as `fig8_snp_maps.py`. The map form is good and
   the rule is documented; only the input needs to become the one the pipeline actually reads. The
   figure would then show 21 loci rather than 24, and the difference is itself reportable.
2. **Adopt the merged panel**, if it can be located, re-run the pipeline against it, and use both
   the maps and the improved results. This is the scientifically better answer and the more
   expensive one, since it invalidates every scored number currently in hand.
3. **Cite them as prior work** from the earlier implementation, clearly labelled, and do not
   present them as outputs of this project.

**The stutter figures are in a different position.** `stutter_points_C1_P3.tsv` is present, so
`lus_vs_ce_refit.png` and the C1_P3 fits are reproducible from committed data if that TSV is copied
into the repository. The CE against LUS comparison is worth having in the report regardless of
which panel is used, because it closes the "why per-locus and not a pooled predictor" question with
a measurement rather than an assertion.

---

## 4. Correction to the previous answers

| item | previously said | correct statement |
|---|---|---|
| gnomAD | "No trace of gnomAD anywhere. The shipped panel is 1000 Genomes only and gnomAD contributed nothing." | The panel was built from a merged 1KGP + gnomAD source, per the gallery caption. The shipped file records no provenance, so the merge cannot be traced from the assets, and no versions are recorded in either codebase. |
| Fig. H | "No figure script draws the SNP panel. A new script would draw from..." | A 24-locus SNP map gallery already exists in the Phase2 presentation directory, built on a merged panel, with the construction rule stated in its caption. |
| `stutter-lus` branch | "lost to per-locus", no number | Pooled R-squared 0.170 for LUS against 0.178 for CE, over 132 observations. |
