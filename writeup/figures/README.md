# Report figures

Every figure is built by one script from data on disk. Nothing is hand-drawn and no number is
typed in, so pointing the set at a different run regenerates the whole report's evidence.

## Build

    conda activate biotools
    python make_all.py

Outputs land in `out/` as PNG at 300 dpi and PDF as vector, ready for LaTeX or Word. Titles are
deliberately absent - captions belong in the report, not burned into the image.

## Pointing at another run

Every script takes the same four options, so a real casework sample needs no code change:

    python make_all.py \
        --calls   /path/to/calls.tsv \
        --runs    /path/to/runs \
        --mixtures /path/to/mixtures \
        --out     /path/to/figures

| option | what it needs |
|---|---|
| `--calls` | the scored table from `analysis/score_runs.py` |
| `--runs` | a directory of finished run directories, one per sample |
| `--mixtures` | the built mixtures, only used by Figure 4 |
| `--out` | where the images go |

Figures 1 and 2 are schematics and ignore all four.

Figure 3 also takes `--mixture` and `--locus`. Its default is chosen by a rule stated in the
script's docstring and applied to the truth columns of `calls.tsv`, never to anything the tool
wrote about its own calls. Re-derive the choice on new data rather than carrying the default over.

Figure 4 walks every mixture BAM the first time and caches to `out/delivered_ratios.tsv`. Delete
that file to force a re-measure.

## The figures

| script | figure |
|---|---|
| `fig1_mechanism.py` | the stutter collision and the two stutter-invariant axes, schematic |
| `fig2_pipeline.py` | pipeline architecture and where each input enters |
| `fig3_peel.py` | one real locus, pooled by length against split by structure and peeled |
| `fig4_ratios.py` | delivered against nominal mixture ratio, before and after the counting fix |
| `fig5_pairings.py` | the 3:1 gain, one line per sample pairing |
| `fig6_outcomes.py` | call outcomes four ways, per contributor, with the per-locus truth-lost grid |
| `fig7_phi.py` | estimated against true mixture ratio, coloured by which estimator supplied it |

## Colour

`palette.py` holds both scales and the check that put them there. Blue against orange is the
safest diverging pair under the common colour vision deficiencies, which is why the well known
perceptual ramps run blue to yellow rather than red to green.

    python palette.py

prints every pairwise distance in OKLab (x100) under protanopia and deuteranopia simulated with
Machado-Oliveira-Fernandes (2009) at severity 1.0, and under unsimulated vision. Measured on white,
all pairs:

| scale | worst simulated | worst unsimulated |
|---|---|---|
| categorical, 3 hues | 9.2 | 24.0 |
| diverging, 4 steps | 19.7 | 22.6 |

A separation of 8 is the usual target and 15 the floor for ordinary vision, so both scales clear
them with room. The diverging ramp spans lightness on purpose - dark, light, light, dark - so a
reader who cannot separate the hues still reads the order.

No figure relies on colour alone: the outcome bars carry their counts, the truth-lost grid prints
its numbers, and Figure 3 marks the true alleles with filled and open glyphs rather than colour.
