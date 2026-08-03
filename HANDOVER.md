# Where MixMaSTR is, 3 August 2026

`main` is at `b02e2c6`. 150 tests pass, coverage 79%, CI green, working tree clean. Everything
described here is pushed.

The repo has just come out of a full audit. 171 verified findings: 9 blockers, 58 major, 104
minor. All 9 blockers and 52 of the majors are fixed, along with about half the minors. Three
findings were closed by measuring the proposed fix, finding it worse, and writing down why.

## What is broken right now

**There is no output.** `output/` was cleared. `analysis/results/calls.tsv` is still committed but
the runs it was scored from are gone, and it predates the last few fixes. The README quotes its
numbers, so the repo currently cites results whose inputs are not on disk. Fixing this is one
command per mixture plus `analysis/score_runs.py`, about 25 minutes for all 21.

**There are no figures.** Four were built and all four were rejected. The worst read its "length
only" baseline from `peeled.tsv`, meaning the comparison was manufactured by the method it was
supposed to be compared against. They have been deleted.

If you rebuild them, the rule that matters: **choose every showcase locus from the truth columns
of `calls.tsv`, never from `assignments.tsv`.** Selecting cases from the tool's own output is what
produced all six blockers in the first attempt. It guarantees you illustrate your own mistakes and
caption them as successes. One rejected figure showcased a locus where the molecule method loses
to length alone, with a non-existent allele labelled "minor".

## What the tool does

One long read spans a whole STR locus, so it carries three things at once: the flanking SNP
haplotype, the repeat block structure, and the repeat length. The first two do not move when the
allele stutters, because stutter changes a block count and not the pattern. So stutter can only
fold back into a peak sharing both, and a minor contributor's real allele can survive next to a
major's stutter at the same length. That is the molecule method. What it has to beat is length and
read depth alone.

Two contributors only. More than two prints "more than 2 profiles detected", fewer prints "less
than 2 profiles detected", and neither writes a profile.

## The result it rests on

Autosomal minor calls, molecule method against length only. **1:1 is excluded and ratios are never
pooled** - pooling them once hid this entirely and made the method look like a wash.

| ratio | n | molecule | length only | net |
|---|---|---|---|---|
| 3:1 | 126 | 74 | 52 | +22 |
| 9:1 | 126 | 7 | 1 | +6 |
| 19:1 | 84 | 4 | 5 | -1 |

At 3:1 the gain holds in all six sample pairings independently, so nothing rests on one pair of
people. It is not a superset of what length alone gets right: 31 loci gained against 9 given up.
The major contributor costs 2 to 3 loci per ratio, which is the honest other half of the table.

At 19:1 the minor is 5% of the sample, below the detection floor, and the mixture ratio has
collapsed, so neither method works. At 1:1 major and minor are not identifiable at all.

Calibration was tested by holding reference samples out, and no in-sample advantage was
detectable. `results/leave_one_out.tsv` is the record. It was run against an earlier four-mixture
set and the script that produced it is not in the repo, so treat it as a committed result, not
something this repo regenerates.

## Data

The reads are outside the repo:

    input_data_drafts/Pluto_Sup5.2_Q10/Data/Star_SUP_5.2/3_prepped/
    input_data_drafts/Pluto_Sup5.2_Q10/Data/Star_SUP_5.2/4_analysis/IntersectMappedReads/

Three reference samples, three barcodes each, all male:

| code | sample | barcodes | reads |
|---|---|---|---|
| C | ControlDNA007 | 10, 11, 12 | 438,971 |
| P | Promega2800M | 13, 14, 15 | 529,018 |
| T | NISTC | 16, 17, 18 | 454,020 |

`analysis/build_mixtures.py` makes two-person mixtures at any ratio from those. It leans on
`samtools view -s` hashing the read name, so one seed picks the same reads from the genome bam and
from all 44 per-locus bams, and the two views cannot drift apart.

21 mixtures are already built in `input/mixtures`: every pairing at 1:1, 3:1, 9:1, 19:1 and the
reciprocals. That is 7.1 GB, gitignored, and about 30 minutes to rebuild. **Do not delete it while
clearing outputs.** Nothing in the builder knows a sample or locus name; `analysis/samples.tsv`
maps barcodes to people and `analysis/mixtures.tsv` is the ratio spec.

## Running it

    mixmastr <mix> --mixtures input/mixtures --out output/runs \
      --stutter config/stutter_ratios.tsv --amplification config/locus_amplification.tsv

    python analysis/score_runs.py

The second writes `analysis/results/calls.tsv`, one row per mixture, locus and contributor, with
what the same fit says on length alone beside it. Every number in the README traces to that file.

Machine: conda at `/opt/homebrew/Caskroom/miniforge/base`. `biotools` has Python, minimap2 and
samtools; `rstats` has R 4.5.3 and tidyverse and is only for figures. Use absolute paths to the
env binaries in scripts.

CI runs ruff, ruff format, pytest and `mixmastr --help` on a runner with **no aligner installed**,
on purpose. The suite has to stand alone. A test that reaches `classify` must say the tools are
present without needing them, the way `tests/test_classify.py::aligner_on_path` does. This was
found the hard way: CI had been red on every push for weeks because one test only passed on a
machine with samtools.

## House style, all of it enforced by the owner

- No AI-sounding prose. Short lowercase comments giving the reason, not restating the line. No
  essay comments, no capitals for emphasis, no slogans.
- No em-dashes anywhere. Use " - ".
- No Claude or AI authorship in commits. No `Co-Authored-By`, no "generated with" footer.
- First person plural throughout. Do not reintroduce "I".
- Do not reformat `mixmastr/config.py`. It is hand-edited.
- Check for AI style before every commit. The recurring tell was never phrasing, it was one
  justification restated across several files.

## Branches

    main               b02e2c6   the submittable state
    main-pre-cleanup   ba1cbf3   tagged backup of the tool before the audit fixes
    likelihood-fit     1a4947f   a count likelihood. runs, and loses to the sum of squares
    stutter-lus        797a04e   per-allele LUS stutter. lost to per-locus
    heldout-calibration          already inside main, safe to delete

## Next

1. Re-run all 21 and rescore, so the repo's own numbers have inputs again.
2. Rebuild the figures under the truth-selection rule above.
3. 1KGP and gnomAD, never started, for better stutter calibration and independent validation
   mixtures.
4. The remaining 47 minors, all cosmetic or guarding inputs that now fail loudly on their own.

## Five things that will catch you out

**Spot-checking one mixture proves nothing.** Reporting "no calls changed" from C3_P1 was true of
C3_P1 and false in general. Diff all 21.

**Two correct fixes can break each other.** Making `alt` comma-joined for multi-allelic sites
broke a miscall filter testing `base not in (ref, alt)`. Both were tested in isolation and both
passed.

**Assert before you replace.** Several edits silently did nothing, because the text was matched
against what was remembered rather than what was in the file. The tests passed either way.

**Audit findings decay.** Some name a locus that has since changed, because an earlier fix moved
it. Reproduce a finding before fixing it.

**The mixture-ratio interval is written and never read.** Nothing downstream consumes it, which is
why correcting its statistics moved no call. Do not assume changing it changes a result.
