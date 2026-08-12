"""Score every finished run against truth and write one tidy table for the figures.

One row per mixture, locus and contributor, in long form so R can facet on any of them without
reshaping. Alongside the call it records what the two extra axes had to work with at that locus -
how many flank haplotypes, how many structure classes - and what the same fit would have said on
length alone, which is the comparison the whole method rests on.

The length-only column is deliberately unpeeled, and that withholds more than the extra axes: the
stutter model can peel along the CE lattice alone - it does exactly that for a read whose motif
did not parse - and real length-based tools filter stutter too. The gap this column shows
therefore bundles the axes together with all stutter correction, an upper bound on what the axes
alone contribute rather than a clean measurement of it.

    python analysis/score_runs.py --runs output/runs --out analysis/results
"""

import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

# run as a script from anywhere, so src has to be on the path before the mastrmix imports,
# and this dir before build_mixtures
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parent))

# the header reader is the builder's; one copy, or the two parsers drift
from build_mixtures import _header  # noqa: E402

from mastrmix import loci  # noqa: E402
from mastrmix.config import Config  # noqa: E402
from mastrmix.deconvolution import deconvolve as dc  # noqa: E402
from mastrmix.io import Sample, load_truth  # noqa: E402
from mastrmix.sample_analysis.stutter import StutterModel  # noqa: E402

CALLS_HEADER = [
    "mixture",
    "pair",
    "major_sample",
    "minor_sample",
    "ratio",
    "phi_truth",
    "phi_called",
    "phi_source",
    "locus",
    "chromosome",
    "contributor",
    "truth",
    "called",
    "status",
    "method",
    "n_haplotypes",
    "n_structures",
    "snp_informative",
    "structure_informative",
    "length_only_status",
    "truth_in_possibilities",
]


class LengthOnly:
    """Stands in for the stutter model when the only axis is repeat length.

    resolve() pools every molecule at a locus by CE and hands it back unpeeled, so the fit sees
    bare lengths with no stutter correction.
    """

    def __init__(self, calibrated):
        self._calibrated = calibrated

    def is_calibrated(self, locus):
        return locus in self._calibrated

    def resolve(self, molecules, locus, ledger=None):
        pooled = defaultdict(float)
        for _snp, _klass, _allele, ce, reads in molecules:
            pooled[round(float(ce), 1)] += reads
        return {(".", ".", f"CE{ce:g}", ce): reads for ce, reads in pooled.items()}


def truth_map(samples_tsv, truth_dir):
    """{short code: {LOCUS: (a1, a2)}} using the truth column of the samples file."""
    wanted = {}
    with open(samples_tsv) as handle:
        col = _header(handle)
        if "sample" not in col or "truth" not in col:
            raise SystemExit(f"{samples_tsv} needs 'sample' and 'truth' columns")
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            wanted[f[col["sample"]]] = f[col["truth"]]
    return {code: load_truth(f"{truth_dir}/{name}.tsv") for code, name in wanted.items()}


def parse_name(mixture):
    """C9_T1 -> ('C', 9.0, 'T', 1.0), or None when the name is not two code+ratio halves.

    The ratio is written into the name, so truth needs no lookup. Anchored on the trailing
    number, since the builder is name-agnostic and takes float ratios - one letter and an
    int was narrower than what it builds.
    """
    parts = mixture.split("_")
    if len(parts) != 2:
        return None
    out = []
    for half in parts:
        found = re.fullmatch(r"(.+?)(\d+(?:\.\d+)?)", half)
        if not found:
            return None
        out += [found.group(1), float(found.group(2))]
    return tuple(out)


def axis_counts(run_dir):
    """{locus: (n haplotypes, n structure classes)} from the molecules the run wrote."""
    haplotypes, structures = defaultdict(set), defaultdict(set)
    path = run_dir / "molecules.tsv"
    if not path.exists():
        return {}
    for line in path.read_text().splitlines()[1:]:
        f = line.split("\t")
        if len(f) >= 3:
            haplotypes[f[0]].add(f[1])
            structures[f[0]].add(f[2])
    return {
        locus: (len(haplotypes[locus] - {"."}), len(structures[locus] - {"?"}))
        for locus in haplotypes
    }


def call(sample, model, config, phi, ploidy_males, ploidy_females):
    """{(contributor, locus): (genotype, status)} for one model, peeled or not."""
    major, minor, major_method, minor_method = dc.deconvolve(
        sample, model, config, phi, ploidy_males, ploidy_females
    )
    out = {}
    for who, calls, methods in (("major", major, major_method), ("minor", minor, minor_method)):
        for locus, genotype in calls.items():
            pair = sorted(genotype * 2 if len(genotype) == 1 else genotype)
            out[(who, locus)] = (pair, methods[locus])
    return out


def score_run(run_dir, truths, config, stutter_path):
    mixture = run_dir.name
    left, left_ratio, right, right_ratio = parse_name(mixture)
    manifest = json.loads((run_dir / "run_manifest.json").read_text())
    qc = manifest["qc"]
    phi = qc.get("phi")
    if phi is None:
        return []  # the run refused to give a ratio, so there is nothing to score against

    # the major is whichever component contributed more reads
    major_code, minor_code = (left, right) if left_ratio >= right_ratio else (right, left)
    phi_truth = max(left_ratio, right_ratio) / (left_ratio + right_ratio)

    model = StutterModel.from_tsv(stutter_path, config.stutter_band_sd)
    sample = Sample.from_dir(run_dir, mixture)
    # the same two filters the run applied before its own fit: uncalibrated loci, and the run's
    # amplification dropouts. molecules.tsv is written before either, and a dropped locus was
    # never called, so scoring it would grade calls the profiles do not contain
    refused = _dropped_loci(run_dir)
    for locus in [
        x for x in list(sample.molecules) if x in refused or not model.is_calibrated(x)
    ]:
        sample.molecules.pop(locus)
        sample.depth.pop(locus, None)
        sample.informative.discard(locus)

    males, females = qc.get("n_males", 2), qc.get("n_females", 0)
    peeled = call(sample, model, config, phi, males, females)
    plain = call(sample, LengthOnly(set(model.ratios)), config, phi, males, females)
    axes = axis_counts(run_dir)

    rows = []
    for (who, locus), (genotype, method) in sorted(peeled.items()):
        code = major_code if who == "major" else minor_code
        want = truths.get(code, {}).get(locus.upper())
        if not want:
            continue
        want = sorted(want)
        n_hap, n_struct = axes.get(locus, (0, 0))
        length_genotype, length_method = plain.get((who, locus), ([], "not called"))
        rows.append(
            {
                "mixture": mixture,
                "pair": f"{major_code}:{minor_code}",
                "major_sample": major_code,
                "minor_sample": minor_code,
                "ratio": f"{max(left_ratio, right_ratio):g}:{min(left_ratio, right_ratio):g}",
                "phi_truth": f"{phi_truth:.4f}",
                "phi_called": f"{phi:.4f}",
                "phi_source": qc.get("ratio_source", ""),
                "locus": locus,
                "chromosome": loci.chromosome(locus) or ("chrY" if loci.is_y(locus) else "auto"),
                "contributor": who,
                "truth": "/".join(f"{a:g}" for a in want),
                "called": "/".join(f"{a:g}" for a in genotype),
                "status": _status(genotype, want, method),
                "method": method,
                "n_haplotypes": n_hap,
                "n_structures": n_struct,
                "snp_informative": int(n_hap > 1),
                "structure_informative": int(n_struct > 1),
                "length_only_status": _status(length_genotype, want, length_method),
                "truth_in_possibilities": _in_possibilities(
                    sample, model, config, phi, locus, who, want, males, females
                ),
            }
        )
    return rows


def _dropped_loci(run_dir):
    """Loci this run refused as amplification dropouts, from its own locus_status.tsv."""
    dropped = set()
    path = run_dir / "locus_status.tsv"
    if not path.exists():
        return dropped
    for line in path.read_text().splitlines()[1:]:
        fields = line.split("\t")
        if len(fields) >= 2 and fields[1] == "amplification_dropout":
            dropped.add(fields[0])
    return dropped


def _status(genotype, want, method):
    if method != "resolved":
        return "unresolved"
    return "correct" if sorted(genotype) == want else "wrong"


def _in_possibilities(sample, model, config, phi, locus, who, want, males, females):
    """1 when an unresolved call still had the truth among the genotypes it was choosing between."""
    candidates = dc.candidate_alleles(sample, model, config, locus)
    ploidies = dc._ploidy_options(locus, males, females)
    if not candidates or not ploidies:
        return 0
    for option in dc._plausible(candidates, ploidies, dc._clamp(phi), who, config.tolerance):
        pair = sorted(option * 2 if len(option) == 1 else option)
        if list(pair) == list(want):
            return 1
    return 0


def main():
    parser = argparse.ArgumentParser(
        prog="score-runs", description="score finished runs against truth into one tidy table"
    )
    parser.add_argument("--runs", default="output/runs", help="dir holding one subdir per mixture")
    parser.add_argument("--out", default="analysis/results", help="where the tables go")
    parser.add_argument("--samples", default="analysis/samples.tsv")
    parser.add_argument("--truth", default="assets/truth")
    parser.add_argument("--config", default="config/default.toml")
    parser.add_argument("--stutter", default="config/stutter_ratios.tsv")
    parser.add_argument("--db-bed", default="assets/database/DB.bed")
    args = parser.parse_args()

    loci.load_chromosomes(args.db_bed)
    config = Config.from_toml(args.config)
    truths = truth_map(args.samples, args.truth)

    rows = []
    skipped = []
    for run_dir in sorted(Path(args.runs).iterdir()):
        if not (run_dir / "run_manifest.json").exists():
            continue
        if parse_name(run_dir.name) is None:
            # anything can sit under --runs; a dir whose name carries no pair and ratio is not
            # a mixture, so say so and move on rather than die mid-sweep
            print(f"cannot read a pair and ratio from {run_dir.name!r}, skipped", file=sys.stderr)
            continue
        scored = score_run(run_dir, truths, config, args.stutter)
        if scored:
            rows += scored
        else:
            skipped.append(run_dir.name)

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    target = out_dir / "calls.tsv"
    with open(target, "w") as handle:
        handle.write("\t".join(CALLS_HEADER) + "\n")
        for row in rows:
            handle.write("\t".join(str(row[c]) for c in CALLS_HEADER) + "\n")
    print(f"{len(rows)} rows over {len({r['mixture'] for r in rows})} mixtures -> {target}")
    if skipped:
        print(f"no ratio determined, so not scored: {', '.join(skipped)}")


if __name__ == "__main__":
    main()
