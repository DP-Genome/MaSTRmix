"""Driver for one mixture: run the five stages (reads -> molecules.tsv), then work out how
many people are in the sample, the mixture ratio, and finally the two profiles.

Run it like:  python -m mixmastr.run C1_P3 --mixtures ../MixMight/assets/mixtures
"""

import argparse
import sys
from pathlib import Path

from mixmastr.config import Config
from mixmastr.deconvolve import deconvolve, minor_possibilities
from mixmastr.io import Sample
from mixmastr.qc import AmplificationBaseline, qc_from_bam
from mixmastr.stages.classify import classify
from mixmastr.stages.flank_snps import flank_snps
from mixmastr.stages.join import join
from mixmastr.stages.patterns import patterns
from mixmastr.stages.phasing import phasing
from mixmastr.stutter import StutterModel

MOLECULE_HEADER = ("locus", "snp_haplotype", "structure", "CE", "n_reads")
INFORMATIVE_HEADER = ("locus", "index", "pos", "rsid", "ref", "alt")


def run_pipeline(mix, mixture_dir, assets, config):
    """Chain the five stages for one mixture and hand back (molecule_rows, informative_rows)."""
    panel = f"{assets}/panels/final_panel_hg38.tsv"
    classify_rows = classify(f"{mixture_dir}/iso", f"{assets}/database/loci", mix, config)
    snp_rows = flank_snps(f"{mixture_dir}/genome.bam", panel, f"{assets}/database/DB.bed", config)
    join_rows = join(classify_rows, snp_rows)
    pattern_rows, legend_rows = patterns(join_rows, panel)
    return phasing(pattern_rows, legend_rows, config)


def write_tsv(path, header, rows):
    with open(path, "w") as out:
        out.write("\t".join(header) + "\n")
        for row in rows:
            out.write("\t".join(str(x) for x in row) + "\n")


def write_peeled(path, sample, model):
    # the molecules after the stutter peel: same identity columns as molecules.tsv, but with the
    # stutter folded back into its parent allele. this is what deconvolve and qc actually work on.
    with open(path, "w") as out:
        out.write("\t".join(MOLECULE_HEADER) + "\n")
        for locus in sorted(sample.molecules):
            peeled = model.resolve(sample.molecules[locus], locus)
            for (snp, structure, ce), reads in sorted(peeled.items(), key=lambda kv: -kv[1]):
                out.write(f"{locus}\t{snp}\t{structure}\t{ce:g}\t{reads:g}\n")


def write_profile(path, profile, method=None):
    # one line per locus. if I have the call status (resolved / unresolved) I add it as a column
    # so it's obvious later which loci the fit could pin for this contributor and which it couldn't.
    with open(path, "w") as out:
        header = "locus\tallele1\tallele2"
        if method is not None:
            header += "\tmethod"
        out.write(header + "\n")
        for locus in sorted(profile):
            alleles = profile[locus]
            if len(alleles) == 1:
                alleles = alleles * 2  # homozygous, write the allele twice
            line = f"{locus}\t{alleles[0]:g}\t{alleles[1]:g}"
            if method is not None:
                line += f"\t{method.get(locus, 'resolved')}"
            out.write(line + "\n")


def write_possibilities(path, possibilities):
    with open(path, "w") as out:
        out.write("locus\tallele1\tallele2\treason\n")
        for locus in sorted(possibilities):
            for genotype, reason in possibilities[locus]:
                pair = genotype if len(genotype) == 2 else genotype * 2
                out.write(f"{locus}\t{pair[0]:g}\t{pair[1]:g}\t{reason}\n")


def check_inputs(mixture_dir, assets, config_path, stutter_path, amplification_path):
    """Make sure the files we need are actually there before we start a long run. Returns a
    list of problems (empty if everything is fine) so main() can print them all at once."""
    problems = []
    iso = Path(mixture_dir) / "iso"
    bam = Path(mixture_dir) / "genome.bam"
    needed = [
        (iso, f"per-locus reads dir not found: {iso}"),
        (bam, f"genome bam not found: {bam}"),
        (Path(assets), f"assets dir not found: {assets}"),
        (Path(config_path), f"config file not found: {config_path}"),
        (Path(stutter_path), f"stutter table not found: {stutter_path}"),
        (Path(amplification_path), f"amplification table not found: {amplification_path}"),
    ]
    for path, message in needed:
        if not path.exists():
            problems.append(message)
    return problems


def main():
    parser = argparse.ArgumentParser(
        prog="mixmastr", description="STR mixture pipeline for one sample"
    )
    parser.add_argument("mixture", help="mixture name, e.g. C1_P3")
    parser.add_argument(
        "--mixtures",
        default="../MixMight/assets/mixtures",
        help="dir holding <mixture>/iso and <mixture>/genome.bam",
    )
    parser.add_argument("--assets", default="assets", help="reference assets dir")
    parser.add_argument("--out", default="output", help="output dir")
    parser.add_argument("--config", default="config/default.toml")
    parser.add_argument("--stutter", default="config/stutter_ratios.tsv")
    parser.add_argument("--amplification", default="config/locus_amplification.tsv")
    args = parser.parse_args()

    mixture_dir = f"{args.mixtures}/{args.mixture}"

    # bail out early with a clear message instead of dying halfway through a stage
    problems = check_inputs(mixture_dir, args.assets, args.config, args.stutter, args.amplification)
    if problems:
        print("cannot start, some inputs are missing:", file=sys.stderr)
        for message in problems:
            print(f"  - {message}", file=sys.stderr)
        sys.exit(1)

    try:
        config = Config.from_toml(args.config)
    except (ValueError, KeyError) as error:
        print(f"bad config file {args.config}: {error}", file=sys.stderr)
        sys.exit(1)

    molecule_rows, informative_rows = run_pipeline(args.mixture, mixture_dir, args.assets, config)

    out_dir = Path(args.out) / args.mixture
    out_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(out_dir / "molecules.tsv", MOLECULE_HEADER, molecule_rows)
    write_tsv(out_dir / "informative_snps.tsv", INFORMATIVE_HEADER, informative_rows)
    n_loci = len({r[0] for r in molecule_rows})
    print(f"{len(molecule_rows)} molecules over {n_loci} loci -> {out_dir}/molecules.tsv")

    sample = Sample.from_dir(out_dir, args.mixture)
    model = StutterModel.from_tsv(args.stutter)

    # amplification QC: drop any locus that came in far below its own calibrated level, so a
    # failed amplification can't turn into a fake profile downstream
    baseline = AmplificationBaseline.from_tsv(args.amplification)
    dropped = baseline.dropouts(sample, config.min_amplification)
    if dropped:
        print(f"{len(dropped)} loci removed as amplification dropouts: {sorted(dropped)}")
        for locus in dropped:
            sample.molecules.pop(locus, None)
            sample.depth.pop(locus, None)
            sample.informative.discard(locus)

    write_peeled(out_dir / "peeled.tsv", sample, model)
    print(f"peeled molecules -> {out_dir}/peeled.tsv")

    result = qc_from_bam(sample, model, config, f"{mixture_dir}/genome.bam")
    print(
        f"\ncontributors {result.n_contributors}  ({result.n_males} male, {result.n_females} female)"
    )
    if result.phi is None:
        # qc could not settle on a ratio (single source, too many people, etc.) so there is
        # nothing to deconvolve. report what qc found and stop here.
        print(f"mixture ratio  {result.ratio_source}")
        return
    print(
        f"mixture ratio  major {result.phi:.2f} : minor {1 - result.phi:.2f}  [{result.ratio_source}]"
    )
    print(
        f"  y={result.y_ratio}  informative={result.informative_ratio}  depth={result.depth_ratio}"
    )

    major, minor, major_method, minor_method = deconvolve(sample, model, result.phi)
    possibilities = minor_possibilities(sample, model, result.phi, major)

    write_profile(out_dir / "major_profile.tsv", major, major_method)
    write_profile(out_dir / "minor_profile.tsv", minor, minor_method)
    write_possibilities(out_dir / "minor_possibilities.tsv", possibilities)

    unresolved_major = sum(1 for m in major_method.values() if m == "unresolved")
    unresolved_minor = sum(1 for m in minor_method.values() if m == "unresolved")
    print(f"\nprofiles -> {out_dir}/major_profile.tsv, minor_profile.tsv")
    print(f"unresolved calls: {unresolved_major} major, {unresolved_minor} minor")
    print(f"{len(possibilities)} loci with minor alternatives -> minor_possibilities.tsv")


if __name__ == "__main__":
    main()
