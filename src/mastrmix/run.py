"""Driver for one mixture: run the five read_prep steps (reads -> molecules.tsv), then work out
how many people are in the sample, the mixture ratio, and finally the two profiles.

Run it like:  mastrmix C1_P3 --mixtures /path/to/mixtures
"""

import argparse
import hashlib
import json
import subprocess
import sys
from dataclasses import asdict, replace
from pathlib import Path

from mastrmix import __version__, loci
from mastrmix.config import Config
from mastrmix.deconvolution.deconvolve import Deconvolution
from mastrmix.io import BadInput, Sample
from mastrmix.read_prep.classify import classify
from mastrmix.read_prep.flank_snps import flank_snps
from mastrmix.read_prep.join import join
from mastrmix.read_prep.patterns import patterns
from mastrmix.read_prep.phasing import phasing
from mastrmix.sample_analysis.axes import AXIS_HEADER, axis_table
from mastrmix.sample_analysis.qc import AmplificationBaseline, qc_from_bam
from mastrmix.sample_analysis.stutter import StutterModel

# where the assets sit under --assets. named so a different panel or catalogue can be pointed at
# without renaming files on disk, which was the only way before.
DEFAULT_PANEL = "panels/grand_panel_hg38.tsv"
DEFAULT_LOCI = "database/loci"
DEFAULT_BED = "database/DB.bed"
DEFAULT_AMELOGENIN = "database/amelogenin.bed"

MOLECULE_HEADER = ("locus", "snp_haplotype", "structure_class", "motif", "CE", "n_reads")
INFORMATIVE_HEADER = ("locus", "index", "pos", "rsid", "ref", "alt")

# what main() returns to the shell. a run that produced no profiles must not look like one that
# did, or a batch harness reads failure as success
EXIT_OK = 0
EXIT_BAD_INPUT = 1
EXIT_NO_DATA = 2
EXIT_SINGLE_SOURCE = 3
EXIT_UNSUPPORTED = 4
EXIT_NO_RATIO = 5


class _ArgumentParser(argparse.ArgumentParser):
    # argparse exits 2 on a usage error, which reads as EXIT_NO_DATA to a batch harness - a
    # mistyped command line must not pass for a sample that produced nothing
    def error(self, message):
        self.print_usage(sys.stderr)
        self.exit(EXIT_BAD_INPUT, f"{self.prog}: error: {message}\n")


def run_pipeline(mix, mixture_dir, assets, config, panel=None, loci_dir=None, db_bed=None):
    """Chain the five read_prep steps for one mixture and hand back (molecule_rows,
    informative_rows, locus_status, axis_rows).

    The three asset paths default to the shipped layout but are arguments, because four panels
    ship and only one of them was ever reachable.
    """
    panel = panel or f"{assets}/{DEFAULT_PANEL}"
    loci_dir = loci_dir or f"{assets}/{DEFAULT_LOCI}"
    db_bed = db_bed or f"{assets}/{DEFAULT_BED}"
    # learn each locus's chromosome before anything asks whether a locus is a Y. the name rule
    # loci.py falls back on only fits this panel's spellings.
    known = loci.load_chromosomes(db_bed)
    print(f"chromosome map: {known} loci")
    classify_rows, status = classify(f"{mixture_dir}/iso", loci_dir, mix, config)
    # measure the structure axis while the full contig names are still here - classify collapses
    # them to a coarse label on the way out, so this is the last point the motif exists
    axis_rows = axis_table(classify_rows)
    snp_rows = flank_snps(f"{mixture_dir}/genome.bam", panel, db_bed, config)
    join_rows = join(classify_rows, snp_rows)
    pattern_rows, legend_rows = patterns(join_rows, panel)
    molecule_rows, informative_rows, ambiguous, discordant = phasing(
        pattern_rows, legend_rows, config
    )
    # phasing drops a read it can't pin to one haplotype, two ways: ambiguous bases fit several
    # real haplotypes, discordant bases fit none. the second measures miscalls, so the losses
    # are recorded apart rather than blended into one number.
    for locus, n in sorted(ambiguous.items()):
        status.append(
            (locus, "ambiguous_reads_dropped", f"{n} reads, bases fit more than one haplotype")
        )
    for locus, n in sorted(discordant.items()):
        status.append(
            (locus, "discordant_reads_dropped", f"{n} reads, bases fit no real haplotype")
        )
    if ambiguous or discordant:
        print(
            f"{sum(ambiguous.values())} ambiguous and {sum(discordant.values())} discordant "
            f"reads dropped over {len(set(ambiguous) | set(discordant))} loci"
        )
    return molecule_rows, informative_rows, status, axis_rows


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
            # tie-break on the identity, not on dict order: _peel builds its result from a set, so
            # equal-read rows came out in a different order every process and the file wouldn't
            # diff against itself between runs
            for (snp, klass, allele, ce), reads in sorted(
                peeled.items(), key=lambda kv: (-kv[1], kv[0])
            ):
                out.write(f"{locus}\t{snp}\t{klass}\t{allele}\t{ce:g}\t{reads:g}\n")


IDENTITY_COLUMNS = ["haplotype1", "haplotype2", "structure1", "structure2"]


def write_profile(path, profile, method=None, identities=None):
    """One line per locus, with the call status as a fourth column.

    An unresolved locus gets "." for its alleles, because the best split there is decided by loop
    order and writing the number would look like a call. The alternatives go to possibilities.tsv.

    Pass `identities` and the flank haplotype and block counts behind each allele get four more
    columns after the status, appended so the first four stay where they were.
    """
    with open(path, "w") as out:
        header = ["locus", "allele1", "allele2"]
        if method is not None:
            header.append("method")
        if identities is not None:
            header += IDENTITY_COLUMNS
        out.write("\t".join(header) + "\n")
        for locus in sorted(profile):
            alleles = profile[locus]
            state = method.get(locus, "resolved") if method is not None else "resolved"
            if state != "resolved" or not alleles:
                shown = (".", ".")
                called = False
            else:
                if len(alleles) == 1:
                    alleles = alleles * 2  # homozygous, write the allele twice
                shown = (f"{alleles[0]:g}", f"{alleles[1]:g}")
                called = True
            row = [locus, shown[0], shown[1]]
            if method is not None:
                row.append(state)
            if identities is not None:
                row += _identity_fields(identities.get(locus), called)
            out.write("\t".join(row) + "\n")


def _identity_fields(copies, called):
    """haplotype1, haplotype2, structure1, structure2 for one profile line.

    A locus the fit didn't call gets "." in all four, the same as its allele columns. One copy is
    written twice, the way the allele columns already write a homozygote and a haploid Y call.
    """
    if not called or not copies:
        return ["."] * len(IDENTITY_COLUMNS)
    if len(copies) == 1:
        copies = copies * 2
    return [copies[0][0], copies[1][0], copies[0][1], copies[1][1]]


def write_possibilities(path, rows_by_locus, major_method=None, minor_method=None):
    # a locus lands here when either contributor was a near-tie, so the other one's rows are
    # context rather than alternatives. the status column says which is which.
    with open(path, "w") as out:
        out.write("locus\tcontributor\tallele1\tallele2\treason\tmethod\n")
        for locus in sorted(rows_by_locus):
            for contributor, genotype, reason in rows_by_locus[locus]:
                methods = major_method if contributor == "major" else minor_method
                state = (methods or {}).get(locus, "")
                if not genotype:
                    pair = (".", ".")
                else:
                    values = genotype if len(genotype) == 2 else genotype * 2
                    pair = (f"{values[0]:g}", f"{values[1]:g}")
                out.write(f"{locus}\t{contributor}\t{pair[0]}\t{pair[1]}\t{reason}\t{state}\n")


def write_assignments(path, rows_by_locus, major_method, minor_method):
    # which molecule each called allele came from. the profile carries only CE, so this is the
    # one place a reader can see whether a locus was separated by flank snp, by block structure
    # or by depth alone.
    with open(path, "w") as out:
        out.write("locus\tcontributor\tCE\tsnp_haplotype\tstructure_class\tmotif\tshare\tmethod\n")
        for locus in sorted(rows_by_locus):
            for who, (snp, klass, allele, ce), share in rows_by_locus[locus]:
                state = (major_method if who == "major" else minor_method).get(locus, "resolved")
                out.write(
                    f"{locus}\t{who}\t{ce:g}\t{snp}\t{klass}\t{allele}\t{share:.4f}\t{state}\n"
                )


def write_locus_status(path, status):
    # every locus we looked at and what happened to it. a dropped locus (aligner failed, amplification
    # dropout, no stutter row) just doesn't show up in the profile, and without this there's no way
    # to tell that apart from a locus that was never in the panel to begin with.
    with open(path, "w") as out:
        out.write("locus\tstatus\tdetail\n")
        for locus, state, detail in sorted(status):
            out.write(f"{locus}\t{state}\t{detail}\n")


def _sha256(path):
    # streamed, because one of the things hashed is the whole-genome bam. read_bytes held the
    # entire file in memory, and MemoryError is not an OSError so the guard below would not have
    # caught it - the run would have died after the profiles were already written.
    try:
        with open(path, "rb") as handle:
            return hashlib.file_digest(handle, "sha256").hexdigest()
    except OSError:
        return None


def _tool_version(command):
    try:
        done = subprocess.run(command, capture_output=True, text=True, timeout=10)
    except (OSError, subprocess.SubprocessError):
        return None
    return (
        (done.stdout or done.stderr).strip().splitlines()[0] if done.stdout or done.stderr else None
    )


def write_manifest(path, args, config, qc_result, inputs, counts):
    # what it would take to reproduce this run, written next to the outputs: the config, hashes of
    # the tables, the tool versions and the qc numbers. none of that was recorded anywhere before,
    # so a profile on its own couldn't be traced back to what produced it.
    manifest = {
        "mastrmix_version": __version__,
        "mixture": args.mixture,
        # --allow-uncalibrated changes which loci get called, so a manifest that omits it
        # describes a different run from the one that happened
        "options": {
            "allow_uncalibrated": bool(args.allow_uncalibrated),
            "assets": str(args.assets),
            "loci_dir": str(args.loci_dir or f"{args.assets}/{DEFAULT_LOCI}"),
            "mixtures": str(args.mixtures),
            "out": str(args.out),
        },
        "inputs": {name: {"path": str(p), "sha256": _sha256(p)} for name, p in inputs.items()},
        "config": asdict(config),
        "tools": {
            "python": sys.version.split()[0],
            "samtools": _tool_version(["samtools", "--version"]),
            "minimap2": _tool_version(["minimap2", "--version"]),
        },
        "qc": {
            "n_contributors": qc_result.n_contributors,
            "n_males": qc_result.n_males,
            "n_females": qc_result.n_females,
            "phi": qc_result.phi,
            "phi_ci": list(qc_result.ci),
            "ratio_source": qc_result.ratio_source,
            "y_ratio": qc_result.y_ratio,
            "informative_ratio": qc_result.informative_ratio,
            "depth_ratio": qc_result.depth_ratio,
        },
        "counts": counts,
    }
    with open(path, "w") as out:
        json.dump(manifest, out, indent=2, sort_keys=True)
        out.write("\n")


def check_inputs(
    mixture_dir,
    assets,
    config_path,
    stutter_path,
    amplification_path,
    panel=None,
    loci_dir=None,
    db_bed=None,
):
    """Make sure the files we need are actually there before we start a long run. Returns a
    list of problems (empty if everything is fine) so main() can print them all at once."""
    problems = []
    iso = Path(mixture_dir) / "iso"
    bam = Path(mixture_dir) / "genome.bam"
    needed = [
        (iso, f"per-locus reads dir not found: {iso}"),
        (bam, f"genome bam not found: {bam}"),
        # the assets and config ship in the repository, not in the wheel, so an installed
        # mastrmix still needs a checkout as its working directory - say so at the failure
        (
            Path(assets),
            f"assets dir not found: {assets} - run from a checkout, or pass --assets",
        ),
        (
            Path(config_path),
            f"config file not found: {config_path} - run from a checkout, or pass --config",
        ),
        (Path(stutter_path), f"stutter table not found: {stutter_path}"),
        (Path(amplification_path), f"amplification table not found: {amplification_path}"),
        # these are opened by flank_snps and classify, several minutes in. checking only the
        # assets root meant a missing panel surfaced after every locus had been remapped.
        (Path(panel or f"{assets}/{DEFAULT_PANEL}"), "panel not found"),
        (Path(loci_dir or f"{assets}/{DEFAULT_LOCI}"), "locus catalogue dir not found"),
        (Path(db_bed or f"{assets}/{DEFAULT_BED}"), "locus bed not found"),
    ]
    index = Path(f"{bam}.bai")
    if bam.exists() and not index.exists() and not bam.with_suffix(".bai").exists():
        problems.append(f"bam index not found; run: samtools index {bam}")
    for path, message in needed:
        if not path.exists():
            problems.append(message)
    return problems


def drop_uncalibrated(sample, model, status, allow):
    """Drop loci with no stutter calibration, unless the caller asks to keep them.

    With no row the peel does nothing, so the stutter peaks reach the fit still looking like
    alleles: at a homozygote that comes out as a heterozygous minor made of the major's n-1. Better
    to give no call there than a wrong one.
    """
    uncalibrated = sorted(locus for locus in sample.molecules if not model.is_calibrated(locus))
    for locus in uncalibrated:
        if allow:
            status.append(
                (locus, "uncalibrated_kept", "no stutter row; called anyway (--allow-uncalibrated)")
            )
            continue
        status.append((locus, "uncalibrated", "no row in the stutter table, cannot peel"))
        sample.molecules.pop(locus, None)
        sample.depth.pop(locus, None)
        sample.informative.discard(locus)
    return uncalibrated


def main():
    parser = _ArgumentParser(prog="mastrmix", description="STR mixture pipeline for one sample")
    parser.add_argument("mixture", help="mixture name, e.g. C1_P3")
    parser.add_argument(
        "--mixtures",
        required=True,
        help="dir holding <mixture>/iso and <mixture>/genome.bam",
    )
    parser.add_argument("--assets", default="assets", help="reference assets dir")
    parser.add_argument("--panel", help=f"flank SNP panel (default <assets>/{DEFAULT_PANEL})")
    parser.add_argument("--loci-dir", help=f"locus catalogue (default <assets>/{DEFAULT_LOCI})")
    parser.add_argument("--db-bed", help=f"locus coordinates (default <assets>/{DEFAULT_BED})")
    parser.add_argument(
        "--amelogenin",
        help=f"amelogenin X/Y windows (default <assets>/{DEFAULT_AMELOGENIN})",
    )
    parser.add_argument("--out", default="output", help="output dir")
    parser.add_argument("--config", default="config/default.toml")
    parser.add_argument("--threads", type=int, help="override the thread count in the config")
    parser.add_argument("--stutter", default="config/stutter_ratios.tsv")
    parser.add_argument("--amplification", default="config/locus_amplification.tsv")
    parser.add_argument(
        "--allow-uncalibrated",
        action="store_true",
        help="call loci that have no stutter calibration (their stutter will look like alleles)",
    )
    args = parser.parse_args()

    mixture_dir = f"{args.mixtures}/{args.mixture}"

    # bail out early with a clear message instead of dying halfway through a stage
    problems = check_inputs(
        mixture_dir,
        args.assets,
        args.config,
        args.stutter,
        args.amplification,
        args.panel,
        args.loci_dir,
        args.db_bed,
    )
    if problems:
        print("cannot start, some inputs are missing:", file=sys.stderr)
        for message in problems:
            print(f"  - {message}", file=sys.stderr)
        return EXIT_BAD_INPUT

    try:
        config = Config.from_toml(args.config)
    except (ValueError, KeyError) as error:
        print(f"bad config file {args.config}: {error}", file=sys.stderr)
        return EXIT_BAD_INPUT
    if args.threads is not None:
        # its own guard: --threads 0 was falsy and silently ignored, and a rejected value was
        # reported as a bad config file when the config was fine
        try:
            config = replace(config, threads=args.threads)
        except ValueError as error:
            print(f"--threads: {error}", file=sys.stderr)
            return EXIT_BAD_INPUT

    # make the output dir before the expensive read_prep steps, so an unwritable --out costs a
    # second rather than the whole alignment
    out_dir = Path(args.out) / args.mixture
    try:
        out_dir.mkdir(parents=True, exist_ok=True)
    except OSError as error:
        print(f"cannot write to {out_dir}: {error}", file=sys.stderr)
        return EXIT_BAD_INPUT

    try:
        molecule_rows, informative_rows, status, axis_rows = run_pipeline(
            args.mixture,
            mixture_dir,
            args.assets,
            config,
            args.panel,
            args.loci_dir,
            args.db_bed,
        )
    except BadInput as error:
        # a missing tool or a malformed asset is not this sample's fault - exit 1, not 2
        print(f"bad input: {error}", file=sys.stderr)
        return EXIT_BAD_INPUT
    except RuntimeError as error:
        print(f"pipeline failed: {error}", file=sys.stderr)
        return EXIT_NO_DATA
    except OSError as error:
        # an unreadable file. the read_prep steps raise KeyError and ValueError too, but those
        # are the shape a real bug in a step throws, so they stay uncaught rather than being
        # laundered into a clean exit code.
        print(f"could not read an input file: {error}", file=sys.stderr)
        return EXIT_BAD_INPUT
    write_tsv(out_dir / "molecules.tsv", MOLECULE_HEADER, molecule_rows)
    write_tsv(out_dir / "informative_snps.tsv", INFORMATIVE_HEADER, informative_rows)
    write_tsv(out_dir / "axis_report.tsv", AXIS_HEADER, axis_rows)
    n_loci = len({r[0] for r in molecule_rows})
    print(f"{len(molecule_rows)} molecules over {n_loci} loci -> {out_dir}/molecules.tsv")

    sample = Sample.from_dir(out_dir, args.mixture)
    try:
        model = StutterModel.from_tsv(args.stutter, config.stutter_band_sd)
        baseline = AmplificationBaseline.from_tsv(args.amplification)
    except BadInput as error:
        print(f"bad calibration table: {error}", file=sys.stderr)
        return EXIT_BAD_INPUT

    # a locus we expect to see but have no stutter row for is a gap in the calibration, not a
    # property of this sample - say so once at the top rather than per run
    gaps = sorted(set(baseline.shares) - set(model.ratios))
    if gaps:
        print(
            f"warning: {len(gaps)} loci have an amplification baseline but no stutter "
            f"calibration: {gaps}",
            file=sys.stderr,
        )

    # amplification QC: drop any locus that came in far below its own calibrated level, so a
    # failed amplification can't turn into a fake profile downstream
    dropped = baseline.dropouts(sample, config.min_amplification)
    if dropped:
        print(f"{len(dropped)} loci removed as amplification dropouts: {sorted(dropped)}")
        # the same denominator dropouts() decided with - depth over the loci the baseline knows,
        # taken once before the pops. dividing by every locus wrote a smaller share than the
        # decision used whenever the sample carried loci the calibration never measured
        total = max(
            sum(depth for locus, depth in sample.depth.items() if locus in baseline.shares), 1
        )
        for locus in sorted(dropped):
            share = sample.depth.get(locus, 0) / total
            status.append(
                (
                    locus,
                    "amplification_dropout",
                    f"share {share:.5f} vs expected {baseline.shares.get(locus, float('nan')):.5f}",
                )
            )
            sample.molecules.pop(locus, None)
            sample.depth.pop(locus, None)
            sample.informative.discard(locus)

    uncalibrated = drop_uncalibrated(sample, model, status, args.allow_uncalibrated)
    if uncalibrated and not args.allow_uncalibrated:
        print(f"{len(uncalibrated)} loci not called, no stutter calibration: {uncalibrated}")

    write_peeled(out_dir / "peeled.tsv", sample, model)
    print(f"peeled molecules -> {out_dir}/peeled.tsv")

    amelogenin_bed = args.amelogenin or f"{args.assets}/{DEFAULT_AMELOGENIN}"
    result = qc_from_bam(sample, model, config, f"{mixture_dir}/genome.bam", amelogenin_bed)
    counts = {
        "molecules": len(molecule_rows),
        "loci_with_molecules": n_loci,
        "loci_fitted": 0,
        "amplification_dropouts": len(dropped),
        "uncalibrated": len(uncalibrated),
    }
    inputs = {
        "config": args.config,
        "stutter": args.stutter,
        "amplification": args.amplification,
        "genome_bam": f"{mixture_dir}/genome.bam",
        # the panel decides which loci have a SNP axis at all and the bed decides which locus is
        # a Y, so a manifest without them cannot say what was run
        "panel": args.panel or f"{args.assets}/{DEFAULT_PANEL}",
        "db_bed": args.db_bed or f"{args.assets}/{DEFAULT_BED}",
        "amelogenin_bed": amelogenin_bed,
    }

    print(
        f"\ncontributors {result.n_contributors}  ({result.n_males} male, {result.n_females} female)"
    )
    if result.phi is None:
        # qc could not settle on a ratio. there are four ways here, and each gets its own
        # message, status row and exit code - phi can be None with two real contributors, and
        # calling that "less than 2 profiles" put a true two-person sample under the wrong exit
        n = result.n_contributors
        if n > 2:
            message, label = f"more than 2 profiles detected ({n})", "more_than_2_profiles"
            detail, code = f"{n} contributors detected", EXIT_UNSUPPORTED
        elif n == 2:
            message, label = "2 profiles detected but no usable mixture ratio", "no_usable_ratio"
            detail = "2 contributors, every ratio estimator returned nothing"
            code = EXIT_NO_RATIO
        elif n == 1:
            message, label = "less than 2 profiles detected (1)", "less_than_2_profiles"
            detail, code = "1 contributors detected", EXIT_SINGLE_SOURCE
        else:
            message, label = "no contributors detected", "no_data"
            detail, code = "0 contributors detected", EXIT_NO_DATA
        print(message)
        # every documented output gets written empty, with the same headers a successful run
        # uses, rather than leaving the directory half-populated. a reader finding no
        # minor_profile.tsv cannot tell a refused run from a crashed one, and a stale
        # assignments.tsv from an earlier run into the same --out would pass off old calls as
        # this one's.
        write_profile(out_dir / "major_profile.tsv", {}, {}, {})
        write_profile(out_dir / "minor_profile.tsv", {}, {}, {})
        write_possibilities(out_dir / "possibilities.tsv", {})
        write_assignments(out_dir / "assignments.tsv", {}, {}, {})
        status.append(("-", label, detail))
        write_locus_status(out_dir / "locus_status.tsv", status)
        write_manifest(out_dir / "run_manifest.json", args, config, result, inputs, counts)
        return code
    print(
        f"mixture ratio  major {result.phi:.2f} : minor {1 - result.phi:.2f}  [{result.ratio_source}]"
    )
    print(
        f"  y={result.y_ratio}  informative={result.informative_ratio}  depth={result.depth_ratio}"
    )

    # one fit per locus, and all four output files read off it
    fitted = Deconvolution(sample, model, config, result.phi, result.n_males, result.n_females)
    major, minor, major_method, minor_method = fitted.profiles()
    alternatives = fitted.possibilities()
    identities = fitted.identities()
    for who, profile, method in (
        ("major", major, major_method),
        ("minor", minor, minor_method),
    ):
        write_profile(
            out_dir / f"{who}_profile.tsv",
            profile,
            method,
            {locus: entry[who] for locus, entry in identities.items()},
        )
    write_possibilities(out_dir / "possibilities.tsv", alternatives, major_method, minor_method)
    write_assignments(
        out_dir / "assignments.tsv",
        fitted.assignments(),
        major_method,
        minor_method,
    )
    for locus in major:
        status.append(
            (locus, "called", f"major {major_method[locus]}, minor {minor_method[locus]}")
        )
    # the fit ran at this many loci; some of them write "." because the call was not unique
    counts["loci_fitted"] = len(major)
    counts["unresolved_major"] = sum(1 for v in major_method.values() if v == "unresolved")
    counts["unresolved_minor"] = sum(1 for v in minor_method.values() if v == "unresolved")
    write_locus_status(out_dir / "locus_status.tsv", status)
    write_manifest(out_dir / "run_manifest.json", args, config, result, inputs, counts)

    print(f"\nprofiles -> {out_dir}/major_profile.tsv, minor_profile.tsv")
    print(
        f"unresolved calls: {counts['unresolved_major']} major, {counts['unresolved_minor']} minor"
    )
    print(f"{len(alternatives)} loci with alternatives -> possibilities.tsv")
    print(f"per-allele molecule identities -> {out_dir}/assignments.tsv")
    print("per-locus status -> locus_status.tsv, provenance -> run_manifest.json")
    return EXIT_OK


if __name__ == "__main__":
    sys.exit(main())
