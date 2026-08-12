"""Build two-person mixtures from single-source runs, at whatever ratios you ask for.

Every read is already aligned twice over: once to the genome, and once to the per-locus references
the pipeline reads. A mixture has to keep those two views agreeing, or a read appears in one and
not the other. samtools view -s picks reads by hashing the read name, so the same seed and fraction
select the same reads from both files without any read list being passed around. That is what makes
this cheap, and it is what the original mixtures were built with.

Two stages. Pooling merges a sample's replicate barcodes into one genome bam and one bam per locus,
tagged with a read group so a mixture can always be taken apart again; it is cached, so it happens
once. Mixing then subsamples each component to its share of the target depth and merges.

Nothing here knows the names of any samples or loci. The barcode-to-sample map and the mixture
spec are files you pass in.

    python analysis/build_mixtures.py \
        --sources  <dir of BARCODE_prepped.bam> \
        --iso      <dir of LOCUS_BARCODE_prepped.bam_alignment.sorted.bam> \
        --samples  analysis/samples.tsv \
        --spec     analysis/mixtures.tsv \
        --out      input/mixtures
"""

import argparse
import glob
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

ISO_SUFFIX = ".bam_alignment.sorted.bam"


def run(command):
    """samtools, with its stderr kept so a failure says what went wrong rather than just exiting."""
    done = subprocess.run(command, capture_output=True, text=True)
    if done.returncode != 0:
        raise RuntimeError(f"{' '.join(command[:3])} failed: {done.stderr.strip()[-400:]}")
    return done.stdout


def read_count(bam):
    # mapped primary reads: 0x904 drops secondary, supplementary and unmapped. idxstats counted
    # records instead, and the samples differ a lot in how many extra alignments they carry (96807
    # secondary in Promega2800M against 34144 in ControlDNA007), so dividing a target in reads by a
    # count in records thinned each component by its own multi-mapping burden and skewed the ratio.
    return int(run(["samtools", "view", "-c", "-F", "0x904", str(bam)]).strip())


def _header(handle):
    # the first line that is not a comment is the header; a tsv people hand-edit tends to grow
    # a note at the top, and reading that as the header loses every column
    for line in handle:
        if line.strip() and not line.startswith("#"):
            return {name: i for i, name in enumerate(line.rstrip("\n").split("\t"))}
    return {}


def load_samples(path):
    """{sample: [barcode, ...]} from a two-column tsv, so no sample name is baked into the code."""
    out = defaultdict(list)
    with open(path) as handle:
        col = _header(handle)
        if "barcode" not in col or "sample" not in col:
            raise SystemExit(f"{path} needs 'barcode' and 'sample' columns, got {sorted(col)}")
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            out[fields[col["sample"]]].append(fields[col["barcode"]])
    return dict(out)


def load_spec(path):
    """[(name, [(sample, ratio), ...]), ...] - one mixture per line, components after the name."""
    mixtures = []
    for line in open(path):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        name, *components = line.split()
        parts = []
        for component in components:
            sample, _sep, ratio = component.partition(":")
            if not ratio:
                raise SystemExit(f"{path}: component {component!r} is not sample:ratio")
            parts.append((sample, float(ratio)))
        mixtures.append((name, parts))
    return mixtures


def _locus_names(iso_dir, barcodes):
    # the union over the sample's barcodes, the way mix() unions over components: a replicate
    # with zero reads at a locus writes no bam, and reading the list off the first barcode
    # alone dropped that locus from the pool for everyone
    names = set()
    for barcode in barcodes:
        for p in glob.glob(f"{iso_dir}/*_{barcode}_prepped{ISO_SUFFIX}"):
            names.add(Path(p).name.split(f"_{barcode}_prepped")[0])
    return sorted(names)


def pool(sample, barcodes, sources, iso_dir, pooled_dir):
    """Merge one sample's barcodes into a genome bam and a bam per locus.

    Built under a .building name and renamed into place after the last merge, so the cache
    check on genome.bam can only ever see a finished pool. genome.bam lands before the iso
    merges, and caching on it directly let an interrupted build pass for a complete one.

    The read group is what lets a finished mixture be split back into the people who went into it,
    which is worth having when a result looks strange.
    """
    out = pooled_dir / sample
    genome = out / "genome.bam"
    if genome.exists():
        return out
    if out.exists():
        shutil.rmtree(out)  # a pool without its genome bam is a partial from the old layout
    building = pooled_dir / f"{sample}.building"
    if building.exists():
        shutil.rmtree(building)  # a previous crash left it behind; start clean
    building.mkdir(parents=True)

    parts = [Path(sources) / f"{barcode}_prepped.bam" for barcode in barcodes]
    missing = [str(p) for p in parts if not p.exists()]
    if missing:
        raise SystemExit(f"{sample}: no prepped bam for {missing}")
    _merge_tagged(parts, building / "genome.bam", sample)

    loci = _locus_names(iso_dir, barcodes)
    if not loci:
        raise SystemExit(f"no per-locus bams for {sample}'s barcodes in {iso_dir}")
    (building / "iso").mkdir(exist_ok=True)
    for locus in loci:
        parts = [
            Path(iso_dir) / f"{locus}_{barcode}_prepped{ISO_SUFFIX}"
            for barcode in barcodes
            if (Path(iso_dir) / f"{locus}_{barcode}_prepped{ISO_SUFFIX}").exists()
        ]
        if parts:
            _merge_tagged(parts, building / "iso" / f"{locus}.bam", sample)
    building.rename(out)
    print(
        f"  pooled {sample}: {len(barcodes)} barcodes, {len(loci)} loci, {read_count(genome)} reads"
    )
    return out


def _merge_tagged(parts, target, sample):
    # one barcode needs a plain copy: samtools merge refuses a single input
    staged = target.with_suffix(".staged.bam")
    if len(parts) == 1:
        shutil.copy(parts[0], staged)
    else:
        run(["samtools", "merge", "-f", "-o", str(staged), *[str(p) for p in parts]])
    run(
        [
            "samtools",
            "addreplacerg",
            "-r",
            f"ID:{sample}",
            "-r",
            f"SM:{sample}",
            "-o",
            str(target),
            str(staged),
        ]
    )
    staged.unlink()
    run(["samtools", "index", str(target)])


def mix(name, components, pooled, out_dir, depth, seed):
    """Write one mixture: genome bam plus a per-locus bam per the pipeline's naming."""
    total_ratio = sum(ratio for _sample, ratio in components)
    fractions = {}
    for sample, ratio in components:
        want = depth * ratio / total_ratio
        have = read_count(pooled[sample] / "genome.bam")
        if want > have:
            print(f"  {name}: {sample} wants {want:.0f} but has {have}, taking all of it")
        fractions[sample] = min(1.0, want / have) if have else 0.0

    target = out_dir / name
    (target / "iso").mkdir(parents=True, exist_ok=True)
    _subsample_merge(
        [(pooled[s] / "genome.bam", fractions[s]) for s, _r in components],
        target / "genome.bam",
        seed,
    )

    loci = sorted({p.stem for s, _r in components for p in (pooled[s] / "iso").glob("*.bam")})
    for locus in loci:
        parts = [
            (pooled[s] / "iso" / f"{locus}.bam", fractions[s])
            for s, _r in components
            if (pooled[s] / "iso" / f"{locus}.bam").exists()
        ]
        if parts:
            _subsample_merge(parts, target / "iso" / f"{locus}_{name}{ISO_SUFFIX}", seed)
    reads = read_count(target / "genome.bam")
    shares = " ".join(f"{s}={fractions[s]:.3f}" for s, _r in components)
    print(f"  {name}: {reads} reads, {len(loci)} loci, fractions {shares}")


def _subsample_merge(parts, target, seed):
    # the seed's integer part is what makes the pick reproducible, and identical across the genome
    # bam and the per-locus bams, since samtools hashes the read name rather than counting rows
    staged = []
    for source, fraction in parts:
        piece = target.with_suffix(f".{len(staged)}.bam")
        if fraction >= 1.0:
            shutil.copy(source, piece)
        else:
            run(
                [
                    "samtools",
                    "view",
                    "-b",
                    "-s",
                    f"{seed}.{int(fraction * 1e6):06d}",
                    "-o",
                    str(piece),
                    str(source),
                ]
            )
        staged.append(piece)
    if len(staged) == 1:
        shutil.move(staged[0], target)
    else:
        run(["samtools", "merge", "-f", "-o", str(target), *[str(p) for p in staged]])
        for piece in staged:
            piece.unlink()
    run(["samtools", "index", str(target)])


def main():
    parser = argparse.ArgumentParser(
        prog="build-mixtures",
        description="build two-person mixtures at given ratios from single-source runs",
    )
    parser.add_argument("--sources", required=True, help="dir of <barcode>_prepped.bam")
    parser.add_argument("--iso", required=True, help="dir of <locus>_<barcode>_prepped bams")
    parser.add_argument("--samples", required=True, help="tsv mapping barcode to sample")
    parser.add_argument("--spec", required=True, help="one mixture per line: name sample:ratio ...")
    parser.add_argument("--out", required=True, help="where the mixtures go")
    parser.add_argument(
        "--pooled", help="where per-sample pools are cached (default <out>/../pooled)"
    )
    parser.add_argument("--depth", type=int, default=300_000, help="target reads per mixture")
    parser.add_argument("--seed", type=int, default=42, help="subsampling seed")
    args = parser.parse_args()

    if shutil.which("samtools") is None:
        print("samtools is not on PATH", file=sys.stderr)
        sys.exit(1)

    samples = load_samples(args.samples)
    mixtures = load_spec(args.spec)
    out_dir = Path(args.out)
    pooled_dir = Path(args.pooled) if args.pooled else out_dir.parent / "pooled"

    wanted = {sample for _name, parts in mixtures for sample, _ratio in parts}
    unknown = sorted(wanted - set(samples))
    if unknown:
        raise SystemExit(f"spec asks for {unknown}, which the samples file does not define")

    print(f"pooling {len(wanted)} samples into {pooled_dir}")
    pooled = {
        sample: pool(sample, samples[sample], args.sources, args.iso, pooled_dir)
        for sample in sorted(wanted)
    }

    print(f"\nbuilding {len(mixtures)} mixtures into {out_dir} at depth {args.depth}")
    for name, components in mixtures:
        mix(name, components, pooled, out_dir, args.depth, args.seed)


if __name__ == "__main__":
    main()
