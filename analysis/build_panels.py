"""Build the flank SNP panels from their public sources, so the versions are citable.

Three files into assets/panels/, one row per locus, site and alt:

    gnomad_panel_hg38.tsv   gnomAD v4.1 genomes, global AF only
    1kgp_panel_hg38.tsv     1000 Genomes 30x GRCh38, with the five superpopulation AFs
    grand_panel_hg38.tsv    the merge the pipeline reads: global MAF only, plus a source
                            column saying which release each site came from

Sites are streamed remotely with bcftools range queries, so nothing is downloaded whole. SNVs
only - the pileup reads one base at a position, so an indel allele has nothing to match. Sites
inside the repeat are left out here the same way load_flank_snps drops them, and the 1000 Genomes
release has no chrY file, so the Y loci carry gnomAD sites alone.

    python analysis/build_panels.py --out assets/panels
"""

import argparse
import csv
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# the releases the report cites. bump these together with assets/README.md
GNOMAD = (
    "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/genomes/"
    "gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz"
)
KGP = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/"
    "working/20220422_3202_phased_SNV_INDEL_SV/"
    "1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
)
WINDOW = 2_000
POPS = ("AFR", "AMR", "EAS", "EUR", "SAS")
BASES = {"A", "C", "G", "T"}


def load_spans(db_bed):
    # locus -> (chrom, start, end), the bed's 0-based start kept as written
    spans = {}
    for line in Path(db_bed).read_text().splitlines():
        fields = line.split("\t")
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        spans[fields[3]] = (fields[0], int(fields[1]), int(fields[2]))
    return spans


def stream(url, region, fields, bcftools, cache):
    """Per-alt rows of `fields` from one remote range query, [] when the file has no such
    chromosome. Multi-allelic lines are split first so every row carries one alt and its own
    INFO values. `cache` is where bcftools drops the downloaded .tbi indexes - left to default
    they land in the working directory and end up committed."""
    fmt = "\\t".join("%" + f for f in fields) + "\\n"
    view = subprocess.run(
        [bcftools, "view", "-r", region, url],
        capture_output=True,
        text=True,
        cwd=cache,
    )
    if view.returncode != 0:
        if "No such file or directory" in view.stderr:
            return []
        raise RuntimeError(f"bcftools view failed on {url}: {view.stderr.strip()[:200]}")
    split = subprocess.run(
        [bcftools, "norm", "-m-", "--no-version"],
        input=view.stdout,
        capture_output=True,
        text=True,
    )
    query = subprocess.run(
        [bcftools, "query", "-f", fmt],
        input=split.stdout,
        capture_output=True,
        text=True,
    )
    return [line.split("\t") for line in query.stdout.splitlines()]


def snv_rows(rows, span, keep_filter=None):
    """(pos, rsid, ref, alt, afs) for the SNVs outside the repeat, keyed for the merge."""
    chrom, start, end = span
    out = {}
    for fields in rows:
        pos, rsid, ref, alt = int(fields[1]), fields[2], fields[3], fields[4]
        rest = fields[5:]
        if keep_filter is not None:
            if rest[0] != keep_filter:
                continue
            rest = rest[1:]
        if ref not in BASES or alt not in BASES:
            continue
        if start < pos <= end:  # inside the repeat, same rule as load_flank_snps
            continue
        try:
            afs = [float(x) for x in rest]
        except ValueError:
            continue  # a missing AF cannot be ranked against the MAF floor
        out[(pos, ref, alt)] = (rsid if rsid.startswith("rs") else ".", afs)
    return out


def distance(pos, span):
    # signed from the repeat edge: negative upstream of the first repeat base
    _chrom, start, end = span
    return pos - (start + 1) if pos <= start else pos - end


def fetch_locus(locus, span, bcftools, cache):
    chrom, start, end = span
    region = f"{chrom}:{max(1, start + 1 - WINDOW)}-{end + WINDOW}"
    gnomad = snv_rows(
        stream(
            GNOMAD.format(chrom=chrom),
            region,
            ("CHROM", "POS", "ID", "REF", "ALT", "FILTER", "INFO/AF"),
            bcftools,
            cache,
        ),
        span,
        keep_filter="PASS",
    )
    kgp_fields = ("CHROM", "POS", "ID", "REF", "ALT", "INFO/AF") + tuple(
        f"INFO/AF_{p}" for p in POPS
    )
    kgp = snv_rows(stream(KGP.format(chrom=chrom), region, kgp_fields, bcftools, cache), span)
    print(f"  {locus}: gnomad {len(gnomad)}, 1kgp {len(kgp)}", file=sys.stderr)
    return locus, span, gnomad, kgp


def maf(af):
    return min(af, 1.0 - af)


def write_panels(results, out_dir):
    out = Path(out_dir)
    gnomad_rows, kgp_rows, grand_rows = [], [], []
    for locus, span, gnomad, kgp in results:
        chrom = span[0]
        for (pos, ref, alt), (rsid, afs) in sorted(gnomad.items()):
            gnomad_rows.append(
                (
                    locus,
                    chrom,
                    pos,
                    rsid,
                    ref,
                    alt,
                    distance(pos, span),
                    abs(distance(pos, span)),
                    f"{afs[0]:g}",
                    f"{maf(afs[0]):g}",
                )
            )
        for (pos, ref, alt), (rsid, afs) in sorted(kgp.items()):
            kgp_rows.append(
                (
                    locus,
                    chrom,
                    pos,
                    rsid,
                    ref,
                    alt,
                    distance(pos, span),
                    abs(distance(pos, span)),
                    f"{afs[0]:g}",
                    f"{maf(afs[0]):g}",
                    *(f"{af:g}" for af in afs[1:]),
                )
            )
        for key in sorted(set(gnomad) | set(kgp)):
            pos, ref, alt = key
            source = (
                "both" if key in gnomad and key in kgp else "gnomad" if key in gnomad else "1kgp"
            )
            # gnomAD's frequency wins where both saw the site - 76,215 genomes against 3,202
            rsid, afs = gnomad.get(key) or kgp[key]
            if rsid == "." and key in kgp:
                rsid = kgp[key][0]
            grand_rows.append(
                (
                    locus,
                    chrom,
                    pos,
                    rsid,
                    ref,
                    alt,
                    distance(pos, span),
                    abs(distance(pos, span)),
                    source,
                    f"{afs[0]:g}",
                    f"{maf(afs[0]):g}",
                )
            )

    base = ("locus", "chr_hg38", "pos_hg38", "rsid", "ref", "alt", "dist_to_STR_bp", "abs_dist_bp")
    tables = (
        ("gnomad_panel_hg38.tsv", base + ("AF_global", "MAF_global"), gnomad_rows),
        (
            "1kgp_panel_hg38.tsv",
            base + ("AF_global", "MAF_global") + tuple(f"AF_{p}" for p in POPS),
            kgp_rows,
        ),
        ("grand_panel_hg38.tsv", base + ("source", "AF_global", "MAF_global"), grand_rows),
    )
    for name, header, rows in tables:
        with open(out / name, "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
        print(f"{out / name}: {len(rows)} rows")


def main():
    parser = argparse.ArgumentParser(prog="build-panels", description=__doc__.splitlines()[0])
    parser.add_argument("--db-bed", default="assets/database/DB.bed")
    parser.add_argument("--out", default="assets/panels")
    parser.add_argument("--bcftools", default="bcftools")
    parser.add_argument("--workers", type=int, default=6)
    args = parser.parse_args()

    spans = load_spans(args.db_bed)
    print(f"{len(spans)} loci, window +/-{WINDOW} bp", file=sys.stderr)
    with tempfile.TemporaryDirectory() as cache, ThreadPoolExecutor(args.workers) as pool:
        results = list(
            pool.map(
                lambda item: fetch_locus(item[0], item[1], args.bcftools, cache),
                sorted(spans.items()),
            )
        )
    write_panels(results, args.out)


if __name__ == "__main__":
    main()
