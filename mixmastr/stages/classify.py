"""Classify each read by its repeat structure.

For one locus I take the reads that were binned to it, remap them to that locus's per-CE
reference fasta, and read the structure variant off whichever contig each read lands on.
The contig name encodes the CE (repeat count) and the motif, so the mapping tells me both
the length and the structure type of the allele the read came from.
"""

import glob
import os
import re
import shutil
import subprocess
import sys

from mixmastr import loci


def load_structure_types(loci_dir):
    # contig name -> structure type, read from every locus's *_Structure_Variant.tsv
    structures = {}
    for path in glob.glob(loci_dir + "/*_Structure_Variant.tsv"):
        with open(path) as handle:
            next(handle)
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 4:
                    continue  # short or blank line, skip it
                locus, motif, ce, kind = fields[:4]
                structures[f"{locus}_CE{ce}_{motif}"] = kind
    return structures


def _stderr_text(stream):
    # subprocess stderr can come back as bytes or str depending on text mode; normalise it
    if stream is None:
        return ""
    data = stream.read()
    if isinstance(data, bytes):
        data = data.decode(errors="replace")
    return data.strip()


def _remap(bam, ref, threads):
    # samtools fastq <bam> | minimap2 -ax map-ont <ref> -, as two piped processes (no shell).
    # I keep stderr this time so that if a tool falls over I can show why instead of losing
    # the reads quietly.
    try:
        fastq = subprocess.Popen(
            ["samtools", "fastq", bam],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        align = subprocess.Popen(
            ["minimap2", "-ax", "map-ont", "-t", str(threads), ref, "-"],
            stdin=fastq.stdout,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    except FileNotFoundError as missing:
        raise RuntimeError(f"could not start the aligner ({missing}); is it on PATH?") from missing

    fastq.stdout.close()  # hand the pipe to minimap2 so samtools sees SIGPIPE if minimap2 dies
    yield from align.stdout
    align.wait()
    fastq.wait()

    # only now, once the reads are all out, check that nothing failed on the way
    if align.returncode != 0:
        raise RuntimeError(
            f"minimap2 failed on {ref} (exit {align.returncode}): {_stderr_text(align.stderr)}"
        )
    if fastq.returncode not in (0, None):
        raise RuntimeError(
            f"samtools fastq failed on {bam} (exit {fastq.returncode}): {_stderr_text(fastq.stderr)}"
        )


def _classify_locus(locus, bam, ref, threads, structures):
    seen = set()
    for line in _remap(bam, ref, threads):
        if line[0] == "@":
            continue
        parts = line.split("\t")
        flag = int(parts[1])
        if flag & 0x100 or flag & 0x800:  # secondary / supplementary alignment
            continue
        read_id = parts[0]
        if read_id in seen:  # the iso BAMs carry every record twice, only keep the first
            continue
        seen.add(read_id)
        if flag & 0x4:  # unmapped
            contig, ce, kind = "*", "", "Unmapped"
        else:
            contig = parts[2]
            match = re.search(r"_CE([0-9.]+)", contig)
            ce = match.group(1) if match else ""
            kind = structures.get(contig, "Unclassified")
        yield locus, read_id, contig, ce, kind


def classify(iso_dir, loci_dir, mix, config):
    """Remap every locus's reads and return rows of (locus, read_id, contig, CE, structure).

    A locus that can't be remapped (missing reference, aligner error) is skipped with a
    warning rather than silently dropped, so I never lose a locus without noticing."""
    # check the tools exist first, otherwise every locus would "fail" the same confusing way
    for tool in ("samtools", "minimap2"):
        if shutil.which(tool) is None:
            raise RuntimeError(f"{tool} is not installed or not on PATH")

    structures = load_structure_types(loci_dir)
    bams = sorted(glob.glob(f"{iso_dir}/*_{mix}.bam_alignment.sorted.bam"))
    rows = []
    skipped = []
    for bam in bams:
        locus = os.path.basename(bam).replace(f"_{mix}.bam_alignment.sorted.bam", "")
        if locus in loci.EXCLUDE:
            continue
        ref = f"{loci_dir}/{locus}.fa"
        if not os.path.exists(ref):
            skipped.append((locus, "no reference fasta"))
            continue
        try:
            rows.extend(_classify_locus(locus, bam, ref, config.threads, structures))
        except RuntimeError as error:
            # keep going with the other loci, but say out loud which one we lost and why
            skipped.append((locus, str(error)))

    if skipped:
        print(f"warning: skipped {len(skipped)} loci during classify:", file=sys.stderr)
        for locus, reason in skipped:
            print(f"  - {locus}: {reason}", file=sys.stderr)
    return rows
