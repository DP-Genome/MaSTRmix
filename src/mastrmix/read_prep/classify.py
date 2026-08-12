"""Classify each read by its repeat structure.

For one locus we take the reads that were binned to it, remap them to that locus's per-CE
reference fasta, and read the structure variant off whichever contig each read lands on.
The contig name encodes the CE (repeat count) and the motif, so the mapping gives us both
the length and the structure type of the allele the read came from.
"""

import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading

from mastrmix import loci
from mastrmix.io import BadInput

# how the upstream binning tool names a per-locus bam. the locus is whatever precedes this.
ISO_PATTERN = "_{mix}.bam_alignment.sorted.bam"


def load_structure_types(loci_dir):
    # contig name -> structure type, read from every locus's *_Structure_Variant.tsv
    structures = {}
    for path in glob.glob(loci_dir + "/*_Structure_Variant.tsv"):
        with open(path) as handle:
            header = next(handle, None)
            if header is not None and not header.startswith("Locus\t"):
                # skipping the first line blind would eat a data row from a headerless file
                raise BadInput(f"{path}: expected a 'Locus' header row, got {header[:40]!r}")
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                if len(fields) < 4:
                    continue  # short or blank line, skip it
                locus, motif, ce, kind = fields[:4]
                structures[f"{locus}_CE{ce}_{motif}"] = kind
    return structures


def _stderr_text(handle):
    # stderr goes to a temp file rather than a pipe: minimap2 is chatty, and a pipe nobody drains
    # while the SAM is still streaming out of stdout will fill up and deadlock the run
    if handle is None:
        return ""
    handle.seek(0)
    data = handle.read()
    if isinstance(data, bytes):
        data = data.decode(errors="replace")
    return data.strip()[-2000:]


def _feed_unique(source, sink, stats):
    """Pump samtools' fastq into minimap2, dropping a read the second time it turns up.

    The iso bams carry every read twice. Dropping the copy after minimap2 had already aligned it
    is half the alignment done for nothing, and it is less safe: if the two records ever
    disagreed, minimap2's output order decided which structure the read got.
    """
    seen = set()
    try:
        while True:
            header = source.readline()
            if not header:
                break
            record = [header] + [source.readline() for _ in range(3)]
            if not all(record):
                stats["truncated"] += 1
                break  # a half-written final record, don't feed the aligner a broken one
            name = header[1:].split(maxsplit=1)
            name = name[0] if name else ""
            if name in seen:
                stats["duplicate"] += 1
                continue
            seen.add(name)
            stats["unique"] += 1
            sink.write("".join(record))
    except (BrokenPipeError, ValueError):
        pass  # the aligner died; the returncode check downstream reports why
    except BaseException as error:  # noqa: BLE001
        # anything else on this thread would otherwise disappear: the thread dies, the caller
        # sees a short stream, and the locus is reported classified with whatever got through.
        # record it so _remap can raise on the main thread instead.
        stats["error"] = f"{type(error).__name__}: {error}"
    finally:
        try:
            sink.close()
        except (BrokenPipeError, OSError):
            pass


def _remap(bam, ref, threads, stats):
    # samtools fastq <bam> | dedup | minimap2 -ax map-ont <ref> -, as two processes with a python
    # filter in between (no shell). stderr is captured to temp files so a tool that falls over can
    # say why instead of losing the reads quietly - and so neither can block on a full pipe.
    fastq = align = None
    err_fastq, err_align = tempfile.TemporaryFile(), tempfile.TemporaryFile()
    try:
        try:
            fastq = subprocess.Popen(
                ["samtools", "fastq", bam], stdout=subprocess.PIPE, stderr=err_fastq, text=True
            )
            align = subprocess.Popen(
                ["minimap2", "-ax", "map-ont", "-t", str(threads), ref, "-"],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                stderr=err_align,
                text=True,
            )
        except FileNotFoundError as missing:
            raise BadInput(f"could not start the aligner ({missing}); is it on PATH?") from missing

        feeder = threading.Thread(
            target=_feed_unique, args=(fastq.stdout, align.stdin, stats), daemon=True
        )
        feeder.start()
        yield from align.stdout
        feeder.join()
        align.wait()
        # if the aligner died the feeder stopped reading, and samtools is still sitting on a full
        # pipe with nowhere to put the rest. closing the read end gives it EPIPE so it can exit;
        # without this the wait below never returns and the run hangs instead of reporting why.
        try:
            fastq.stdout.close()
        except OSError:
            pass
        fastq.wait()

        # only now, once the reads are all out, check that nothing failed on the way. the
        # feeder speaks first: when it dies, samtools loses its reader and exits on SIGPIPE,
        # and reporting that exit buried the cause the feeder recorded
        if stats.get("error"):
            raise BadInput(f"the read feeder failed on {bam}: {stats['error']}")
        if align.returncode != 0:
            raise BadInput(
                f"minimap2 failed on {ref} (exit {align.returncode}): {_stderr_text(err_align)}"
            )
        if fastq.returncode != 0:
            raise BadInput(
                f"samtools fastq failed on {bam} (exit {fastq.returncode}): "
                f"{_stderr_text(err_fastq)}"
            )
        if stats["truncated"]:
            raise BadInput(f"samtools fastq output ended mid-record on {bam}")
    finally:
        # if we leave early (an exception, or the caller stops consuming) don't strand the
        # processes holding a pipe open
        for process in (align, fastq):
            if process is not None and process.poll() is None:
                process.kill()
                process.wait()
        err_fastq.close()
        err_align.close()


def _classify_locus(locus, bam, ref, threads, structures, stats, lines=None):
    """Read the aligner's SAM and turn each primary record into a row.

    `lines` is the SAM to read. It defaults to running the aligner, which is what the pipeline
    wants; a test passes the lines in directly, since none of the decisions below need a
    subprocess to make.
    """
    if lines is None:
        lines = _remap(bam, ref, threads, stats)
    for line in lines:
        if not line or line[0] == "@":
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            raise BadInput(f"truncated SAM record from minimap2 on {ref}: {line[:80]!r}")
        try:
            flag = int(parts[1])
        except ValueError as bad:
            raise BadInput(f"unreadable SAM flag from minimap2 on {ref}: {bad}") from bad
        if flag & 0x100 or flag & 0x800:  # secondary / supplementary alignment
            continue
        read_id = parts[0]
        if flag & 0x4:  # unmapped
            contig, ce, kind = "*", "", "Unmapped"
        else:
            contig = parts[2]
            match = re.search(r"_CE([0-9.]+)", contig)
            ce = match.group(1) if match else ""
            kind = structures.get(contig, "Unclassified")
        yield locus, read_id, contig, ce, kind


def classify(iso_dir, loci_dir, mix, config, pattern=ISO_PATTERN):
    """Remap every locus's reads and return (rows, status).

    rows are (locus, read_id, contig, CE, structure). status is one (locus, state, detail) per
    locus we looked at, so a locus that gave nothing is written down instead of just being missing.
    Before this a run that classified nothing finished the same way as one that worked.
    """
    # check the tools exist first, otherwise every locus would "fail" the same confusing way
    for tool in ("samtools", "minimap2"):
        if shutil.which(tool) is None:
            raise BadInput(f"{tool} is not installed or not on PATH")

    structures = load_structure_types(loci_dir)
    suffix = pattern.format(mix=mix)
    bams = sorted(glob.glob(f"{iso_dir}/*{suffix}"))
    if not bams:
        raise RuntimeError(f"no per-locus reads found: nothing in {iso_dir} matches *{suffix}")

    rows = []
    status = []
    duplicates = 0
    for bam in bams:
        locus = os.path.basename(bam).removesuffix(suffix)
        if loci.is_excluded(locus):
            status.append((locus, "excluded", "on the exclude list"))
            continue
        ref = f"{loci_dir}/{locus}.fa"
        if not os.path.exists(ref):
            status.append((locus, "no_reference_fasta", ref))
            continue
        stats = {"unique": 0, "duplicate": 0, "truncated": 0}
        try:
            # buffer the locus before committing it: _remap only learns the aligner died once the
            # stream ends, and half a locus's reads already merged into rows would be invisible
            local = list(_classify_locus(locus, bam, ref, config.threads, structures, stats))
        except (RuntimeError, ValueError, IndexError, OSError) as error:
            # keep going with the other loci, but say out loud which one we lost and why
            status.append((locus, "aligner_failed", str(error)))
            continue
        duplicates += stats["duplicate"]
        rows.extend(local)
        status.append((locus, "classified", f"{len(local)} reads"))

    failed = [entry for entry in status if entry[1] in ("no_reference_fasta", "aligner_failed")]
    if failed:
        print(f"warning: skipped {len(failed)} loci during classify:", file=sys.stderr)
        for locus, state, detail in failed:
            print(f"  - {locus}: {state}: {detail}", file=sys.stderr)
    if duplicates:
        print(f"dropped {duplicates} duplicate read records before alignment")
    if not rows:
        raise RuntimeError(
            f"classify produced no reads from {len(bams)} per-locus bams in {iso_dir}"
        )
    return rows, status
