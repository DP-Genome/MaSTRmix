"""classify has to fail loudly - a run that classified nothing used to finish and exit 0.

The SAM reading is tested by handing _classify_locus the lines directly. None of what it decides
(which records to skip, where the CE comes from, what an unmapped read becomes) needs an aligner
to decide it, and running one in a test would only make the test slow and machine-dependent.

_remap does need subprocesses, but still no aligner: its decisions are about exit codes, pipes
and truncation, so stub shell scripts on PATH stand in for samtools and minimap2.
"""

import io
import os
import shutil

import pytest

from mastrmix import loci
from mastrmix.read_prep.classify import (
    _classify_locus,
    _feed_unique,
    _remap,
    _stderr_text,
    classify,
    load_structure_types,
)


class Config:
    threads = 1


class FakeSink:
    def __init__(self):
        self.written = []

    def write(self, text):
        self.written.append(text)

    def close(self):
        pass


def fastq(*names):
    return io.StringIO("".join(f"@{n}\nACGT\n+\n!!!!\n" for n in names))


@pytest.fixture
def aligner_on_path(monkeypatch):
    """Say samtools and minimap2 are installed without needing them to be.

    classify checks for both before doing anything, so on a machine without them every test below
    got the tool-check error rather than the one it was asking about. CI has no aligner, so the
    bams test was failing there while passing locally.
    """
    monkeypatch.setattr(shutil, "which", lambda name: f"/usr/bin/{name}")


def iso_with(tmp_path, *loci_names, mix="C1_P3"):
    """An iso dir holding an empty bam per locus, named the way classify globs for them."""
    iso = tmp_path / "iso"
    iso.mkdir(exist_ok=True)
    for locus in loci_names:
        (iso / f"{locus}_{mix}.bam_alignment.sorted.bam").write_bytes(b"")
    return str(iso)


def test_no_matching_bams_raises_instead_of_producing_an_empty_run(tmp_path, aligner_on_path):
    # when the glob matched nothing we got rows=[] and skipped=[], so no warning either, and
    # then a clean exit
    (tmp_path / "iso").mkdir()
    with pytest.raises(RuntimeError, match="no per-locus reads found"):
        classify(str(tmp_path / "iso"), str(tmp_path), "C1_P3", Config())


def test_a_missing_aligner_is_reported_before_anything_else(tmp_path, monkeypatch):
    monkeypatch.setattr(shutil, "which", lambda name: None)
    with pytest.raises(RuntimeError, match="samtools is not installed"):
        classify(str(tmp_path), str(tmp_path), "C1_P3", Config())


def test_an_excluded_locus_is_written_down_rather_than_just_missing(
    tmp_path, aligner_on_path, monkeypatch
):
    # one locus has to classify, or the no-reads raise swallows status before it is returned
    excluded = sorted(loci.EXCLUDE)[0]
    iso = iso_with(tmp_path, excluded, "VWA")
    (tmp_path / "VWA.fa").write_text("")
    monkeypatch.setattr(
        "mastrmix.read_prep.classify._classify_locus",
        lambda locus, *rest, **kw: iter([(locus, "r1", "contig", "16", "Terminal_TAGA")]),
    )
    _, status = classify(iso, str(tmp_path), "C1_P3", Config())
    assert (excluded, "excluded", "on the exclude list") in status


def test_a_locus_with_no_reference_is_skipped_with_a_reason(tmp_path, aligner_on_path, capsys):
    # no fasta means the locus cannot be classified at all. it used to vanish from the output
    # with nothing said, which reads the same as a locus that simply had no reads.
    iso = iso_with(tmp_path, "AUT0")
    with pytest.raises(RuntimeError, match="produced no reads"):
        classify(iso, str(tmp_path), "C1_P3", Config())
    assert "no_reference_fasta" in capsys.readouterr().err


def test_duplicate_reads_are_dropped_before_the_aligner():
    # the iso bams carry every read twice, and dropping the copy after minimap2 had aligned it
    # meant half the work was for nothing
    sink, stats = FakeSink(), {"unique": 0, "duplicate": 0, "truncated": 0}
    _feed_unique(fastq("r1", "r2", "r1", "r3", "r2"), sink, stats)
    assert stats == {"unique": 3, "duplicate": 2, "truncated": 0}
    assert [text.splitlines()[0] for text in sink.written] == ["@r1", "@r2", "@r3"]


def test_a_truncated_final_record_is_flagged_not_fed_onwards():
    sink, stats = FakeSink(), {"unique": 0, "duplicate": 0, "truncated": 0}
    _feed_unique(io.StringIO("@r1\nACGT\n+\n!!!!\n@r2\nACGT\n"), sink, stats)
    assert stats["unique"] == 1
    assert stats["truncated"] == 1
    assert [text.splitlines()[0] for text in sink.written] == ["@r1"]


STRUCTURES = {
    "VWA_CE16_[TAGA]11_[CAGA]4_[TAGA]1": "Terminal_TAGA",
    "TH01_CE9.3_[AATG]6_[ATG]1_[AATG]3": "ATG_interruption",
}


def sam(*records):
    """SAM lines from (read_id, flag, contig) triples, with the two header lines a real one has."""
    lines = ["@HD\tVN:1.6\n", "@SQ\tSN:VWA_CE16_[TAGA]11_[CAGA]4_[TAGA]1\tLN:300\n"]
    return lines + [
        f"{name}\t{flag}\t{contig}\t1\t60\t100M\t*\t0\t0\t*\t*\n" for name, flag, contig in records
    ]


def rows(*records, structures=None):
    return list(
        _classify_locus(
            "VWA", "unused.bam", "unused.fa", 1, structures or STRUCTURES, {}, lines=sam(*records)
        )
    )


def test_a_mapped_read_carries_its_length_and_its_structure():
    contig = "VWA_CE16_[TAGA]11_[CAGA]4_[TAGA]1"
    assert rows(("r1", 0, contig)) == [("VWA", "r1", contig, "16", "Terminal_TAGA")]


def test_a_decimal_ce_survives_the_contig_name():
    # TH01's 9.3 is a real allele, and a CE regex that stopped at the dot would call it 9
    contig = "TH01_CE9.3_[AATG]6_[ATG]1_[AATG]3"
    assert rows(("r1", 0, contig))[0][3] == "9.3"


def test_a_contig_with_no_structure_row_is_unclassified_not_dropped():
    # losing the read would quietly shrink the locus; naming it lets locus_status say so
    assert rows(("r1", 0, "VWA_CE16_[TAGA]99"))[0][4] == "Unclassified"


def test_an_unmapped_read_is_kept_with_no_contig():
    assert rows(("r1", 4, "*")) == [("VWA", "r1", "*", "", "Unmapped")]


def test_secondary_and_supplementary_alignments_are_skipped():
    # one read must contribute one row, or a read that maps several ways votes several times
    contig = "VWA_CE16_[TAGA]11_[CAGA]4_[TAGA]1"
    got = rows(("r1", 0, contig), ("r1", 0x100, contig), ("r1", 0x800, contig))
    assert [r[1] for r in got] == ["r1"]


def test_header_lines_are_not_read_as_records():
    assert rows() == []


def test_a_truncated_sam_record_raises_instead_of_being_skipped():
    # a short line means the aligner died mid-write, and carrying on would silently lose reads
    with pytest.raises(RuntimeError, match="truncated SAM record"):
        list(_classify_locus("VWA", "b", "r", 1, STRUCTURES, {}, lines=["r1\t0\n"]))


def test_an_unreadable_flag_raises():
    with pytest.raises(RuntimeError, match="unreadable SAM flag"):
        list(_classify_locus("VWA", "b", "r", 1, STRUCTURES, {}, lines=["r1\tnotaflag\tcontig\n"]))


def test_structure_types_are_keyed_the_way_a_contig_is_named(tmp_path):
    (tmp_path / "VWA_Structure_Variant.tsv").write_text(
        "Locus\tFull_Motif\tCE\tSTRUCTURE_TYPE\tAnnotation\n"
        "VWA\t[TAGA]11_[CAGA]4_[TAGA]1\t16\tTerminal_TAGA\t.\n"
        "VWA\tshort_row\n"
    )
    loaded = load_structure_types(str(tmp_path))
    assert loaded == {"VWA_CE16_[TAGA]11_[CAGA]4_[TAGA]1": "Terminal_TAGA"}


def test_stderr_text_survives_a_missing_handle_and_bytes():
    assert _stderr_text(None) == ""
    assert _stderr_text(io.BytesIO(b"  minimap2 fell over  ")) == "minimap2 fell over"


class ExplodingSink:
    """A sink that fails on the second write, the way a full disk (or any non-pipe OSError) does."""

    def __init__(self):
        self.writes = 0

    def write(self, text):
        self.writes += 1
        if self.writes > 1:
            raise OSError("no space left on device")

    def close(self):
        pass


def test_a_feeder_failure_is_recorded_rather_than_lost_on_the_thread():
    # _feed_unique runs on a thread, so anything it raises disappears: the thread dies, the
    # caller sees a short stream and the locus is reported classified with whatever got through
    sink, stats = ExplodingSink(), {"unique": 0, "duplicate": 0, "truncated": 0}
    _feed_unique(fastq("r1", "r2", "r3"), sink, stats)
    assert "no space left" in stats["error"]


class BrokenPipeSink(FakeSink):
    """A sink whose reader is gone, the way a dead aligner's stdin is."""

    def write(self, text):
        raise BrokenPipeError


def test_a_dead_aligner_pipe_is_not_recorded_as_a_feeder_error():
    # recording it as well would have _remap blame the feeder for the aligner's death
    sink, stats = BrokenPipeSink(), {"unique": 0, "duplicate": 0, "truncated": 0}
    _feed_unique(fastq("r1", "r2"), sink, stats)
    assert "error" not in stats


def test_a_clean_feed_records_no_error():
    sink, stats = FakeSink(), {"unique": 0, "duplicate": 0, "truncated": 0}
    _feed_unique(fastq("r1", "r2"), sink, stats)
    assert not stats.get("error")


@pytest.fixture
def stub_tools(tmp_path, monkeypatch):
    """A fake samtools or minimap2 first on PATH, so _remap spawns it instead of the real one."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    monkeypatch.setenv("PATH", f"{bindir}:{os.environ['PATH']}")

    def stub(name, script):
        path = bindir / name
        path.write_text(f"#!/bin/sh\n{script}\n")
        path.chmod(0o755)

    return stub


def fresh_stats():
    return {"unique": 0, "duplicate": 0, "truncated": 0}


def test_remap_pipes_deduped_reads_through_the_aligner(tmp_path, stub_tools):
    # cat as the aligner: what comes back is exactly what the feeder let through
    reads = tmp_path / "reads.fastq"
    reads.write_text(fastq("r1", "r1", "r2").getvalue())
    stub_tools("samtools", f"cat {reads}")
    stub_tools("minimap2", "cat")
    stats = fresh_stats()
    got = list(_remap("any.bam", "any.fa", 1, stats))
    assert "".join(got) == fastq("r1", "r2").getvalue()
    assert stats == {"unique": 2, "duplicate": 1, "truncated": 0}


def test_a_minimap2_that_dies_mid_stream_reports_its_exit_and_stderr(tmp_path, stub_tools):
    reads = tmp_path / "reads.fastq"
    reads.write_text(fastq("r1", "r2").getvalue())
    stub_tools("samtools", f"cat {reads}")
    stub_tools("minimap2", "head -n 1\necho 'boom' >&2\nexit 3")
    remap = _remap("any.bam", "any.fa", 1, fresh_stats())
    # the stream comes first; the death is only known, and raised, once it ends
    assert next(remap) == "@r1\n"
    with pytest.raises(RuntimeError, match=r"minimap2 failed on any\.fa \(exit 3\): boom"):
        list(remap)


def test_a_samtools_failure_is_reported_even_after_a_clean_alignment(tmp_path, stub_tools):
    # a clean minimap2 exit must not mask the upstream failure
    reads = tmp_path / "reads.fastq"
    reads.write_text(fastq("r1").getvalue())
    stub_tools("samtools", f"cat {reads}\necho 'bam is corrupt' >&2\nexit 2")
    stub_tools("minimap2", "cat")
    with pytest.raises(RuntimeError, match=r"samtools fastq failed on any\.bam \(exit 2\): bam"):
        list(_remap("any.bam", "any.fa", 1, fresh_stats()))


def test_a_fastq_stream_ending_mid_record_fails_the_locus(tmp_path, stub_tools):
    reads = tmp_path / "reads.fastq"
    reads.write_text(fastq("r1").getvalue() + "@r2\nACGT\n")
    stub_tools("samtools", f"cat {reads}")
    stub_tools("minimap2", "cat")
    with pytest.raises(RuntimeError, match="ended mid-record"):
        list(_remap("any.bam", "any.fa", 1, fresh_stats()))


def test_a_binary_missing_at_spawn_time_becomes_a_plain_runtime_error(tmp_path, monkeypatch):
    # classify's which check normally runs first; _remap on its own still has to explain itself
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(RuntimeError, match="could not start the aligner"):
        list(_remap("any.bam", "any.fa", 1, fresh_stats()))
