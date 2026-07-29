"""classify has to fail loudly - a run that classified nothing used to finish and exit 0."""

import pytest

from mixmastr.stages.classify import _feed_unique, classify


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
    import io

    return io.StringIO("".join(f"@{n}\nACGT\n+\n!!!!\n" for n in names))


def test_no_matching_bams_raises_instead_of_producing_an_empty_run(tmp_path):
    # when the glob matched nothing I got rows=[] and skipped=[], so no warning either, and
    # then a clean exit
    (tmp_path / "iso").mkdir()
    with pytest.raises(RuntimeError, match="no per-locus reads found"):
        classify(str(tmp_path / "iso"), str(tmp_path), "C1_P3", Config())


def test_duplicate_reads_are_dropped_before_the_aligner():
    # the iso bams carry every read twice, and dropping the copy after minimap2 had aligned it
    # meant half the work was for nothing
    sink, stats = FakeSink(), {"unique": 0, "duplicate": 0, "truncated": 0}
    _feed_unique(fastq("r1", "r2", "r1", "r3", "r2"), sink, stats)
    assert stats == {"unique": 3, "duplicate": 2, "truncated": 0}
    assert [text.splitlines()[0] for text in sink.written] == ["@r1", "@r2", "@r3"]


def test_a_truncated_final_record_is_flagged_not_fed_onwards():
    import io

    sink, stats = FakeSink(), {"unique": 0, "duplicate": 0, "truncated": 0}
    _feed_unique(io.StringIO("@r1\nACGT\n+\n!!!!\n@r2\nACGT\n"), sink, stats)
    assert stats["unique"] == 1
    assert stats["truncated"] == 1
