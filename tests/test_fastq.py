import bz2
import gzip

import pytest

from bcscreen.fastq import QualityFilter, Read, read_fastq, read_pairs, write_fastq


def _recs(n, prefix="r"):
    return [Read(f"{prefix}{i}", "ACGTACGTAC", "IIIIIIIIII") for i in range(n)]


def test_plain_and_gzip_roundtrip(tmp_path):
    reads = _recs(5)
    write_fastq(tmp_path / "a.fastq", reads)
    write_fastq(tmp_path / "a.fastq.gz", reads)
    assert list(read_fastq(tmp_path / "a.fastq")) == reads
    assert list(read_fastq(tmp_path / "a.fastq.gz")) == reads
    with open(tmp_path / "a.fastq.gz", "rb") as fh:
        assert fh.read(2) == b"\x1f\x8b"


def test_gzip_detected_by_content_not_name(tmp_path):
    p = tmp_path / "x.fq"
    with gzip.open(p, "wt") as fh:
        fh.write("@a desc\nacgt\n+\nIIII\n")
    (r,) = list(read_fastq(p))
    assert r.name == "a" and r.seq == "ACGT"


def test_malformed_raises(tmp_path):
    p = tmp_path / "bad.fastq"
    p.write_text("@a\nACGT\n+\nIII\n")
    with pytest.raises(ValueError, match="lengths differ"):
        list(read_fastq(p))
    p.write_text("a\nACGT\n+\nIIII\n")
    with pytest.raises(ValueError, match="malformed"):
        list(read_fastq(p))


def test_pairs_and_sync_check(tmp_path):
    write_fastq(tmp_path / "r1.fq", [Read(f"q{i}/1", "AC", "II") for i in range(3)])
    write_fastq(tmp_path / "r2.fq", [Read(f"q{i}/2", "GT", "II") for i in range(3)])
    assert len(list(read_pairs(tmp_path / "r1.fq", tmp_path / "r2.fq"))) == 3
    write_fastq(tmp_path / "r2b.fq", [Read(f"z{i}", "GT", "II") for i in range(3)])
    with pytest.raises(ValueError, match="out of sync"):
        list(read_pairs(tmp_path / "r1.fq", tmp_path / "r2b.fq"))
    write_fastq(tmp_path / "r2c.fq", [Read(f"q{i}", "GT", "II") for i in range(2)])
    with pytest.raises(ValueError, match="fewer reads"):
        list(read_pairs(tmp_path / "r1.fq", tmp_path / "r2c.fq"))


def test_quality_filter():
    qf = QualityFilter(min_mean_quality=20, min_region_quality=10, max_n=0)
    assert qf.read_ok(Read("a", "ACGT", "IIII"))          # Q40
    assert not qf.read_ok(Read("a", "ACGT", "####"))      # Q2
    assert qf.region_ok("ACGT", "IIII") == (True, "")
    assert qf.region_ok("ACNT", "IIII") == (False, "n_in_region")
    assert qf.region_ok("ACGT", "II#I") == (False, "low_region_quality")


def test_bzip2(tmp_path):
    p = tmp_path / "x.fq.bz2"
    with bz2.open(p, "wt") as fh:
        fh.write("@a\nACGT\n+\nIIII\n@b\nGGGG\n+\nIIII\n")
    assert [r.seq for r in read_fastq(p)] == ["ACGT", "GGGG"]
