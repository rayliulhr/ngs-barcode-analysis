"""Streaming FASTQ / FASTQ.gz reading (single- and paired-end) with per-read quality filters."""

from __future__ import annotations

import bz2
import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, NamedTuple


class Read(NamedTuple):
    name: str
    seq: str
    qual: str


def _open(path: str | Path):
    path = str(path)
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="ascii")
    if magic == b"BZ":
        return bz2.open(path, "rt", encoding="ascii")
    return open(path, "rt", encoding="ascii")


def read_fastq(path: str | Path) -> Iterator[Read]:
    """Yield reads one at a time. Plain, gzip or bzip2 input (detected from the file, not the name).

    Raises ValueError on a malformed record (missing '@' / '+', or sequence and quality of unequal length).
    """
    with _open(path) as fh:
        lineno = 0
        while True:
            header = fh.readline()
            if not header:
                return
            seq = fh.readline().rstrip("\r\n")
            plus = fh.readline()
            qual = fh.readline().rstrip("\r\n")
            lineno += 4
            if not header.startswith("@") or not plus.startswith("+"):
                raise ValueError(f"{path}: malformed FASTQ record ending at line {lineno}")
            if len(seq) != len(qual):
                raise ValueError(f"{path}: sequence and quality lengths differ at line {lineno}")
            yield Read(header[1:].rstrip("\r\n").split()[0], seq.upper(), qual)


def read_pairs(r1: str | Path, r2: str | Path) -> Iterator[tuple[Read, Read]]:
    """Yield (R1, R2) pairs; checks that read names agree (ignoring /1, /2 suffixes)."""
    it2 = read_fastq(r2)
    for a in read_fastq(r1):
        try:
            b = next(it2)
        except StopIteration:
            raise ValueError(f"{r2} has fewer reads than {r1}") from None
        na, nb = a.name, b.name
        if na.endswith(("/1", "/2")):
            na, nb = na[:-2], nb[:-2] if nb.endswith(("/1", "/2")) else nb
        if na != nb:
            raise ValueError(f"read names out of sync: {a.name} vs {b.name}")
        yield a, b
    if next(it2, None) is not None:
        raise ValueError(f"{r2} has more reads than {r1}")


def phred(qual: str, offset: int = 33) -> list[int]:
    return [ord(c) - offset for c in qual]


@dataclass
class QualityFilter:
    """Per-read filters. A read fails if its mean Phred is below ``min_mean_quality``.

    ``min_region_quality`` and ``max_n`` are applied to the extracted barcode/UMI regions
    (see :mod:`bcscreen.extract`), where errors matter most.
    """

    min_mean_quality: float = 20.0
    min_region_quality: int = 10
    max_n: int = 0
    offset: int = 33

    def read_ok(self, read: Read) -> bool:
        if not read.qual:
            return False
        q = read.qual.encode("ascii")
        return (sum(q) / len(q) - self.offset) >= self.min_mean_quality

    def region_ok(self, seq: str, qual: str) -> tuple[bool, str]:
        if seq.count("N") > self.max_n:
            return False, "n_in_region"
        if qual and min(qual.encode("ascii")) - self.offset < self.min_region_quality:
            return False, "low_region_quality"
        return True, ""


def write_fastq(path: str | Path, reads, compress: bool | None = None) -> None:
    path = str(path)
    if compress is None:
        compress = path.endswith(".gz")
    opener = (lambda p: gzip.open(p, "wt", encoding="ascii", compresslevel=6)) if compress else (
        lambda p: open(p, "wt", encoding="ascii"))
    with opener(path) as fh:
        for r in reads:
            fh.write(f"@{r.name}\n{r.seq}\n+\n{r.qual}\n")
