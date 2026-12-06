"""Extract barcode and UMI sequences from reads using a configurable read structure.

Two modes per element:

* ``fixed``: ``start`` and ``length`` on a given read (R1 or R2).
* ``flank``: located by constant flanking sequence(s). With ``left_flank`` and ``length`` the element is the
  ``length`` bases after the left flank. With both ``left_flank`` and ``right_flank`` the element is everything
  between them, so insertions and deletions in the barcode show up as a length change (and can be corrected by
  Levenshtein matching). Flanks are found exactly first, then allowing up to ``flank_mismatches`` substitutions.
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .fastq import QualityFilter, Read


@dataclass
class Element:
    read: str = "R1"            # "R1" or "R2"
    mode: str = "fixed"         # "fixed" or "flank"
    start: int = 0
    length: int | None = None
    left_flank: str = ""
    right_flank: str = ""
    flank_mismatches: int = 1
    max_length_change: int = 2  # flank mode with both flanks: allowed |observed - length|

    def __post_init__(self):
        self.read = self.read.upper()
        if self.read not in ("R1", "R2"):
            raise ValueError(f"read must be R1 or R2, got {self.read}")
        if self.mode not in ("fixed", "flank"):
            raise ValueError(f"mode must be 'fixed' or 'flank', got {self.mode}")
        if self.mode == "fixed" and not self.length:
            raise ValueError("fixed mode needs a length")
        if self.mode == "flank":
            if not self.left_flank and not self.right_flank:
                raise ValueError("flank mode needs left_flank and/or right_flank")
            if not (self.left_flank and self.right_flank) and not self.length:
                raise ValueError("flank mode with a single flank needs a length")
        self.left_flank = self.left_flank.upper()
        self.right_flank = self.right_flank.upper()


def find_with_mismatches(seq: str, motif: str, max_mm: int, start: int = 0) -> int:
    """Leftmost position >= start where ``motif`` matches ``seq`` with <= max_mm substitutions; -1 if none."""
    pos = seq.find(motif, start)
    if pos >= 0 or max_mm <= 0:
        return pos
    m = len(motif)
    for i in range(start, len(seq) - m + 1):
        mm = 0
        for a, b in zip(seq[i:i + m], motif):
            if a != b:
                mm += 1
                if mm > max_mm:
                    break
        else:
            return i
    return -1


def extract_element(el: Element, read: Read) -> tuple[str, str, str]:
    """Return (sequence, quality, failure_reason). Failure reason is '' on success."""
    seq, qual = read.seq, read.qual
    if el.mode == "fixed":
        end = el.start + el.length
        if end > len(seq):
            return "", "", "read_too_short"
        return seq[el.start:end], qual[el.start:end], ""
    # flank mode
    if el.left_flank:
        p = find_with_mismatches(seq, el.left_flank, el.flank_mismatches)
        if p < 0:
            return "", "", "left_flank_not_found"
        s = p + len(el.left_flank)
    else:
        s = None
    if el.right_flank:
        search_from = s if s is not None else 0
        q = find_with_mismatches(seq, el.right_flank, el.flank_mismatches, search_from)
        if q < 0:
            return "", "", "right_flank_not_found"
        if s is None:
            s = q - el.length
            if s < 0:
                return "", "", "read_too_short"
        if el.length and abs((q - s) - el.length) > el.max_length_change:
            return "", "", "barcode_length_out_of_range"
        if q <= s:
            return "", "", "barcode_length_out_of_range"
        return seq[s:q], qual[s:q], ""
    end = s + el.length
    if end > len(seq):
        return "", "", "read_too_short"
    return seq[s:end], qual[s:end], ""


@dataclass
class ReadStructure:
    barcode: Element
    umi: Element | None = None
    quality: QualityFilter = field(default_factory=QualityFilter)

    def extract(self, r1: Read, r2: Read | None = None) -> tuple[str, str, str]:
        """Return (barcode, umi, failure_reason). ``umi`` is '' when no UMI is configured."""
        reads = {"R1": r1, "R2": r2}
        for el in (self.barcode, self.umi):
            if el is not None and reads[el.read] is None:
                raise ValueError(f"read structure uses {el.read} but no {el.read} was given")
        for r in (r1, r2):
            if r is not None and not self.quality.read_ok(r):
                return "", "", "low_mean_quality"
        bc, bq, why = extract_element(self.barcode, reads[self.barcode.read])
        if why:
            return "", "", why
        ok, why = self.quality.region_ok(bc, bq)
        if not ok:
            return "", "", "barcode_" + why
        umi = ""
        if self.umi is not None:
            umi, uq, why = extract_element(self.umi, reads[self.umi.read])
            if why:
                return "", "", "umi_" + why
            ok, why = self.quality.region_ok(umi, uq)
            if not ok:
                return "", "", "umi_" + why
        return bc, umi, ""
