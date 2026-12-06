"""UMI deduplication: turn reads per (barcode, UMI) into molecule counts per barcode.

Methods:

* ``none``: molecules = reads (no UMI).
* ``unique``: every distinct UMI is one molecule. Sequencing errors in the UMI inflate the count.
* ``directional``: a simplified version of the UMI-tools method (Smith, Heger & Sudbery, Genome Res. 2017).
  UMI *a* absorbs UMI *b* when they differ at one position and ``count(a) >= 2 * count(b) - 1``. Starting from
  the most abundant UMI, each node and everything reachable along those directed edges forms one molecule.
"""

from __future__ import annotations

from collections import Counter

_BASES = "ACGTN"


def _neighbors(u: str):
    for i, c in enumerate(u):
        pre, post = u[:i], u[i + 1:]
        for b in _BASES:
            if b != c:
                yield pre + b + post


def directional_groups(umi_counts: dict[str, int]) -> list[list[str]]:
    """Group UMIs (with read counts) into molecules; returns a list of groups, the first UMI of each is its root."""
    order = sorted(umi_counts, key=lambda u: (-umi_counts[u], u))
    seen: set[str] = set()
    groups = []
    for root in order:
        if root in seen:
            continue
        seen.add(root)
        group, stack = [root], [root]
        while stack:
            a = stack.pop()
            ca = umi_counts[a]
            for b in _neighbors(a):
                cb = umi_counts.get(b)
                if cb is None or b in seen:
                    continue
                if ca >= 2 * cb - 1:
                    seen.add(b)
                    group.append(b)
                    stack.append(b)
        groups.append(group)
    return groups


def count_molecules(umi_counts: dict[str, int], method: str = "directional") -> int:
    if method == "none":
        return int(sum(umi_counts.values()))
    if method == "unique":
        return len(umi_counts)
    if method == "directional":
        return len(directional_groups(umi_counts))
    raise ValueError(f"unknown UMI method {method!r}")


def dedup_barcodes(bc_umi_reads: dict[tuple[str, str], int], method: str = "directional"):
    """From {(barcode, umi): reads} return (molecules per barcode, reads per barcode, max reads in one molecule).

    The last value is the largest group (in reads) per barcode; a very large share of a barcode's reads in one
    molecule is the signature of a PCR jackpot.
    """
    per_bc: dict[str, Counter] = {}
    for (bc, umi), n in bc_umi_reads.items():
        per_bc.setdefault(bc, Counter())[umi] += n
    mol, reads, top = {}, {}, {}
    for bc, uc in per_bc.items():
        reads[bc] = int(sum(uc.values()))
        if method == "directional":
            groups = directional_groups(uc)
            mol[bc] = len(groups)
            top[bc] = max(sum(uc[u] for u in g) for g in groups)
        else:
            mol[bc] = count_molecules(uc, method)
            top[bc] = max(uc.values())
    return mol, reads, top
