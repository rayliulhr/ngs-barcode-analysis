"""Map observed barcodes to a whitelist (library design) with error correction.

Candidates are found with a pigeonhole index: each whitelist barcode is cut into ``max_distance + 1`` segments, and
any barcode within edit distance ``d`` of a query keeps at least one segment intact, shifted by at most ``d``
positions. Only those candidates are scored, so correction stays fast for libraries of 10^4-10^6 barcodes.

Each observed barcode gets one status:

* ``exact``: found in the whitelist.
* ``corrected``: one whitelist barcode is strictly closest and within ``max_distance``.
* ``ambiguous``: two or more whitelist barcodes tie for the closest distance (within ``max_distance``).
* ``unassigned``: nothing within ``max_distance``.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass


def hamming(a: str, b: str) -> int:
    if len(a) != len(b):
        raise ValueError("Hamming distance needs equal-length strings")
    return sum(x != y for x, y in zip(a, b))


def levenshtein(a: str, b: str, max_d: int | None = None) -> int:
    """Edit distance (substitutions, insertions, deletions). With ``max_d`` returns max_d + 1 once exceeded."""
    if abs(len(a) - len(b)) > (max_d if max_d is not None else 10**9):
        return max_d + 1
    if len(a) < len(b):
        a, b = b, a
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i] + [0] * len(b)
        for j, cb in enumerate(b, 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb))
        if max_d is not None and min(cur) > max_d:
            return max_d + 1
        prev = cur
    return prev[-1]


def _segments(n: int, k: int) -> list[tuple[int, int]]:
    """Split range(n) into k near-equal (start, end) segments."""
    bounds = [round(i * n / k) for i in range(k + 1)]
    return [(bounds[i], bounds[i + 1]) for i in range(k)]


@dataclass
class Match:
    barcode: str | None   # assigned whitelist barcode (None if ambiguous/unassigned)
    status: str           # exact / corrected / ambiguous / unassigned
    distance: int | None  # distance to the best whitelist barcode (None if unassigned)
    n_best: int = 0       # number of whitelist barcodes at the best distance


class BarcodeCorrector:
    def __init__(self, whitelist, metric: str = "hamming", max_distance: int = 1):
        if metric not in ("hamming", "levenshtein"):
            raise ValueError("metric must be 'hamming' or 'levenshtein'")
        self.metric = metric
        self.max_distance = int(max_distance)
        self.whitelist = list(dict.fromkeys(b.upper() for b in whitelist))
        self._set = set(self.whitelist)
        self._index: dict[tuple[int, int, str], list[int]] = defaultdict(list)
        self._segs: dict[int, list[tuple[int, int]]] = {}
        k = self.max_distance + 1
        for i, bc in enumerate(self.whitelist):
            L = len(bc)
            if L not in self._segs:
                self._segs[L] = _segments(L, k)
            for j, (s, e) in enumerate(self._segs[L]):
                self._index[(L, j, bc[s:e])].append(i)
        self._lengths = sorted(self._segs)
        self._cache: dict[str, Match] = {}

    def _candidates(self, q: str) -> set[int]:
        d = self.max_distance
        out: set[int] = set()
        if self.metric == "hamming":
            L = len(q)
            if L not in self._segs:
                return out
            for j, (s, e) in enumerate(self._segs[L]):
                out.update(self._index.get((L, j, q[s:e]), ()))
            return out
        for L in self._lengths:
            if abs(L - len(q)) > d:
                continue
            for j, (s, e) in enumerate(self._segs[L]):
                w = e - s
                for shift in range(-d, d + 1):
                    a = s + shift
                    if a < 0 or a + w > len(q):
                        continue
                    out.update(self._index.get((L, j, q[a:a + w]), ()))
        return out

    def distance(self, a: str, b: str) -> int:
        if self.metric == "hamming":
            return hamming(a, b)
        return levenshtein(a, b, self.max_distance)

    def match(self, q: str) -> Match:
        hit = self._cache.get(q)
        if hit is not None:
            return hit
        if q in self._set:
            m = Match(q, "exact", 0, 1)
        elif self.max_distance <= 0:
            m = Match(None, "unassigned", None, 0)
        else:
            best_d, best = self.max_distance + 1, []
            for i in self._candidates(q):
                c = self.whitelist[i]
                dist = self.distance(q, c)
                if dist < best_d:
                    best_d, best = dist, [c]
                elif dist == best_d:
                    best.append(c)
            if best_d > self.max_distance:
                m = Match(None, "unassigned", None, 0)
            elif len(best) > 1:
                m = Match(None, "ambiguous", best_d, len(best))
            else:
                m = Match(best[0], "corrected", best_d, 1)
        self._cache[q] = m
        return m


def whitelist_collisions(whitelist, metric: str = "hamming", max_distance: int = 1):
    """Pairs of whitelist barcodes close enough that correction could confuse them.

    With correction radius ``max_distance`` two barcodes are unsafe if their distance is <= 2 * max_distance
    (a read could sit at equal distance from both). Returns a list of (barcode_a, barcode_b, distance).
    """
    wl = list(dict.fromkeys(b.upper() for b in whitelist))
    radius = 2 * max_distance
    if radius == 0:
        return []
    corr = BarcodeCorrector(wl, metric=metric, max_distance=radius)
    pairs = []
    for i, a in enumerate(wl):
        for jdx in corr._candidates(a):
            if jdx <= i:
                continue
            b = wl[jdx]
            dist = hamming(a, b) if metric == "hamming" and len(a) == len(b) else levenshtein(a, b, radius)
            if dist <= radius:
                pairs.append((a, b, dist))
    return pairs


def brute_force_match(q: str, whitelist, metric: str, max_distance: int) -> Match:
    """Reference implementation used in tests: compares against every whitelist barcode."""
    best_d, best = max_distance + 1, []
    for c in whitelist:
        if metric == "hamming":
            if len(c) != len(q):
                continue
            dist = hamming(q, c)
        else:
            dist = levenshtein(q, c)
        if dist < best_d:
            best_d, best = dist, [c]
        elif dist == best_d:
            best.append(c)
    if best_d == 0:
        return Match(q, "exact", 0, 1)
    if best_d > max_distance:
        return Match(None, "unassigned", None, 0)
    if len(best) > 1:
        return Match(None, "ambiguous", best_d, len(best))
    return Match(best[0], "corrected", best_d, 1)


__all__ = ["hamming", "levenshtein", "BarcodeCorrector", "Match", "whitelist_collisions", "brute_force_match"]
