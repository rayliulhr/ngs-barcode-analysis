import numpy as np
import pytest

from bcscreen.correct import BarcodeCorrector, brute_force_match, hamming, levenshtein, whitelist_collisions


def test_distances():
    assert hamming("ACGT", "ACGA") == 1
    with pytest.raises(ValueError):
        hamming("ACG", "ACGT")
    assert levenshtein("kitten", "sitting") == 3
    assert levenshtein("ACGT", "ACGT") == 0
    assert levenshtein("ACGT", "AGT") == 1
    assert levenshtein("AAAAAAAA", "TTTTTTTT", max_d=2) == 3


def _rand(rng, n, L):
    return ["".join(rng.choice(list("ACGT"), L)) for _ in range(n)]


def _mutate(rng, s, k):
    s = list(s)
    for _ in range(k):
        op = rng.integers(0, 3)
        i = int(rng.integers(0, len(s)))
        if op == 0:
            s[i] = rng.choice([b for b in "ACGT" if b != s[i]])
        elif op == 1:
            s.insert(i, rng.choice(list("ACGT")))
        elif len(s) > 1:
            del s[i]
    return "".join(s)


@pytest.mark.parametrize("metric,d", [("hamming", 1), ("hamming", 2), ("levenshtein", 1), ("levenshtein", 2)])
def test_index_matches_brute_force(metric, d):
    """Pigeonhole candidate search must give exactly the brute-force answer (incl. ambiguity)."""
    rng = np.random.default_rng(1)
    wl = list(dict.fromkeys(_rand(rng, 300, 8)))  # short barcodes -> many near neighbours and ties
    corr = BarcodeCorrector(wl, metric=metric, max_distance=d)
    for _ in range(800):
        base = wl[int(rng.integers(0, len(wl)))]
        q = _mutate(rng, base, int(rng.integers(0, 4))) if metric == "levenshtein" else \
            "".join(c if rng.random() > 0.15 else rng.choice(list("ACGT")) for c in base)
        a, b = corr.match(q), brute_force_match(q, wl, metric, d)
        assert (a.status, a.barcode, a.distance) == (b.status, b.barcode, b.distance), q


def test_statuses():
    wl = ["AAAAAAAA", "AAAATTTT", "AAAAAAAT"]
    c = BarcodeCorrector(wl, "hamming", 1)
    assert c.match("AAAATTTT").status == "exact"
    m = c.match("AAAATTTA")
    assert m.status == "corrected" and m.barcode == "AAAATTTT"
    assert c.match("AAAAAAAC").status == "ambiguous"  # 1 from AAAAAAAA and from AAAAAAAT
    assert c.match("CCCCCCCC").status == "unassigned"


def test_levenshtein_corrects_indel_hamming_does_not():
    wl = ["ACGTACGTACGTACGTAC", "TTGCATTGCAAGGCTTAA"]
    q = "ACGTACGACGTACGTAC"  # one deletion
    assert BarcodeCorrector(wl, "hamming", 1).match(q).status == "unassigned"
    m = BarcodeCorrector(wl, "levenshtein", 1).match(q)
    assert m.status == "corrected" and m.barcode == wl[0]


def test_collisions():
    wl = ["AAAAAAAA", "AAAAAATT", "CCCCCCCC"]
    pairs = whitelist_collisions(wl, "hamming", 1)
    assert pairs == [("AAAAAAAA", "AAAAAATT", 2)]
    assert whitelist_collisions(wl, "hamming", 0) == []
