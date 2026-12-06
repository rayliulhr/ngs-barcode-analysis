from collections import Counter

import pytest

from bcscreen.umi import count_molecules, dedup_barcodes, directional_groups

UMIS = {"AAAA": 100, "AAAT": 10, "AATT": 4, "TTTT": 50, "TTTA": 30}


def test_directional_rule():
    groups = directional_groups(UMIS)
    # AAAT (10) is absorbed by AAAA (100 >= 2*10-1); AATT (4) by AAAT (10 >= 7);
    # TTTA (30) is NOT absorbed by TTTT (50 < 59), so it stays a separate molecule.
    assert sorted(sorted(g) for g in groups) == [["AAAA", "AAAT", "AATT"], ["TTTA"], ["TTTT"]]
    assert groups[0][0] == "AAAA"


def test_methods():
    assert count_molecules(UMIS, "unique") == 5
    assert count_molecules(UMIS, "directional") == 3
    assert count_molecules(UMIS, "none") == 194
    with pytest.raises(ValueError):
        count_molecules(UMIS, "cluster")


def test_two_mismatch_umis_are_separate():
    assert count_molecules({"AAAA": 10, "AATT": 1}, "directional") == 2


def test_dedup_barcodes_and_top_group():
    c = Counter({("BC1", u): n for u, n in UMIS.items()})
    c[("BC2", "GGGG")] = 7
    mol, reads, top = dedup_barcodes(c, "directional")
    assert mol == {"BC1": 3, "BC2": 1}
    assert reads == {"BC1": 194, "BC2": 7}
    assert top["BC1"] == 114
