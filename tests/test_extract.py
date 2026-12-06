import pytest

from bcscreen.extract import Element, ReadStructure, extract_element, find_with_mismatches
from bcscreen.fastq import QualityFilter, Read

L, R = "GACTACGTAGCA", "TCGAGCTAGGCT"
BC = "ACGTTGCAACGTTGCAAC"


def rd(seq):
    return Read("x", seq, "I" * len(seq))


def test_find_with_mismatches():
    assert find_with_mismatches("TTTACGTTT", "ACGT", 0) == 3
    assert find_with_mismatches("TTTACTTTT", "ACGT", 0) == -1
    assert find_with_mismatches("TTTACTTTT", "ACGT", 1) == 3


def test_fixed_mode():
    el = Element(read="R1", mode="fixed", start=2, length=4)
    assert extract_element(el, rd("NNACGTNN"))[0] == "ACGT"
    assert extract_element(el, rd("NNAC"))[2] == "read_too_short"


def test_flank_mode_with_stagger_and_flank_error():
    el = Element(mode="flank", left_flank=L, right_flank=R, length=18)
    for stagger in ("", "A", "ACG"):
        assert extract_element(el, rd(stagger + L + BC + R + "TTTT"))[0] == BC
    bad_left = L[:5] + ("A" if L[5] != "A" else "C") + L[6:]
    assert extract_element(el, rd(bad_left + BC + R))[0] == BC          # 1 mismatch allowed
    assert extract_element(el, rd("TTTTTTTTTTTT" + BC + R))[2] == "left_flank_not_found"


def test_flank_mode_keeps_indels():
    el = Element(mode="flank", left_flank=L, right_flank=R, length=18)
    assert extract_element(el, rd(L + BC[:-1] + R))[0] == BC[:-1]
    assert extract_element(el, rd(L + BC + "G" + R))[0] == BC + "G"
    assert extract_element(el, rd(L + BC[:10] + R))[2] == "barcode_length_out_of_range"


def test_single_flank_with_length():
    el = Element(mode="flank", left_flank=L, length=18)
    assert extract_element(el, rd("AC" + L + BC + "GG"))[0] == BC
    el = Element(mode="flank", right_flank=R, length=18)
    assert extract_element(el, rd("AC" + BC + R))[0] == BC


def test_structure_paired_and_failures():
    rs = ReadStructure(barcode=Element(mode="flank", left_flank=L, right_flank=R, length=18),
                       umi=Element(read="R2", start=0, length=6), quality=QualityFilter(min_mean_quality=20))
    assert rs.extract(rd(L + BC + R), rd("AAACCCGGG")) == (BC, "AAACCC", "")
    assert rs.extract(rd(L + BC + R), rd("AANCCCGGG"))[2] == "umi_n_in_region"
    low = Read("x", L + BC + R, "#" * (len(L) + 18 + len(R)))
    assert rs.extract(low, rd("AAACCCGGG"))[2] == "low_mean_quality"
    with pytest.raises(ValueError, match="R2"):
        rs.extract(rd(L + BC + R), None)


def test_element_validation():
    with pytest.raises(ValueError):
        Element(mode="fixed")
    with pytest.raises(ValueError):
        Element(mode="flank")
    with pytest.raises(ValueError):
        Element(read="R3", length=4)
