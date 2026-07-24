from pathlib import Path

import pytest

from mixed_pool_optimizer.loaders import load_10x, load_pipseq, load_parse, validate, rc

EXAMPLES = Path(__file__).resolve().parent.parent / "examples"


def test_validate_ok():
    assert validate("acgt", 4, "x") == "ACGT"


def test_validate_rejects_wrong_length():
    with pytest.raises(ValueError):
        validate("ACG", 4, "x")


def test_validate_rejects_non_dna():
    with pytest.raises(ValueError):
        validate("ACGN", 4, "x")


def test_rc():
    assert rc("ACGT") == "ACGT"  # palindrome under RC
    assert rc("AACG") == "CGTT"


def test_load_10x():
    items = load_10x(EXAMPLES / "10x_TT_Set_A.csv")
    assert len(items) == 96
    assert all(x["type"] == "10X" for x in items)
    assert all(len(x["i7"]) == 10 and len(x["i5"]) == 10 for x in items)
    assert all(x["weight"] == 1.0 for x in items)


def test_load_pipseq():
    items = load_pipseq(EXAMPLES / "pipseq_selected_template.csv")
    assert len(items) == 8
    assert all(x["type"] == "PIPseq" for x in items)


def test_load_parse_wt_and_ec_extend_to_10bp():
    wt = load_parse(EXAMPLES / "parse_WT_8bp.csv", "Parse_WT", "AT", "GT")
    ec = load_parse(EXAMPLES / "parse_EC_8bp.csv", "Parse_EC", "AT", "GT")
    assert all(len(x["i7"]) == 10 for x in wt)
    assert all(x["i7"].startswith("AT") for x in wt)
    assert all(x["architecture"] == "TruSeq R1 / TruSeq R2" for x in wt)
    assert all(x["architecture"] == "Nextera R1 / TruSeq R2" for x in ec)
