import pytest

from mixed_pool_optimizer.ratios import RatioConfig, parse_ratio_value, parse_named_ratio


def test_parse_ratio_value_plain():
    assert parse_ratio_value("2") == 2.0
    assert parse_ratio_value("0.5") == 0.5


def test_parse_ratio_value_fraction():
    assert parse_ratio_value("1/12") == pytest.approx(1 / 12)


def test_parse_ratio_value_invalid():
    with pytest.raises(ValueError):
        parse_ratio_value("not-a-number")
    with pytest.raises(ValueError):
        parse_ratio_value("1/0")


def test_parse_named_ratio():
    name, value = parse_named_ratio("SI-TT-D6=1")
    assert name == "SI-TT-D6"
    assert value == 1.0
    with pytest.raises(ValueError):
        parse_named_ratio("no-equals-sign")


def test_ratio_config_precedence():
    cfg = RatioConfig.from_cli(
        named_args=["GEX=1"],
        default_args={"10X": "1/12"},
    )
    # explicit name wins
    assert cfg.effective_weight("GEX", "10X", csv_weight=1.0) == 1.0
    # falls back to per-type default
    assert cfg.effective_weight("BC1", "10X", csv_weight=1.0) == pytest.approx(1 / 12)
    # falls back to the CSV weight when no override/default applies
    assert cfg.effective_weight("Other", "PIPseq", csv_weight=3.0) == 3.0
    # falls back to 1.0 when nothing at all is known
    assert cfg.effective_weight("Other", "PIPseq", csv_weight=None) == 1.0


def test_ratio_config_apply_mutates_items():
    cfg = RatioConfig.from_cli(named_args=["GEX=1"], default_args={"10X": "1/12"})
    items = [
        {"name": "GEX", "type": "10X", "weight": 1.0},
        {"name": "BC1", "type": "10X", "weight": 1.0},
        {"name": "BC2", "type": "10X", "weight": 1.0},
    ]
    cfg.apply(items)
    weights = {i["name"]: i["weight"] for i in items}
    assert weights["GEX"] == 1.0
    assert weights["BC1"] == pytest.approx(1 / 12)
    assert weights["BC2"] == pytest.approx(1 / 12)


def test_unused_names_warns_about_typos():
    cfg = RatioConfig.from_cli(named_args=["Typo-Name=1"], default_args={})
    unused = cfg.unused_names({"GEX", "BC1"})
    assert unused == ["Typo-Name"]


def test_duplicate_named_ratio_rejected():
    with pytest.raises(ValueError):
        RatioConfig.from_cli(named_args=["GEX=1", "GEX=2"], default_args={})
