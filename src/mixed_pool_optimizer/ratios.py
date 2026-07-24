"""Sequencing-depth ratios ("how many reads relative to each other").

Every library candidate carries a `weight` used by metrics.balance_metrics as
its share of clusters/reads at each index cycle. By default every library
loaded from a CSV gets weight=1 (or whatever its own 'weight' column says).

This module lets a run override those weights to match an actual sequencing
plan, e.g.: "the GEX library is pooled/read at ratio 1, each feature-barcode
library is pooled/read at ratio 1:12 relative to GEX".

Precedence when computing the *effective* weight of a candidate named X of
library type T:
    1. an explicit  --ratio X=VALUE          (highest priority)
    2. a per-type default --<type>-default-ratio VALUE
    3. the 'weight' column already loaded from that library's input CSV
    4. 1.0

VALUE accepts plain numbers ("0.5", "2") or simple fractions ("1/12").
"""
from __future__ import annotations

from dataclasses import dataclass, field


def parse_ratio_value(raw: str) -> float:
    raw = raw.strip()
    if "/" in raw:
        num, _, den = raw.partition("/")
        try:
            return float(num) / float(den)
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(f"Invalid ratio fraction {raw!r}") from exc
    try:
        return float(raw)
    except ValueError as exc:
        raise ValueError(f"Invalid ratio value {raw!r}") from exc


def parse_named_ratio(raw: str) -> tuple[str, float]:
    """Parse a 'NAME=VALUE' CLI argument."""
    if "=" not in raw:
        raise ValueError(f"--ratio expects NAME=VALUE, got {raw!r}")
    name, _, value = raw.partition("=")
    name = name.strip()
    if not name:
        raise ValueError(f"--ratio has an empty name in {raw!r}")
    return name, parse_ratio_value(value)


@dataclass
class RatioConfig:
    """Resolved ratio configuration for a whole run."""

    named: dict[str, float] = field(default_factory=dict)          # name -> ratio
    default_by_type: dict[str, float] = field(default_factory=dict)  # type -> ratio

    @classmethod
    def from_cli(cls, named_args, default_args: dict[str, str | None]):
        """named_args: iterable of raw 'NAME=VALUE' strings (argparse action='append').
        default_args: {'10X': raw_or_None, 'PIPseq': raw_or_None, ...}
        """
        named = {}
        for raw in named_args or []:
            name, value = parse_named_ratio(raw)
            if name in named:
                raise ValueError(f"--ratio was given twice for {name!r}")
            named[name] = value
        default_by_type = {}
        for lib_type, raw in (default_args or {}).items():
            if raw is not None:
                default_by_type[lib_type] = parse_ratio_value(raw)
        return cls(named=named, default_by_type=default_by_type)

    def effective_weight(self, name: str, lib_type: str, csv_weight: float) -> float:
        if name in self.named:
            return self.named[name]
        if lib_type in self.default_by_type:
            return self.default_by_type[lib_type]
        return csv_weight if csv_weight is not None else 1.0

    def apply(self, items: list[dict]) -> None:
        """Mutate item['weight'] in place for every candidate using the
        precedence rules above. Call this once per library-type list right
        after loading, before fixing/sampling."""
        for x in items:
            x["weight"] = self.effective_weight(x["name"], x["type"], x.get("weight"))

    def unused_names(self, all_candidate_names: set[str]) -> list[str]:
        """Names given to --ratio that don't match any loaded candidate --
        almost always a typo, surfaced so the CLI can warn about it."""
        return sorted(n for n in self.named if n not in all_candidate_names)
