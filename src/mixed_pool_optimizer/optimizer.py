"""Search for well-balanced mixed-chemistry index pools.

Generalizes "fixed" indexes (an index that must be included) to all four
library types, and samples the rest at random for a fixed number of
iterations, keeping the best-scoring unique combinations seen so far.
"""
from __future__ import annotations

import random
from dataclasses import dataclass

from .loaders import LIBRARY_TYPES
from .metrics import score


@dataclass
class TypePool:
    """Everything the optimizer needs for one library type (e.g. '10X')."""
    label: str
    candidates: list
    n: int
    fixed_names: list

    def __post_init__(self):
        if self.n < 0 or self.n > len(self.candidates):
            raise ValueError(
                f"{self.label}: requested {self.n}, but {len(self.candidates)} "
                f"candidates are available"
            )
        by_name = {c["name"]: c for c in self.candidates}
        missing = [n for n in self.fixed_names if n not in by_name]
        if missing:
            raise ValueError(f"{self.label}: fixed names not found: {missing}")
        if len(set(self.fixed_names)) != len(self.fixed_names):
            raise ValueError(f"{self.label}: duplicate fixed names were supplied")
        if len(self.fixed_names) > self.n:
            raise ValueError(
                f"{self.label}: number of fixed indexes exceeds the requested count ({self.n})"
            )
        self.fixed = [by_name[n] for n in self.fixed_names]
        fixed_set = set(self.fixed_names)
        self.free = [c for c in self.candidates if c["name"] not in fixed_set]

    def n_free(self) -> int:
        return self.n - len(self.fixed)


def build_type_pools(data_by_type: dict, n_by_type: dict, fixed_by_type: dict) -> list[TypePool]:
    pools = []
    for lib_type in LIBRARY_TYPES:
        if lib_type not in data_by_type:
            continue
        pools.append(TypePool(
            label=lib_type,
            candidates=data_by_type[lib_type],
            n=n_by_type.get(lib_type, 0),
            fixed_names=fixed_by_type.get(lib_type, []),
        ))
    return pools


def search(pools: list[TypePool], iterations: int, top: int, seed: int):
    """Random search over unique combinations; keeps the `top` lowest-score pools.

    Returns a list of (score_value, metrics_tuple, items) sorted best-first.
    """
    total_n = sum(p.n for p in pools)
    if total_n < 2:
        raise ValueError("Pool must contain at least two libraries")

    rnd = random.Random(seed)
    best = []
    seen = set()
    all_candidates_by_key = {}
    for p in pools:
        for c in p.candidates:
            all_candidates_by_key[(c["type"], c["name"])] = c

    for _ in range(iterations):
        sampled = []
        for p in pools:
            sampled.extend(p.fixed)
            if p.n_free() > 0:
                sampled.extend(rnd.sample(p.free, p.n_free()))
        choice = tuple(sorted((x["type"], x["name"]) for x in sampled))
        if choice in seen:
            continue
        seen.add(choice)
        items = [all_candidates_by_key[key] for key in choice]
        if len(items) != total_n:
            continue
        val, met = score(items)
        rec = (val, met, items)
        if len(best) < top:
            best.append(rec)
            best.sort(key=lambda x: x[0])
        elif val < best[-1][0]:
            best[-1] = rec
            best.sort(key=lambda x: x[0])

    if not best:
        raise RuntimeError("No combinations evaluated")
    return best
