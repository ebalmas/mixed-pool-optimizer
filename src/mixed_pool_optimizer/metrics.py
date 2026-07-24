"""Scoring: per-cycle base balance and pairwise Hamming distance metrics."""
from __future__ import annotations

import itertools
from collections import Counter

BASES = "ACGT"


def hamming(a: str, b: str) -> int:
    return sum(x != y for x, y in zip(a, b))


def balance_metrics(items):
    """Weighted A/C/G/T balance at every I1 (i7) and I2 (i5) cycle.

    Each library contributes according to its 'weight' (its expected share of
    reads/clusters in the pool -- see ratios.py), not a flat 1 per library.
    Returns (worst_deviation, sum_squared_deviation, missing_base_events, rows).
    """
    worst_dev = 0.0
    sum_sq = 0.0
    missing = 0
    rows = []
    total_weight = sum(float(x.get("weight", 1.0)) for x in items) or 1.0
    n_cycles = len(items[0]["i7"]) if items else 0
    for read in ("i7", "i5"):
        for cycle in range(n_cycles):
            c = Counter()
            for x in items:
                c[x[read][cycle]] += float(x.get("weight", 1.0))
            freqs = {b: c[b] / total_weight for b in BASES}
            dev = max(abs(freqs[b] - 0.25) for b in BASES)
            worst_dev = max(worst_dev, dev)
            sum_sq += sum((freqs[b] - 0.25) ** 2 for b in BASES)
            missing += sum(c[b] == 0 for b in BASES)
            rows.append((read, cycle + 1, c["A"], c["C"], c["G"], c["T"], dev))
    return worst_dev, sum_sq, missing, rows


def distance_metrics(items):
    """Minimum/total pairwise Hamming distances across i7, i5 and combined index."""
    d7, d5, dc = [], [], []
    for a, b in itertools.combinations(items, 2):
        d7.append(hamming(a["i7"], b["i7"]))
        d5.append(hamming(a["i5"], b["i5"]))
        dc.append(hamming(a["i7"] + a["i5"], b["i7"] + b["i5"]))
    if not d7:
        return 0, 0, 0, 0
    return min(d7), min(d5), min(dc), sum(d7) + sum(d5)


def score(items):
    """Lower is better. Missing bases and poor per-cycle balance dominate;
    pairwise distances only break ties between otherwise-similar pools."""
    worst, sumsq, missing, _ = balance_metrics(items)
    min7, min5, minc, dtotal = distance_metrics(items)
    value = (missing * 1000 + worst * 100 + sumsq * 10
             - min(min7, min5) * 2 - minc * 0.5 - dtotal * 0.002)
    return value, (worst, sumsq, missing, min7, min5, minc, dtotal)
