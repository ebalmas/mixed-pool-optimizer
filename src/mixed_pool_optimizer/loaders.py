"""CSV loaders for each supported library chemistry.

Every loader returns a list of dicts with at least these keys:
    type          -- one of the LIBRARY_TYPES below
    architecture  -- human-readable read-architecture label (documentation only)
    name          -- unique candidate/index name for this library type
    i7, i5        -- final 10 bp index sequences used for scoring
    weight        -- baseline sequencing-depth weight (default 1.0, overridable
                      by the ratio system in ratios.py)

Parse libraries additionally carry i7_8/i5_8 (the original 8 bp indexes) and
well (plate position).
"""
from __future__ import annotations

import csv
from pathlib import Path

DNA = set("ACGT")

LIBRARY_TYPES = ["10X", "PIPseq", "Parse_WT", "Parse_EC"]


def rc(seq: str) -> str:
    """Reverse complement of an A/C/G/T string."""
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def validate(seq: str, n: int, label: str) -> str:
    seq = seq.strip().upper()
    if len(seq) != n or set(seq) - DNA:
        raise ValueError(f"{label}: expected {n} bp A/C/G/T, got {seq!r}")
    return seq


def load_10x(path: Path):
    """10x Genomics dual-index CSV: index_name, index(i7), index2_workflow_b(i5)[, weight]."""
    out = []
    with Path(path).open(newline="") as f:
        for r in csv.DictReader(f):
            out.append({
                "type": "10X",
                "architecture": "kit-specific / unchanged",
                "name": r["index_name"],
                "i7": validate(r["index(i7)"], 10, r["index_name"] + " i7"),
                "i5": validate(r["index2_workflow_b(i5)"], 10, r["index_name"] + " i5"),
                "weight": float(r.get("weight") or 1),
            })
    return out


def load_pipseq(path: Path):
    """PIPseq CSV: name, i7_10bp, i5_workflow_b_10bp[, weight]. Lines with a '#' name are skipped."""
    out = []
    with Path(path).open(newline="") as f:
        for r in csv.DictReader(f):
            if not r.get("name") or r["name"].startswith("#"):
                continue
            out.append({
                "type": "PIPseq",
                "architecture": "kit-specific / unchanged",
                "name": r["name"],
                "i7": validate(r["i7_10bp"], 10, r["name"] + " i7"),
                "i5": validate(r["i5_workflow_b_10bp"], 10, r["name"] + " i5"),
                "weight": float(r.get("weight") or 1),
            })
    return out


def load_parse(path: Path, kind: str, i7_extra: str, i5_extra: str,
               i7_where: str = "prefix", i5_where: str = "prefix",
               i5_column: str = "i5_index_reverse_complement"):
    """Parse Biosciences WT/EC CSV with 8 bp indexes extended to 10 bp.

    kind must be 'Parse_WT' or 'Parse_EC'; it only sets the documented
    read-architecture label and does not change the scoring math.
    """
    out = []
    with Path(path).open(newline="") as f:
        for r in csv.DictReader(f):
            name = r["Index name"]
            i7_8 = validate(r["i7_index"], 8, name + " i7")
            i5_8 = validate(r[i5_column], 8, name + " i5")
            i7 = (i7_extra + i7_8) if i7_where == "prefix" else (i7_8 + i7_extra)
            i5 = (i5_extra + i5_8) if i5_where == "prefix" else (i5_8 + i5_extra)
            architecture = "TruSeq R1 / TruSeq R2" if kind == "Parse_WT" else "Nextera R1 / TruSeq R2"
            out.append({
                "type": kind,
                "architecture": architecture,
                "name": name,
                "well": r.get("well_position", ""),
                "i7_8": i7_8,
                "i5_8": i5_8,
                "i7": validate(i7, 10, name + " extended i7"),
                "i5": validate(i5, 10, name + " extended i5"),
                "weight": float(r.get("weight") or 1),
            })
    return out
