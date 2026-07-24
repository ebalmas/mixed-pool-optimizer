#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from . import loaders
from .loaders import validate
from .metrics import balance_metrics
from .optimizer import build_type_pools, search
from .ratios import RatioConfig
from .version import __version__


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="mixed-pool-optimize",
        description=(
            "Design a balanced mixed-chemistry Illumina index pool "
            "(10x Genomics, PIPseq, Parse WT, Parse EC), optionally fixing "
            "specific indexes per library type and assigning sequencing-depth "
            "ratios to individual libraries."
        ),
    )
    ap.add_argument("--version", action="version", version=f"%(prog)s {__version__}")

    inp = ap.add_argument_group("input files")
    inp.add_argument("--tenx", type=Path, required=True, help="10x Genomics dual-index CSV")
    inp.add_argument("--pipseq", type=Path, required=True, help="PIPseq index CSV")
    inp.add_argument("--parse-wt", type=Path, required=True, help="Parse WT (gene expression) 8bp index CSV")
    inp.add_argument("--parse-ec", type=Path, required=True, help="Parse EC/CRISPR-detect 8bp index CSV")
    inp.add_argument("--parse-i7-extra", default="AT", help="2 bp prepended/appended to extend Parse i7 to 10bp (default AT)")
    inp.add_argument("--parse-i5-extra", default="GT", help="2 bp prepended/appended to extend Parse i5 to 10bp (default GT)")
    inp.add_argument("--parse-i7-where", choices=["prefix", "suffix"], default="prefix")
    inp.add_argument("--parse-i5-where", choices=["prefix", "suffix"], default="prefix")
    inp.add_argument("--parse-i5-column", choices=["i5_index_reverse_complement", "i5_index"],
                      default="i5_index_reverse_complement")

    counts = ap.add_argument_group("library counts (how many of each type go in the pool)")
    counts.add_argument("--n-tenx", type=int, default=0)
    counts.add_argument("--n-pipseq", type=int, default=0)
    counts.add_argument("--n-parse-wt", type=int, default=0)
    counts.add_argument("--n-parse-ec", type=int, default=0)

    fixed = ap.add_argument_group("fixed indexes (must-include, per library type)")
    fixed.add_argument("--fixed-tenx", action="append", default=[], metavar="NAME",
                        help="10X index name that must be included; repeat for multiple")
    fixed.add_argument("--fixed-pipseq", action="append", default=[], metavar="NAME",
                        help="PIPseq index name that must be included; repeat for multiple")
    fixed.add_argument("--fixed-parse-wt", action="append", default=[], metavar="NAME",
                        help="Parse WT index name that must be included; repeat for multiple")
    fixed.add_argument("--fixed-parse-ec", action="append", default=[], metavar="NAME",
                        help="Parse EC index name that must be included; repeat for multiple")

    ratio = ap.add_argument_group(
        "sequencing-depth ratios (how many reads each library gets, relative to the others)")
    ratio.add_argument("--ratio", action="append", default=[], metavar="NAME=VALUE",
                        help="Override the read-depth ratio ('weight') of one specific library, "
                             "e.g. --ratio SI-TT-D6=1. VALUE can be a number or a fraction like 1/12. "
                             "Repeat for multiple libraries. Highest priority.")
    ratio.add_argument("--tenx-default-ratio", metavar="VALUE", default=None,
                        help="Default ratio for any 10X library without an explicit --ratio override")
    ratio.add_argument("--pipseq-default-ratio", metavar="VALUE", default=None,
                        help="Default ratio for any PIPseq library without an explicit --ratio override")
    ratio.add_argument("--parse-wt-default-ratio", metavar="VALUE", default=None,
                        help="Default ratio for any Parse WT library without an explicit --ratio override")
    ratio.add_argument("--parse-ec-default-ratio", metavar="VALUE", default=None,
                        help="Default ratio for any Parse EC library without an explicit --ratio override")

    search_g = ap.add_argument_group("search")
    search_g.add_argument("--iterations", type=int, default=500000)
    search_g.add_argument("--top", type=int, default=100)
    search_g.add_argument("--seed", type=int, default=20260717)
    search_g.add_argument("--output-prefix", type=Path, default=Path("mixed_pool"))
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)

    i7x = validate(args.parse_i7_extra, 2, "Parse i7 extra")
    i5x = validate(args.parse_i5_extra, 2, "Parse i5 extra")

    tenx = loaders.load_10x(args.tenx)
    pip = loaders.load_pipseq(args.pipseq)
    wt = loaders.load_parse(args.parse_wt, "Parse_WT", i7x, i5x, args.parse_i7_where,
                             args.parse_i5_where, args.parse_i5_column)
    ec = loaders.load_parse(args.parse_ec, "Parse_EC", i7x, i5x, args.parse_i7_where,
                             args.parse_i5_where, args.parse_i5_column)

    data_by_type = {"10X": tenx, "PIPseq": pip, "Parse_WT": wt, "Parse_EC": ec}
    n_by_type = {"10X": args.n_tenx, "PIPseq": args.n_pipseq, "Parse_WT": args.n_parse_wt, "Parse_EC": args.n_parse_ec}
    fixed_by_type = {"10X": args.fixed_tenx, "PIPseq": args.fixed_pipseq,
                      "Parse_WT": args.fixed_parse_wt, "Parse_EC": args.fixed_parse_ec}

    ratio_cfg = RatioConfig.from_cli(
        args.ratio,
        {
            "10X": args.tenx_default_ratio,
            "PIPseq": args.pipseq_default_ratio,
            "Parse_WT": args.parse_wt_default_ratio,
            "Parse_EC": args.parse_ec_default_ratio,
        },
    )
    all_names = {c["name"] for data in data_by_type.values() for c in data}
    unused = ratio_cfg.unused_names(all_names)
    if unused:
        print(f"Warning: --ratio given for names not found in any input file: {unused}", file=sys.stderr)
    for data in data_by_type.values():
        ratio_cfg.apply(data)

    pools = build_type_pools(data_by_type, n_by_type, fixed_by_type)
    total_n = sum(p.n for p in pools)

    best = search(pools, args.iterations, args.top, args.seed)

    p = args.output_prefix
    p.parent.mkdir(parents=True, exist_ok=True)

    # Extended Parse tables (all candidates, not just selected)
    for label, data in [("WT", wt), ("EC", ec)]:
        with Path(str(p) + f".parse_{label}_10bp.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["type", "name", "well", "i7_8", "i5_8", "i7", "i5", "weight"],
                                extrasaction="ignore")
            w.writeheader()
            w.writerows(data)

    # Ranked combinations
    with Path(str(p) + ".ranked.csv").open("w", newline="") as f:
        fields = ["rank", "score", "worst_cycle_deviation", "sum_squared_deviation",
                   "missing_base_events", "min_i7_hamming", "min_i5_hamming",
                   "min_combined_hamming", "total_pairwise_distance",
                   "tenx", "pipseq", "parse_wt", "parse_ec", "pool_size"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        for rank, (val, met, items) in enumerate(best, 1):
            worst, sumsq, missing, min7, min5, minc, dtotal = met
            bytype = {t: [x["name"] for x in items if x["type"] == t]
                      for t in ["10X", "PIPseq", "Parse_WT", "Parse_EC"]}
            w.writerow({
                "rank": rank, "score": round(val, 6), "worst_cycle_deviation": round(worst, 6),
                "sum_squared_deviation": round(sumsq, 6), "missing_base_events": missing,
                "min_i7_hamming": min7, "min_i5_hamming": min5, "min_combined_hamming": minc,
                "total_pairwise_distance": dtotal,
                "tenx": ";".join(sorted(bytype["10X"])), "pipseq": ";".join(sorted(bytype["PIPseq"])),
                "parse_wt": ";".join(bytype["Parse_WT"]), "parse_ec": ";".join(sorted(bytype["Parse_EC"])),
                "pool_size": total_n,
            })

    # Best pool and cycle balance
    val, met, items = best[0]
    with Path(str(p) + ".best_indexes.csv").open("w", newline="") as f:
        fields = ["library_type", "library_end_architecture", "sample_or_index_name", "well",
                   "weight", "i7_10bp", "i5_workflow_b_10bp", "parse_i7_original_8bp", "parse_i5_original_8bp"]
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        order = {"10X": 0, "PIPseq": 1, "Parse_WT": 2, "Parse_EC": 3}
        for x in sorted(items, key=lambda z: (order[z["type"]], z["name"])):
            w.writerow({
                "library_type": x["type"], "library_end_architecture": x.get("architecture", ""),
                "sample_or_index_name": x["name"], "well": x.get("well", ""),
                "weight": x.get("weight", 1.0), "i7_10bp": x["i7"], "i5_workflow_b_10bp": x["i5"],
                "parse_i7_original_8bp": x.get("i7_8", ""), "parse_i5_original_8bp": x.get("i5_8", ""),
            })

    _, _, _, rows = balance_metrics(items)
    with Path(str(p) + ".cycle_balance.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["index_read", "cycle", "A_weight", "C_weight", "G_weight", "T_weight", "max_deviation_from_25pct"])
        for r in rows:
            w.writerow([*r[:-1], round(r[-1], 6)])

    print("Best score:", round(val, 6))
    print("Metrics (worst_dev, sumsq, missing, min_i7, min_i5, min_combined, total_distance):", met)
    for x in sorted(items, key=lambda z: (z["type"], z["name"])):
        print(f"{x['type']:9s} {x['name']:18s} weight={x.get('weight', 1.0):<8g} i7={x['i7']} i5={x['i5']}")


if __name__ == "__main__":
    main()
