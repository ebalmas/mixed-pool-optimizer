# mixed-pool-optimizer

Design balanced Illumina dual-index pools that mix **10x Genomics**, **PIPseq**,
and **Parse Biosciences (WT / EC)** libraries in a single sequencing run.

Low-diversity, mixed-chemistry pools are prone to poor base balance at the
index-read cycles (I1/I2), which can cause demultiplexing problems on
patterned flow cells. This tool searches over combinations of index sets to
find pools where A/C/G/T are as close to 25% as possible at every index
cycle, while also keeping indexes far apart from each other (Hamming
distance) to tolerate index hopping and sequencing errors.

It supports three things you'll typically need when designing a real pool:

1. **Automatic selection** of the best-scoring combination of indexes for
   each library type (10x, PIPseq, Parse WT, Parse EC).
2. **Fixed indexes**: force specific index names to always be included for
   any of the four library types (e.g. you already ordered specific 10x
   plates, or a collaborator's Parse wells are locked in), and let the
   optimizer only search over the rest.
3. **Sequencing-depth ratios**: tell the optimizer how many reads each
   library will actually get relative to the others (e.g. a GEX library
   sequenced at full depth with two feature-barcode libraries each read at
   1/12 of that), so the color-balance score reflects the real pool, not a
   naive one-read-per-library assumption.

---

## Contents

- [Install](#install)
- [Quick start](#quick-start)
- [Input file formats](#input-file-formats)
- [Concept: library types, counts, fixed indexes, ratios](#concepts)
- [Command-line reference](#command-line-reference)
- [Worked examples](#worked-examples)
- [Output files](#output-files)
- [How the scoring works](#how-the-scoring-works)
- [Using it as a library](#using-it-as-a-library)
- [Testing](#testing)
- [License](#license)

---

## Install

Requires Python 3.10+. No third-party dependencies for normal use (`pytest`
only if you want to run the test suite).

```bash
git clone https://github.com/<your-org>/mixed-pool-optimizer.git
cd mixed-pool-optimizer
pip install -e .
```

This installs the `mixed-pool-optimize` command. You can also run it without
installing:

```bash
python -m mixed_pool_optimizer --help
```

---

## Quick start

```bash
mixed-pool-optimize \
  --tenx examples/10x_TT_Set_A.csv \
  --pipseq examples/pipseq_selected_template.csv \
  --parse-wt examples/parse_WT_8bp.csv \
  --parse-ec examples/parse_EC_8bp.csv \
  --n-tenx 4 --n-pipseq 2 --n-parse-wt 2 --n-parse-ec 1 \
  --iterations 500000 --top 100 \
  --output-prefix results/mixed_pool_9libs
```

This searches 500,000 random unique combinations (4 10x + 2 PIPseq + 2 Parse
WT + 1 Parse EC = 9 libraries) and writes the best pool and supporting files
to `results/mixed_pool_9libs.*`.

You don't need all four library types in every run — set the count to `0`
for any type you're not using (the corresponding `--tenx`/`--pipseq`/
`--parse-wt`/`--parse-ec` input file is still required as an argument, but
it can point to an empty/placeholder CSV with just a header row if you have
no candidates of that type).

---

## Input file formats

Each library type has its own CSV format. All index sequences must be pure
`A/C/G/T`, and columns can be in any order (matched by header name).

**10x Genomics** (`--tenx`) — dual-index CSV as exported from 10x's index
lookup, must contain:

```
index_name,index(i7),index2_workflow_b(i5)
SI-TT-A1,GTAACATGCG,AGGTAACACT
```

**PIPseq** (`--pipseq`):

```
name,i7_10bp,i5_workflow_b_10bp
PIPseq_1,GAGAATGGTT,TCGGCAGCAA
```

Lines whose `name` is blank or starts with `#` are skipped (useful for
commenting out candidates).

**Parse Biosciences WT / EC** (`--parse-wt`, `--parse-ec`) — Parse ships 8 bp
indexes; this tool extends them to 10 bp so they're directly comparable to
10x/PIPseq indexes at the sequencer:

```
Index name,well_position,i7_index,i5_index_reverse_complement,i5_index
UDI_Plate_WT_1,A1,CAGATCAC,ATGTGAAG,CTTCACAT
```

By default the extension is `i7 = "AT" + i7_index` and
`i5 = "GT" + i5_index_reverse_complement`. Control this with:

- `--parse-i7-extra` / `--parse-i5-extra` (default `AT` / `GT`)
- `--parse-i7-where {prefix,suffix}` (default `prefix`)
- `--parse-i5-where {prefix,suffix}` (default `prefix`)
- `--parse-i5-column {i5_index_reverse_complement,i5_index}` — which Parse
  column to use for i5 (default is the reverse-complement column, which is
  what most sequencers expect for the i5 read; use `i5_index` if your run
  configuration reports i5 in sample-sheet/forward orientation instead)

**Optional `weight` column** — any of the four CSVs can carry an extra
`weight` column (any positive number). It's used as the library's baseline
sequencing-depth weight if you don't override it with `--ratio` /
`--*-default-ratio` (see below). If omitted, every library defaults to
weight `1`.

Sample files for all four types are in [`examples/`](examples/).

---

## Concepts

### Library types and counts

Every run mixes up to four library types: `10X`, `PIPseq`, `Parse_WT`,
`Parse_EC`. `--n-tenx`, `--n-pipseq`, `--n-parse-wt`, `--n-parse-ec` say how
many indexes of each type go into the final pool. The total pool size is
their sum and must be at least 2.

### Fixed indexes (per library type)

Use `--fixed-tenx`, `--fixed-pipseq`, `--fixed-parse-wt`, `--fixed-parse-ec`
to force specific index names into the pool; repeat the flag for more than
one fixed index of the same type. The optimizer then only searches over the
remaining free slots for that type.

```bash
mixed-pool-optimize \
  ... \
  --n-tenx 4 --n-pipseq 2 --n-parse-wt 2 --n-parse-ec 1 \
  --fixed-tenx SI-TT-D6 \
  --fixed-pipseq PIPseq_1 \
  --fixed-parse-wt UDI_Plate_WT_1 \
  --fixed-parse-ec UDI_Plate_EC_1
```

Here 4 candidate 10x wells are needed, `SI-TT-D6` is guaranteed to be one of
them, and the optimizer searches over the other 3. The number of fixed names
for a type can never exceed that type's `--n-*` count.

### Sequencing-depth ratios

Every candidate library has a `weight` used when scoring per-cycle base
balance — a library with weight 2 contributes twice as much to a cycle's
base counts as a library with weight 1, exactly as it would if it were
sequenced/pooled at twice the molarity. By default every library has weight
1 (or whatever its CSV `weight` column says).

Two flags let you set this to match a real pooling plan instead of editing
CSVs by hand:

- `--ratio NAME=VALUE` — set the exact weight of one named library. Repeat
  for as many libraries as you need. `VALUE` accepts a plain number
  (`0.5`, `2`) or a fraction (`1/12`). Highest priority: always wins over
  anything else.
- `--tenx-default-ratio`, `--pipseq-default-ratio`, `--parse-wt-default-ratio`,
  `--parse-ec-default-ratio` — a default ratio applied to every library of
  that type that doesn't have an explicit `--ratio` override.

Effective weight for a library, in priority order: explicit `--ratio`
override → that library's type default ratio → the CSV `weight` column →
`1.0`.

**Worked example** — matching the common 10x setup where the first library
is the gene-expression (GEX) library and the others are feature-barcode
libraries sequenced far more shallowly, at a 1 : 1/12 : 1/12 ratio:

```bash
mixed-pool-optimize \
  --tenx examples/10x_TT_Set_A.csv \
  --pipseq examples/pipseq_selected_template.csv \
  --parse-wt examples/parse_WT_8bp.csv \
  --parse-ec examples/parse_EC_8bp.csv \
  --n-tenx 3 --n-pipseq 1 --n-parse-wt 1 --n-parse-ec 0 \
  --fixed-tenx SI-TT-D6 \
  --ratio SI-TT-D6=1 \
  --tenx-default-ratio 1/12 \
  --output-prefix results/gex_plus_two_barcodes
```

`SI-TT-D6` (the GEX index) is fixed and explicitly weighted at 1; the other
two 10x slots are chosen freely by the optimizer from the remaining
candidates and both get the type default weight of 1/12, i.e. each is
expected to be sequenced at 1/12th the depth of GEX. PIPseq and Parse WT
libraries here have no ratio set, so they keep weight 1 (or their CSV
`weight` value).

If you type a name in `--ratio` that doesn't match any loaded candidate, the
tool prints a warning to stderr (most likely a typo) but still runs.

---

## Command-line reference

```
mixed-pool-optimize --help
```

| Group | Flag | Meaning |
|---|---|---|
| input | `--tenx PATH` | 10x Genomics index CSV (required) |
| input | `--pipseq PATH` | PIPseq index CSV (required) |
| input | `--parse-wt PATH` | Parse WT 8bp index CSV (required) |
| input | `--parse-ec PATH` | Parse EC 8bp index CSV (required) |
| input | `--parse-i7-extra`, `--parse-i5-extra` | 2bp used to extend Parse indexes to 10bp (default `AT`/`GT`) |
| input | `--parse-i7-where`, `--parse-i5-where` | `prefix` (default) or `suffix` |
| input | `--parse-i5-column` | which Parse i5 column to use |
| counts | `--n-tenx`, `--n-pipseq`, `--n-parse-wt`, `--n-parse-ec` | how many of each type in the pool (default 0) |
| fixed | `--fixed-tenx`, `--fixed-pipseq`, `--fixed-parse-wt`, `--fixed-parse-ec` | index name(s) that must be included; repeatable |
| ratio | `--ratio NAME=VALUE` | exact weight for one named library; repeatable |
| ratio | `--tenx-default-ratio`, `--pipseq-default-ratio`, `--parse-wt-default-ratio`, `--parse-ec-default-ratio` | default weight per type |
| search | `--iterations` | random combinations to try (default 500000) |
| search | `--top` | how many best combinations to keep in the ranked output (default 100) |
| search | `--seed` | RNG seed, for reproducibility (default 20260717) |
| search | `--output-prefix` | path/prefix for output files (default `mixed_pool`) |

---

## Worked examples

`examples/run_examples.sh` runs all three modes below against the sample
data in `examples/`.

1. **Plain** — best 9-library pool, no fixed indexes, no ratios.
2. **Fixed** — same 9 libraries, but one specific index per type is locked
   in.
3. **Ratio** — 5-library pool matching the GEX : BC : BC = 1 : 1/12 : 1/12
   scenario above.

---

## Output files

For `--output-prefix PREFIX`:

- `PREFIX.best_indexes.csv` — the single best-scoring pool: library type,
  documented read-end architecture, name, well (Parse only), effective
  weight, final 10bp i7/i5, and original 8bp Parse indexes where relevant.
- `PREFIX.cycle_balance.csv` — weighted A/C/G/T counts and worst deviation
  from 25% at every i7 and i5 cycle, for the best pool.
- `PREFIX.ranked.csv` — the `--top` best-scoring unique combinations found,
  with their full metrics, for comparison.
- `PREFIX.parse_WT_10bp.csv`, `PREFIX.parse_EC_10bp.csv` — every Parse
  candidate (not just selected ones) with its extended 10bp indexes, useful
  for auditing the extension logic.

---

## How the scoring works

For a candidate pool, at every index cycle (position 1–10 of i7 and of i5)
the tool computes the weighted fraction of A/C/G/T contributed by the
libraries in the pool at that cycle (weighted by each library's effective
`weight`, see [ratios](#sequencing-depth-ratios)). It then computes:

- `missing_base_events` — how many (cycle, base) combinations have zero
  weighted representation anywhere in the pool (worst problem: a color
  channel with nothing on it at that cycle).
- `worst_cycle_deviation` — the largest |frequency − 25%| seen at any single
  cycle/base.
- `sum_squared_deviation` — sum of squared deviations from 25% over all
  cycles/bases (a smoother, more global measure of balance).
- `min_i7_hamming`, `min_i5_hamming`, `min_combined_hamming` — the smallest
  pairwise Hamming distance between any two libraries' i7, i5, and combined
  index, respectively (higher is safer against index hopping/errors).
- `total_pairwise_distance` — sum of all pairwise i7+i5 Hamming distances.

These combine into a single score (lower is better) that is dominated by
missing bases and poor balance, with distances only breaking ties:

```
score = missing*1000 + worst_cycle_deviation*100 + sum_squared_deviation*10
        - min(min_i7, min_i5)*2 - min_combined*0.5 - total_pairwise_distance*0.002
```

The search itself is a random-sampling search (not exhaustive): it draws
`--iterations` unique candidate combinations (fixed indexes always included,
free slots sampled without replacement per type), scores each, and keeps the
`--top` lowest-scoring ones. Increase `--iterations` for larger candidate
pools or when the optimum is hard to find; the run is deterministic for a
given `--seed`.

---

## Using it as a library

Everything is also usable from Python, e.g. to script custom sweeps:

```python
from mixed_pool_optimizer import loaders
from mixed_pool_optimizer.optimizer import build_type_pools, search
from mixed_pool_optimizer.ratios import RatioConfig

tenx = loaders.load_10x("examples/10x_TT_Set_A.csv")
pip = loaders.load_pipseq("examples/pipseq_selected_template.csv")

ratio_cfg = RatioConfig.from_cli(["SI-TT-D6=1"], {"10X": "1/12"})
ratio_cfg.apply(tenx)

pools = build_type_pools(
    {"10X": tenx, "PIPseq": pip},
    n_by_type={"10X": 3, "PIPseq": 1},
    fixed_by_type={"10X": ["SI-TT-D6"], "PIPseq": []},
)
best = search(pools, iterations=50000, top=10, seed=1)
best_score, best_metrics, best_items = best[0]
```

---

## Testing

```bash
pip install -e ".[test]"
pytest
```

Tests cover the loaders (CSV parsing/validation), the scoring metrics, the
ratio-precedence rules, and an end-to-end search on a small synthetic
dataset.

---

## License

MIT — see [LICENSE](LICENSE).
