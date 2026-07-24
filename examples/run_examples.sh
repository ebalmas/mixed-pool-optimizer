#!/usr/bin/env bash
# Three worked examples against the sample data in this folder.
# Run from the repository root: bash examples/run_examples.sh
set -euo pipefail

OUT=results
mkdir -p "$OUT"

echo "=== 1. Plain: best 9-library pool, no fixed indexes, no ratios ==="
mixed-pool-optimize \
  --tenx examples/10x_TT_Set_A.csv \
  --pipseq examples/pipseq_selected_template.csv \
  --parse-wt examples/parse_WT_8bp.csv \
  --parse-ec examples/parse_EC_8bp.csv \
  --n-tenx 4 --n-pipseq 2 --n-parse-wt 2 --n-parse-ec 1 \
  --iterations 200000 --top 50 \
  --output-prefix "$OUT/plain_9libs"

echo
echo "=== 2. Fixed indexes: one locked-in index per library type ==="
mixed-pool-optimize \
  --tenx examples/10x_TT_Set_A.csv \
  --pipseq examples/pipseq_selected_template.csv \
  --parse-wt examples/parse_WT_8bp.csv \
  --parse-ec examples/parse_EC_8bp.csv \
  --n-tenx 4 --n-pipseq 2 --n-parse-wt 2 --n-parse-ec 1 \
  --fixed-tenx SI-TT-D6 \
  --fixed-pipseq PIPseq_1 \
  --fixed-parse-wt UDI_Plate_WT_1 \
  --fixed-parse-ec UDI_Plate_EC_1 \
  --iterations 200000 --top 50 \
  --output-prefix "$OUT/fixed_9libs"

echo
echo "=== 3. Ratio: GEX : BC1 : BC2 = 1 : 1/12 : 1/12 within the 10X type ==="
mixed-pool-optimize \
  --tenx examples/10x_TT_Set_A.csv \
  --pipseq examples/pipseq_selected_template.csv \
  --parse-wt examples/parse_WT_8bp.csv \
  --parse-ec examples/parse_EC_8bp.csv \
  --n-tenx 3 --n-pipseq 1 --n-parse-wt 1 --n-parse-ec 0 \
  --fixed-tenx SI-TT-D6 \
  --ratio SI-TT-D6=1 \
  --tenx-default-ratio 1/12 \
  --iterations 200000 --top 50 \
  --output-prefix "$OUT/gex_plus_two_barcodes"

echo
echo "Done. Outputs written under $OUT/"
