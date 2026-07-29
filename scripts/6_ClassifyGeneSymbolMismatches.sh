#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --mem=8g
#SBATCH --tmp=10g
#SBATCH --mail-type=FAIL

set -euo pipefail
CONFIG="${1:?Usage: sbatch $0 path/to/6_ClassifyGeneSymbolMismatches.yml}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
get() { python "$SCRIPT_DIR/yaml_get.py" "$CONFIG" "$1"; }
INPUT_FILE="$(get input_file)"
OUTPUT_DIR="$(get output_dir)"
MIN_MATCH="$(get thresholds.minimum_match_percent)"
MIN_CAND="$(get thresholds.minimum_candidate_percent)"
MIN_MARGIN="$(get thresholds.minimum_candidate_margin)"
OHNO_PCT="$(get thresholds.ohnolog_percent)"
OHNO_MARGIN="$(get thresholds.ohnolog_margin)"
REPL_PCT="$(get thresholds.replacement_percent)"
REPL_MARGIN="$(get thresholds.replacement_margin)"
mkdir -p "$(dirname "${OUTPUT_FILE:-${OUTPUT_DIR:-${OUT:-.}}}")" "${OUTPUT_DIR:-${OUT:-.}}" logs 2>/dev/null || true
python "$SCRIPT_DIR/6_ClassifyGeneSymbolMismatches.py" -i "$INPUT_FILE" -o "$OUTPUT_DIR" --minimum_match_percent "$MIN_MATCH" --minimum_candidate_percent "$MIN_CAND" --minimum_candidate_margin "$MIN_MARGIN" --ohnolog_percent "$OHNO_PCT" --ohnolog_margin "$OHNO_MARGIN" --replacement_percent "$REPL_PCT" --replacement_margin "$REPL_MARGIN"
