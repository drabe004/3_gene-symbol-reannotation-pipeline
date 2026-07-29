#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --mem=8g
#SBATCH --tmp=10g
#SBATCH --mail-type=FAIL

set -euo pipefail
CONFIG="${1:?Usage: sbatch $0 path/to/8_SummarizeNCBILookups.yml}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
get() { python "$SCRIPT_DIR/yaml_get.py" "$CONFIG" "$1"; }
INPUT_FILE="$(get input_file)"
RESULTS_FILE="$(get results_file)"
OUTPUT_FILE="$(get output_file)"
mkdir -p "$(dirname "${OUTPUT_FILE:-${OUTPUT_DIR:-${OUT:-.}}}")" "${OUTPUT_DIR:-${OUT:-.}}" logs 2>/dev/null || true
python "$SCRIPT_DIR/8_SummarizeNCBILookups.py" --input "$INPUT_FILE" --results "$RESULTS_FILE" --output "$OUTPUT_FILE"
