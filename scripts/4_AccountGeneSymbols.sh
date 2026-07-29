#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --mem=8g
#SBATCH --tmp=10g
#SBATCH --mail-type=FAIL

set -euo pipefail
CONFIG="${1:?Usage: sbatch $0 path/to/4_AccountGeneSymbols.yml}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
get() { python "$SCRIPT_DIR/yaml_get.py" "$CONFIG" "$1"; }
INPUT_DIR="$(get input_dir)"
OUTPUT_FILE="$(get output_file)"
mkdir -p "$(dirname "${OUTPUT_FILE:-${OUTPUT_DIR:-${OUT:-.}}}")" "${OUTPUT_DIR:-${OUT:-.}}" logs 2>/dev/null || true
python "$SCRIPT_DIR/4_AccountGeneSymbols.py" -i "$INPUT_DIR" -o "$OUTPUT_FILE"
