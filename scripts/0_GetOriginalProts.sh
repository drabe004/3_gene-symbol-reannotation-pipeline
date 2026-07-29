#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --mem=8g
#SBATCH --tmp=10g
#SBATCH --mail-type=FAIL

set -euo pipefail
CONFIG="${1:?Usage: sbatch $0 path/to/0_GetOriginalProts.yml}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
get() { python "$SCRIPT_DIR/yaml_get.py" "$CONFIG" "$1"; }
INPUT="$(get input_fasta)"
PRIMARY="$(get primary_root)"
KEY="$(get species_key)"
OUT="$(get output_dir)"
NOMATCH="$(get no_match_dir)"
DEBUG="$(get debug)"
mkdir -p "$(dirname "${OUTPUT_FILE:-${OUTPUT_DIR:-${OUT:-.}}}")" "${OUTPUT_DIR:-${OUT:-.}}" logs 2>/dev/null || true
python "$SCRIPT_DIR/0_GetOriginalProts.py" --in_fasta "$INPUT" --primary_dir "$PRIMARY" --species_key_csv "$KEY" --out_dir "$OUT" --no_match_dir "$NOMATCH" ${DEBUG:+--debug}
