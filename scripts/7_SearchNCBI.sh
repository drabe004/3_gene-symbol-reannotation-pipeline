#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --mem=8g
#SBATCH --tmp=10g
#SBATCH --mail-type=FAIL

set -euo pipefail
CONFIG="${1:?Usage: sbatch $0 path/to/7_SearchNCBI.yml}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
get() { python "$SCRIPT_DIR/yaml_get.py" "$CONFIG" "$1"; }
INPUT_FILE="$(get input_file)"
OUTPUT_DIR="$(get output_dir)"
STRONG_PCT="$(get thresholds.strong_percent)"
STRONG_MARGIN="$(get thresholds.strong_margin)"
MOD_PCT="$(get thresholds.moderate_percent)"
MOD_MARGIN="$(get thresholds.moderate_margin)"
mkdir -p "$(dirname "${OUTPUT_FILE:-${OUTPUT_DIR:-${OUT:-.}}}")" "${OUTPUT_DIR:-${OUT:-.}}" logs 2>/dev/null || true
EMAIL="${NCBI_EMAIL:-$(get ncbi.email)}"
[[ -n "$EMAIL" ]] || { echo "Set NCBI_EMAIL or ncbi.email in config" >&2; exit 2; }
ARGS=(-i "$INPUT_FILE" -o "$OUTPUT_DIR" --email "$EMAIL" --strong_percent "$STRONG_PCT" --strong_margin "$STRONG_MARGIN" --moderate_percent "$MOD_PCT" --moderate_margin "$MOD_MARGIN")
[[ -n "${NCBI_API_KEY:-}" ]] && ARGS+=(--api_key "$NCBI_API_KEY")
python "$SCRIPT_DIR/7_SearchNCBI.py" "${ARGS[@]}"
