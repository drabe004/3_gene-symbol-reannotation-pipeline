#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --mem=8g
#SBATCH --tmp=10g
#SBATCH --mail-type=FAIL

set -euo pipefail
CONFIG="${1:?Usage: sbatch $0 path/to/2_PathToNameKey.yml}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
get() { python "$SCRIPT_DIR/yaml_get.py" "$CONFIG" "$1"; }
INPUT_DIR="$(get input_dir)"
KEY_FILE="$(get key_file)"
OUTPUT_DIR="$(get output_dir)"
SPECIES_COLUMN="$(get columns.species)"
PATH_COLUMN="$(get columns.annotation_path)"
mkdir -p "$(dirname "${OUTPUT_FILE:-${OUTPUT_DIR:-${OUT:-.}}}")" "${OUTPUT_DIR:-${OUT:-.}}" logs 2>/dev/null || true
python "$SCRIPT_DIR/2_PathToNameKey.py" -i "$INPUT_DIR" -k "$KEY_FILE" -o "$OUTPUT_DIR" --species_column "$SPECIES_COLUMN" --path_column "$PATH_COLUMN"
