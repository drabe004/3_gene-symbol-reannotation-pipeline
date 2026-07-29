#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --mem=8g
#SBATCH --tmp=10g
#SBATCH --mail-type=FAIL

set -euo pipefail
CONFIG="${1:?Usage: sbatch $0 path/to/3_GetGeneSymbols.yml}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
get() { python "$SCRIPT_DIR/yaml_get.py" "$CONFIG" "$1"; }
INPUT_DIR="$(get input_dir)"
OUTPUT_DIR="$(get output_dir)"
mkdir -p "$(dirname "${OUTPUT_FILE:-${OUTPUT_DIR:-${OUT:-.}}}")" "${OUTPUT_DIR:-${OUT:-.}}" logs 2>/dev/null || true
run_one(){ python "$SCRIPT_DIR/3_GetGeneSymbols.py" -i "$1" -o "$OUTPUT_DIR"; }
if [[ -n "${SLURM_ARRAY_TASK_ID:-}" ]]; then
  mapfile -t FILES < <(find "$INPUT_DIR" -maxdepth 1 -name "*.csv" | sort)
  IDX=$((SLURM_ARRAY_TASK_ID-1)); [[ $IDX -lt ${#FILES[@]} ]] || { echo "No file for task"; exit 0; }
  run_one "${FILES[$IDX]}"
else
  while IFS= read -r f; do run_one "$f"; done < <(find "$INPUT_DIR" -maxdepth 1 -name "*.csv" | sort)
fi
