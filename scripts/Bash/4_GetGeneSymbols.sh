#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --mem=8g
#SBATCH --tmp=4g
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu
#SBATCH --output=logs/GetGeneSymbolsv9_%A_%a.out
#SBATCH --error=logs/GetGeneSymbolsv9_%A_%a.err
#SBATCH --array=5001-6850
#SBATCH -p mcgaughs_2t

CONFIG="${1:?Usage: sbatch $0 path/to/CONFIG.yml}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

get_yaml() {
    python3 - "$CONFIG" "$1" <<'PYAML'
import sys, yaml
with open(sys.argv[1]) as handle:
    value = yaml.safe_load(handle) or {}
for part in sys.argv[2].split('.'):
    value = value[part]
if isinstance(value, bool):
    print('true' if value else 'false')
elif value is None:
    print('')
else:
    print(value)
PYAML
}

INPUT_DIR="$(get_yaml input_dir)"
OUTPUT_DIR="$(get_yaml output_dir)"
FILE_LIST="$(get_yaml file_list)"

module load conda
source $(conda info --base)/etc/profile.d/conda.sh
conda activate orthocaller

find "$INPUT_DIR" -maxdepth 1 -name "*.csv" | sort > "$FILE_LIST"
CSV_FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$FILE_LIST")

python "$SCRIPT_DIR/4_GetGeneSymbols.py" \
  -i "$CSV_FILE" \
  -o "$OUTPUT_DIR"
