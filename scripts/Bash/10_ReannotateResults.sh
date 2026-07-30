#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --ntasks=120
#SBATCH --mem=500g
#SBATCH --tmp=250g
#SBATCH -p mcgaughs_2t
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu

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

REANNOTATION_FILE="$(get_yaml reannotation_file)"
INPUT_DIRECTORY="$(get_yaml input_directory)"
OUTPUT_DIRECTORY="$(get_yaml output_directory)"

module load conda
source $(conda info --base)/etc/profile.d/conda.sh
conda activate orthocaller

python "$SCRIPT_DIR/10_ReannotateResults.py" \
    "$REANNOTATION_FILE" \
    "$INPUT_DIRECTORY" \
    --outdir "$OUTPUT_DIRECTORY"
