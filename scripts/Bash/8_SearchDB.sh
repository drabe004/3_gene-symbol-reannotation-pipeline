#!/bin/bash
#SBATCH --time=96:00:00
#SBATCH --ntasks=1
#SBATCH --mem=8g
#SBATCH --tmp=50g
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu
#SBATCH -p mcgaughs_2t

set -euo pipefail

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

INPUT_CSV="$(get_yaml input_csv)"
OUTPUT_DIR="$(get_yaml output_dir)"
EMAIL="$(get_yaml email)"
API_KEY="$(get_yaml api_key)"

module load conda
source $(conda info --base)/etc/profile.d/conda.sh
conda activate orthocaller

python "$SCRIPT_DIR/8_SearchDB.py" \
    -i "$INPUT_CSV" \
    -o "$OUTPUT_DIR" \
    --email "$EMAIL" \
    --api_key "$API_KEY"
