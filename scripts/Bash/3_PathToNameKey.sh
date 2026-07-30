#!/bin/bash -l
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --mem=50g
#SBATCH --tmp=50g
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

INPUT_DIR="$(get_yaml input_dir)"
KEY_FILE="$(get_yaml species_key)"
OUTPUT_DIR="$(get_yaml output_dir)"

module load compatibility/agate-centos7
module load conda
source activate orthocaller

python "$SCRIPT_DIR/3_PathToNameKey.py" \
    -i "$INPUT_DIR" \
    -k "$KEY_FILE" \
    -o "$OUTPUT_DIR"
