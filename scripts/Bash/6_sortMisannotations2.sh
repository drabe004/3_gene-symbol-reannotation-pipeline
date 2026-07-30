#!/bin/bash -l
#SBATCH --time=10:00:00
#SBATCH --ntasks=1
#SBATCH --mem=8g
#SBATCH --tmp=2g
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu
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

INPUT_CSV="$(get_yaml input_csv)"
MATCHES_OUT="$(get_yaml matches_out)"
MISMATCHES_OUT="$(get_yaml mismatches_out)"

module load compatibility/agate-centos7
module load conda
source activate orthocaller

python "$SCRIPT_DIR/6_sortMisannotations2.py" \
    -i "$INPUT_CSV" \
    -m "$MATCHES_OUT" \
    -x "$MISMATCHES_OUT"
