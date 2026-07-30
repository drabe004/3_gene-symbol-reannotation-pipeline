#!/bin/bash -l
#SBATCH --time=96:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --tmp=20G
#SBATCH --mail-type=ALL
#SBATCH --mail-user=drabe004@umn.edu
#SBATCH -J ExtractProteinIDs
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

INDIR="$(get_yaml input_dir)"
OUTDIR="$(get_yaml output_dir)"

module load compatibility/agate-centos7

python3 "$SCRIPT_DIR/2_ExtractProteinIDs.py" \
    -i "$INDIR" \
    -o "$OUTDIR"
