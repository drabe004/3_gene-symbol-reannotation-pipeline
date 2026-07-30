#!/bin/bash -l
#SBATCH -J get_orig_prots_v1
#SBATCH --array=5001-6840
#SBATCH --time=300:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6g
#SBATCH --tmp=4g
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=drabe004@umn.edu
#SBATCH -p mcgaughs_2t

set -euo pipefail

CONFIG="${1:?Usage: sbatch $0 path/to/1_GetOriginalProts_V1.yml}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

get_yaml() {
    python3 - "$CONFIG" "$1" <<'PY'
import sys
import yaml

config_file = sys.argv[1]
key = sys.argv[2]

with open(config_file) as handle:
    data = yaml.safe_load(handle) or {}

value = data
for part in key.split('.'):
    value = value[part]

if isinstance(value, bool):
    print("true" if value else "false")
elif value is None:
    print("")
else:
    print(value)
PY
}

LOGDIR="$(get_yaml log_dir)"
FILELIST="$(get_yaml filelist)"
PRIMARY_ROOT="$(get_yaml primary_root)"
SPECIES_KEY="$(get_yaml species_key)"
ODIR="$(get_yaml output_dir)"
NMDIR="$(get_yaml no_match_dir)"
DEBUG="$(get_yaml debug)"

mkdir -p "$LOGDIR"
exec > "${LOGDIR}/get_orig_prots_v1.${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.out" \
     2> "${LOGDIR}/get_orig_prots_v1.${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.err"

module load compatibility/agate-centos7
module load conda
source activate orthocaller

mkdir -p "$ODIR" "$NMDIR"

: "${SLURM_ARRAY_TASK_ID:?This script must be run as a SLURM array task}"
IDX="$SLURM_ARRAY_TASK_ID"

FILE=$(sed -n "${IDX}p" "$FILELIST" || true)
if [[ -z "${FILE:-}" ]]; then
  echo "[WARN] No file for index $IDX"
  exit 0
fi
FILE="${FILE%$'\r'}"
if [[ ! -f "$FILE" ]]; then
  echo "[ERR] Not found: '$FILE'"
  exit 2
fi

echo "[INFO] Task $IDX processing: $FILE"
echo "[INFO] PRIMARY_ROOT=$PRIMARY_ROOT (expects 'primary_transcripts/' under it)"
echo "[INFO] SPECIES_KEY=$SPECIES_KEY"
echo "[INFO] Output -> $ODIR"
ls

DEBUG_ARG=""
if [[ "$DEBUG" == "true" ]]; then
  DEBUG_ARG="--debug"
fi

python3 "$SCRIPT_DIR/1_GetOriginalProts_V1.py" \
  --in_fasta "$FILE" \
  --primary_dir "$PRIMARY_ROOT" \
  --species_key_csv "$SPECIES_KEY" \
  --out_dir "$ODIR" \
  --no_match_dir "$NMDIR" \
  $DEBUG_ARG

echo "[DONE] $FILE"
