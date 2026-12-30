#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
: "${RUN_ROOT:?Set RUN_ROOT to an absolute server project/scratch directory}"
[[ "$RUN_ROOT" = /* ]] || { echo 'RUN_ROOT must be absolute'; exit 1; }
command -v sbatch >/dev/null || { echo 'Load slurm first'; exit 1; }
export RUN_ROOT="$(realpath -m "$RUN_ROOT")"
export DATA_ROOT="$RUN_ROOT/prepared"
export OUTDIR="$RUN_ROOT/results"
export PYTHON_BIN="${PYTHON_BIN:-$PWD/.venv/bin/python}"
export R_MODULE="${R_MODULE-R/4.5.2}"
export B_PERM="${B_PERM:-20}" ALPHA="${ALPHA:-0.05}" SEED="${SEED:-20261115}"
MAX_PARALLEL="${MAX_PARALLEL:-4}"
[[ "$MAX_PARALLEL" =~ ^[1-9][0-9]*$ ]] || { echo 'Invalid MAX_PARALLEL'; exit 1; }
[[ "$B_PERM" =~ ^[1-9][0-9]*$ ]] || { echo 'Invalid B_PERM'; exit 1; }
test -f "$RUN_ROOT/raw/download_manifest.json" || { echo 'Run download_server.sh first'; exit 1; }
mkdir -p "$OUTDIR" logs
# A persisted configuration prevents accidental duplicate submissions and mixed B/alpha runs.
if [[ -e "$RUN_ROOT/submission.env" ]]; then
  echo "Already submitted: $RUN_ROOT/submission.env. Check its jobs; do not submit duplicate writers."
  exit 1
fi
if [[ -f "$DATA_ROOT/PREPARED_SUCCESS" ]]; then
  PREP="existing_prepared_data"
  SCAN_RAW="$(sbatch --parsable --export=ALL --array="1-20%$MAX_PARALLEL" submit_scan.sbatch)"
else
  if [[ -d "$DATA_ROOT" ]] && [[ -n "$(find "$DATA_ROOT" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
    echo 'Incomplete preparation exists. Inspect it; use a fresh RUN_ROOT for a clean restart.'
    exit 1
  fi
  PREP_RAW="$(sbatch --parsable --export=ALL submit_prepare.sbatch)"
  PREP="${PREP_RAW%%;*}"
  SCAN_RAW="$(sbatch --parsable --export=ALL --dependency="afterok:$PREP" --array="1-20%$MAX_PARALLEL" submit_scan.sbatch)"
fi
SCAN="${SCAN_RAW%%;*}"
FINAL_RAW="$(sbatch --parsable --export=ALL --dependency="afterok:$SCAN" submit_finalize.sbatch)"
FINAL="${FINAL_RAW%%;*}"
{
  printf 'export RUN_ROOT=%q\n' "$RUN_ROOT"
  printf 'export DATA_ROOT=%q\n' "$DATA_ROOT"
  printf 'export OUTDIR=%q\n' "$OUTDIR"
  printf 'export PYTHON_BIN=%q\n' "$PYTHON_BIN"
  printf 'export R_MODULE=%q\n' "$R_MODULE"
  printf 'export B_PERM=%q ALPHA=%q SEED=%q\n' "$B_PERM" "$ALPHA" "$SEED"
  printf 'PREP_JOB=%q\nSCAN_JOB=%q\nFINAL_JOB=%q\n' "$PREP" "$SCAN" "$FINAL"
  printf 'CODE_DIR=%q\n' "$PWD"
} > "$RUN_ROOT/submission.env"
echo "Preparation: $PREP; scan array: $SCAN; final FDR: $FINAL"
echo "Logs: $PWD/logs; final results: $OUTDIR/kinship/global_results"
echo 'No pilot job was submitted; these are the full 20 autosomes.'
