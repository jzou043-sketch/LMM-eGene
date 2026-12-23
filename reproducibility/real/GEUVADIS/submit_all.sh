#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
if ! command -v sbatch >/dev/null 2>&1; then
  if ! command -v module >/dev/null 2>&1 && [[ -f /etc/profile.d/modules.sh ]]; then
    source /etc/profile.d/modules.sh
  fi
  if command -v module >/dev/null 2>&1; then
    module load "${SLURM_MODULE:-slurm/24.11.1}"
  fi
fi
if ! command -v sbatch >/dev/null 2>&1; then
  echo 'sbatch not found. Use run_without_slurm.sh on a non-Slurm server.' >&2
  exit 1
fi
: "${DATA_ROOT:?Set DATA_ROOT to the existing lmm_ready directory on this server}"
if [[ ! -d "$DATA_ROOT" ]]; then echo 'DATA_ROOT does not exist' >&2; exit 1; fi
export DATA_ROOT OUTDIR="${OUTDIR:-results_kinship_lowrank_B20}"
export B_PERM="${B_PERM:-20}" ALPHA="${ALPHA:-0.05}" SEED="${SEED:-20261017}"
MODE="${MODE:-full}"
if [[ "$MODE" == full ]]; then
  export MAX_GENES=Inf MAX_SNPS=Inf
elif [[ "$MODE" == pilot ]]; then
  export MAX_GENES="${MAX_GENES:-3}" MAX_SNPS="${MAX_SNPS:-25}"
  if [[ "$OUTDIR" == results_kinship_lowrank_B20 ]]; then
    echo 'Set a separate OUTDIR for pilot jobs' >&2; exit 1
  fi
else
  echo 'MODE must be full or pilot' >&2; exit 1
fi
parallel="${MAX_PARALLEL:-4}"
if ! [[ "$parallel" =~ ^[1-9][0-9]*$ ]]; then echo 'Invalid MAX_PARALLEL' >&2; exit 1; fi
target="${1:-both}"
case "$target" in kinship|lowrank) cases=("$target");; both) cases=(kinship lowrank);;
  *) echo 'Usage: bash submit_all.sh both|kinship|lowrank' >&2; exit 1;; esac
mkdir -p logs
partition_args=()
if [[ -n "${PARTITION:-}" ]]; then partition_args=(--partition="$PARTITION"); fi
for CASE in "${cases[@]}"; do
  export CASE
  if [[ "$CASE" == kinship ]]; then prefix=AIL_HIP; last=19; else prefix=GEUVADIS; last=22; fi
  if [[ "$MODE" == pilot ]]; then array="${last}"; check=("$last");
  else array="1-${last}%${parallel}"; mapfile -t check < <(seq 1 "$last"); fi
  for chr in "${check[@]}"; do
    if [[ ! -f "$DATA_ROOT/${prefix}_chr${chr}/CONVERSION_COMPLETE" ]]; then
      echo "Missing converted data: $DATA_ROOT/${prefix}_chr${chr}" >&2; exit 1
    fi
  done
done
for CASE in "${cases[@]}"; do
  export CASE
  if [[ "$CASE" == kinship ]]; then last=19; else last=22; fi
  if [[ "$MODE" == pilot ]]; then array="$last"; else array="1-${last}%${parallel}"; fi
  scan=$(sbatch --parsable --export=ALL "${partition_args[@]}" --array="$array" submit_scan.sbatch)
  scan=${scan%%;*}
  echo "$CASE scan job: $scan"
  finalize=not_submitted_for_pilot
  if [[ "$MODE" == full ]]; then
    finalize=$(sbatch --parsable --export=ALL "${partition_args[@]}" \
      --dependency="afterok:$scan" submit_finalize.sbatch)
    finalize=${finalize%%;*}
    echo "$CASE pooled FDR job: $finalize"
  fi
  printf 'case=%s\nscan_job=%s\nfinalize_job=%s\noutdir=%s\nmode=%s\n' \
    "$CASE" "$scan" "$finalize" "$OUTDIR" "$MODE" > "last_submission_${CASE}.txt"
done
