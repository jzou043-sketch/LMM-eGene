#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
source server_environment.sh
: "${DATA_ROOT:?Set DATA_ROOT to the existing lmm_ready directory}"
export DATA_ROOT OUTDIR="${OUTDIR:-results_kinship_lowrank_B20}"
export B_PERM="${B_PERM:-20}" ALPHA="${ALPHA:-0.05}" SEED="${SEED:-20261017}"
MODE="${MODE:-full}"
if [[ "$MODE" == full ]]; then export MAX_GENES=Inf MAX_SNPS=Inf;
elif [[ "$MODE" == pilot ]]; then
  export MAX_GENES="${MAX_GENES:-3}" MAX_SNPS="${MAX_SNPS:-25}"
  if [[ "$OUTDIR" == results_kinship_lowrank_B20 ]]; then echo 'Choose a pilot OUTDIR' >&2; exit 1; fi
else echo 'Invalid MODE' >&2; exit 1; fi
target="${1:-both}"
case "$target" in kinship|lowrank) cases=("$target");; both) cases=(kinship lowrank);;
  *) echo 'Usage: bash run_without_slurm.sh both|kinship|lowrank' >&2; exit 1;; esac
for CASE in "${cases[@]}"; do
  if [[ "$CASE" == kinship ]]; then last=19; else last=22; fi
  if [[ "$MODE" == pilot ]]; then chrs=("$last"); else mapfile -t chrs < <(seq 1 "$last"); fi
  for chr in "${chrs[@]}"; do Rscript --vanilla run_chromosome.R "$CASE" "$chr"; done
  if [[ "$MODE" == full ]]; then Rscript --vanilla finalize_results.R "$CASE"; fi
done
