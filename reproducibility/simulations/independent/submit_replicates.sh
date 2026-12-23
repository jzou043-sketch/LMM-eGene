#!/bin/bash
set -euo pipefail
cd "$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p logs

export N_REPS="${N_REPS:-1000}"
export REPS_PER_TASK="${REPS_PER_TASK:-25}"
export MAX_PARALLEL="${MAX_PARALLEL:-8}"
export OUTDIR="${OUTDIR:-results_independent_R1000}"
for name in N_REPS REPS_PER_TASK MAX_PARALLEL; do
  value="${!name}"
  if ! [[ "$value" =~ ^[1-9][0-9]*$ ]]; then echo "Invalid $name" >&2; exit 1; fi
done
CHUNKS=$(( (N_REPS + REPS_PER_TASK - 1) / REPS_PER_TASK ))
TASKS=$(( 21 * CHUNKS ))
echo "21 combinations x ${N_REPS} independent repeats = $((21 * N_REPS)) repeats"
echo "${TASKS} array tasks; at most ${MAX_PARALLEL} concurrently; ${REPS_PER_TASK} repeats/task"
echo "OUTDIR=${OUTDIR}"
sbatch --export=ALL --array="1-${TASKS}%${MAX_PARALLEL}" submit_independent_replicates.sbatch
