#!/usr/bin/env bash
#SBATCH --job-name=mixed-v3
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --time=120:00:00
#SBATCH --output=logs/%A_%a.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source server_environment.sh
export WORKERS="$SLURM_CPUS_PER_TASK" PROFILE=main
if [[ -z "${KIN_BLAS:-}" && -d tools/blas/numpy.libs ]]; then
  KIN_BLAS=$(find "$PWD/tools/blas/numpy.libs" -name 'libscipy_openblas64*.so*' -print -quit)
  export KIN_BLAS
  export LD_LIBRARY_PATH="$PWD/tools/blas/numpy.libs:${LD_LIBRARY_PATH:-}"
fi
echo "Node $(hostname); workers: $WORKERS; BLAS: ${KIN_BLAS:-default}"
Rscript --vanilla benchmark.R "$SLURM_ARRAY_TASK_ID"
Rscript --vanilla reports.R "$SLURM_ARRAY_TASK_ID"
