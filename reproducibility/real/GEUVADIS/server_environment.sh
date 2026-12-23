#!/bin/bash
# Sourced by the job scripts. No installation occurs inside jobs.
set -euo pipefail
if ! command -v module >/dev/null 2>&1 && [[ -f /etc/profile.d/modules.sh ]]; then
  source /etc/profile.d/modules.sh
fi
if command -v module >/dev/null 2>&1; then
  module load "${R_MODULE:-R/4.5.2}"
fi
if ! command -v Rscript >/dev/null 2>&1; then
  echo 'Rscript not found: load your R module or add R to PATH' >&2
  exit 1
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1
