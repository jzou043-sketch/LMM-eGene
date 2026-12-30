#!/usr/bin/env bash
set -euo pipefail
if [[ -n "${R_MODULE:-}" ]]; then
  if ! type module >/dev/null 2>&1 && [[ -r /etc/profile.d/modules.sh ]]; then
    source /etc/profile.d/modules.sh
  fi
  type module >/dev/null 2>&1 || { echo 'module command is unavailable; preload R and set R_MODULE empty'; exit 1; }
  module load "$R_MODULE"
fi
: "${RUN_ROOT:?RUN_ROOT missing}"
: "${DATA_ROOT:?DATA_ROOT missing}"
: "${OUTDIR:?OUTDIR missing}"
export PYTHON_BIN="${PYTHON_BIN:-$PWD/.venv/bin/python}"
export R_LIBS_USER="$PWD/Rlib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export B_PERM="${B_PERM:-20}" ALPHA="${ALPHA:-0.05}" SEED="${SEED:-20261115}"
export MAX_GENES=Inf MAX_SNPS=Inf
command -v Rscript >/dev/null
[[ -x "$PYTHON_BIN" ]]
