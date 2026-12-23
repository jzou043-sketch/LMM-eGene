#!/usr/bin/env bash
set -euo pipefail
if [[ -n "${R_MODULE:-}" ]]; then
  if ! type module >/dev/null 2>&1 && [[ -r /etc/profile.d/modules.sh ]]; then source /etc/profile.d/modules.sh; fi
  type module >/dev/null 2>&1 || { echo 'module unavailable; preload R and export R_MODULE empty'; exit 1; }
  module load "$R_MODULE"
fi
: "${OUTDIR:?Set OUTDIR to an absolute project or scratch directory}"
[[ "$OUTDIR" = /* ]] || { echo 'OUTDIR must be absolute'; exit 1; }
export PYTHON_BIN="${PYTHON_BIN:-$PWD/native_env/bin/python}"
export FASTQTL_BIN_DIR="${FASTQTL_BIN_DIR:-$PWD/bin}"
export R_LIBS_USER="$PWD/Rlib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PROFILE="${PROFILE:-main}"
export GENE_BATCH_SIZE="${GENE_BATCH_SIZE:-15}" BLOCK_SIZE="${BLOCK_SIZE:-4}"
test -x "$PYTHON_BIN";command -v Rscript >/dev/null
