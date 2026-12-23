#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
scripts="$PWD"
if (( $# != 3 )); then
    echo "Usage: bash submit.sh MODE ABS_INPUT_ROOT ABS_OUTPUT_DIR" >&2
    exit 2
fi
mode="$1"; input="$2"; out="$3"
[[ "$input" = /* && "$out" = /* ]] || { echo 'Use absolute input and output paths' >&2; exit 2; }
: "${PYTHON:=python3}" "${FASTQTL:=fastQTL}" "${BGZIP:=bgzip}" "${TABIX:=tabix}"
for exe in "$PYTHON" "$FASTQTL" "$BGZIP" "$TABIX" Rscript sbatch; do command -v "$exe" >/dev/null; done
"$PYTHON" -c 'import numpy'
if [[ "$mode" != onek_cell_pilot ]]; then
    Rscript --vanilla -e 'stopifnot(requireNamespace("jsonlite", quietly=TRUE), requireNamespace("qvalue", quietly=TRUE))'
fi
if [[ "$mode" == onek_cell && "${ALLOW_FULL_CELL:-0}" != 1 ]]; then
    echo 'Run onek_cell_pilot first and set ALLOW_FULL_CELL=1 after reviewing MaxRSS and wall time.' >&2
    exit 2
fi
export PYTHON FASTQTL BGZIP TABIX OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
extra=()
if [[ -n "${LMM_REFERENCE:-}" ]]; then extra+=(--reference "$LMM_REFERENCE"); fi
if [[ "${SAVE_NOMINAL:-0}" == 1 ]]; then extra+=(--save-nominal); fi
if [[ "$mode" == onek_cell* ]]; then
    memory="${MEMORY:-96G}"; wall="${WALLTIME:-48:00:00}"; jobs="${MAX_PARALLEL:-2}"
else
    memory="${MEMORY:-16G}"; wall="${WALLTIME:-24:00:00}"; jobs="${MAX_PARALLEL:-4}"
fi
n="$("$PYTHON" "$scripts/run_fastqtl.py" plan "$mode" "$input" "$out" --snps-per-tile "${SNPS_PER_TILE:-6000}" "${extra[@]}")"
mkdir -p "$out/logs"
opt=()
if [[ -n "${SLURM_PARTITION:-}" ]]; then opt+=(--partition="$SLURM_PARTITION"); fi
if [[ -n "${SLURM_ACCOUNT:-}" ]]; then opt+=(--account="$SLURM_ACCOUNT"); fi
scan="$(sbatch --parsable "${opt[@]}" --array="1-$n%$jobs" --cpus-per-task=1 --mem="$memory" --time="$wall" \
        --output="$out/logs/scan_%A_%a.out" --error="$out/logs/scan_%A_%a.err" "$scripts/scan.sbatch" "$scripts" "$out")"
echo "scan_job=$scan  mode=$mode  tasks=$n"
if [[ "$mode" != onek_cell_pilot ]]; then
    final="$(sbatch --parsable "${opt[@]}" --dependency="afterok:${scan%%;*}" --cpus-per-task=1 --mem=4G --time=01:00:00 \
           --output="$out/logs/final_%j.out" --error="$out/logs/final_%j.err" "$scripts/finalize.sbatch" "$scripts" "$out")"
    echo "finalize_job=$final"
fi
