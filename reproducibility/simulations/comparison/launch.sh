#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export OUTDIR="${OUTDIR:-$PWD/results}"
export MAX_PARALLEL="${MAX_PARALLEL:-1}" INCLUDE_RAW="${INCLUDE_RAW:-1}"
[[ "$OUTDIR" = /* && "$OUTDIR" != / && "$PWD$OUTDIR" != *[[:space:]]* ]] || {
  echo "Use absolute paths without whitespace." >&2
  exit 1
}
[[ "$MAX_PARALLEL" =~ ^([1-9]|1[0-8])$ && "$INCLUDE_RAW" =~ ^[01]$ ]] || {
  echo "MAX_PARALLEL must be 1..18 and INCLUDE_RAW must be 0 or 1." >&2
  exit 1
}
for tool in Rscript sbatch sha256sum; do
  command -v "$tool" >/dev/null || { echo "Missing $tool; load the R and Slurm modules."; exit 1; }
done
mkdir -p "$OUTDIR" logs
if [[ ! -w "$OUTDIR" || -n "$(ls -A "$OUTDIR")" ]]; then
  echo "OUTDIR must be empty and writable: $OUTDIR" >&2
  exit 1
fi
unset PYTHON_BIN FASTQTL_BIN_DIR KIN_BLAS CPP_CACHE FASTQTL_TMPDIR
export BLOCK_SIZE=4 GENE_BATCH_SIZE=15
echo "Code: $PWD"
echo "Results: $OUTDIR"
echo "Optional raw-cell FastQTL: $INCLUDE_RAW"
df -h "$OUTDIR"
sha256sum --quiet --check SOURCE_SHA256SUMS.txt
bash setup_server.sh 2>&1 | tee logs/setup.log
for exe in bin/fastQTL bin/tabix bin/bgzip native_env/bin/python; do
  test -x "$exe" || { echo "Missing executable: $exe"; exit 1; }
done
printf '%s\n' "OUTDIR=$OUTDIR" "INCLUDE_RAW=$INCLUDE_RAW" "MAX_PARALLEL=$MAX_PARALLEL" > logs/run_settings.txt
bash submit.sh 2>&1 | tee logs/submission.log
