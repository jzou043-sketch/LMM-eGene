#!/usr/bin/env bash
# Local (no-Slurm) runner: prepare -> chromosomes 1-20 -> global FDR.
# Same stages and environment variables as submit_all.sh, but runs processes here.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

log() { printf '[%s] %s\n' "$(date '+%F %T')" "$*"; }
die() { log "ERROR: $*"; exit 1; }

: "${RUN_ROOT:?Set RUN_ROOT to an absolute project/scratch directory on this server}"
[[ "$RUN_ROOT" = /* ]] || die 'RUN_ROOT must be absolute'
export RUN_ROOT="$(realpath -m "$RUN_ROOT")"
export DATA_ROOT="${DATA_ROOT:-$RUN_ROOT/prepared}"
export OUTDIR="${OUTDIR:-$RUN_ROOT/results}"
[[ "$DATA_ROOT" = /* && "$OUTDIR" = /* ]] || die 'DATA_ROOT and OUTDIR must be absolute'

if [[ -f .server_local.env ]]; then
  saved_r="${R_BIN:-}"
  saved_py="${PYTHON_BIN:-}"
  # shellcheck disable=SC1091
  source .server_local.env
  [[ -n "$saved_r" ]] && R_BIN="$saved_r"
  [[ -n "$saved_py" ]] && PYTHON_BIN="$saved_py"
fi

if [[ -z "${R_BIN:-}" ]]; then
  for candidate in "$(command -v Rscript 2>/dev/null || true)" \
                   "$HOME"/.conda/envs/R451/bin/Rscript; do
    if [[ -n "$candidate" && -x "$candidate" ]] &&
       "$candidate" --vanilla -e 'library(utils)' >/dev/null 2>&1; then
      R_BIN="$candidate"
      break
    fi
  done
fi
[[ -n "${R_BIN:-}" && -x "$R_BIN" ]] || die 'No working Rscript; set R_BIN'
export R_BIN
export PATH="$(dirname "$R_BIN"):$PATH"
export R_MODULE=

if [[ -z "${PYTHON_BIN:-}" ]]; then
  for candidate in "$PWD/.venv/bin/python" \
                   "$HOME"/.conda/envs/bench_py/bin/python \
                   "$HOME"/.conda/envs/scientific-skills/bin/python3 \
                   "$(command -v python3 2>/dev/null || true)"; do
    if [[ -n "$candidate" && -x "$candidate" ]] &&
       "$candidate" -c 'import sys, numpy, pandas; assert sys.version_info >= (3, 10)' >/dev/null 2>&1; then
      PYTHON_BIN="$candidate"
      break
    fi
  done
fi
[[ -n "${PYTHON_BIN:-}" && -x "$PYTHON_BIN" ]] ||
  die 'No Python >= 3.10 with numpy/pandas; run setup_server.sh or set PYTHON_BIN'
"$PYTHON_BIN" -c 'import sys, numpy, pandas; assert sys.version_info >= (3, 10)'
export PYTHON_BIN
"$R_BIN" --vanilla -e 'quit(status = !(requireNamespace("Rcpp", quietly = TRUE) &&
  requireNamespace("jsonlite", quietly = TRUE)))' ||
  die 'Rcpp/jsonlite missing; run setup_server.sh'

export R_LIBS_USER="$PWD/Rlib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
       VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export B_PERM="${B_PERM:-20}" ALPHA="${ALPHA:-0.05}" SEED="${SEED:-20261115}"
export MAX_GENES="${MAX_GENES:-Inf}" MAX_SNPS="${MAX_SNPS:-Inf}"
export ALLOW_GENE_FAILURES="${ALLOW_GENE_FAILURES:-0}"
[[ "$ALLOW_GENE_FAILURES" =~ ^[01]$ ]] || die 'ALLOW_GENE_FAILURES must be 0 or 1'
MAX_PARALLEL="${MAX_PARALLEL:-20}"
[[ "$MAX_PARALLEL" =~ ^[1-9][0-9]*$ ]] || die 'Invalid MAX_PARALLEL'
[[ "$B_PERM" =~ ^[1-9][0-9]*$ ]] || die 'Invalid B_PERM'
STAGE="${STAGE:-all}"
case "$STAGE" in all|prepare|scan|finalize) ;; *) die "Invalid STAGE: $STAGE" ;; esac

EXPECTED_SAMPLES="${EXPECTED_SAMPLES:-411}"
MAF="${MAF:-0.05}"
MISSING="${MISSING:-0.05}"
WINDOW="${WINDOW:-1000000}"
GRM_SPACING="${GRM_SPACING:-50000}"
GRM_WINDOW="${GRM_WINDOW:-500000}"
GRM_R2="${GRM_R2:-0.2}"
MIN_GRM="${MIN_GRM:-1000}"

[[ -f "$RUN_ROOT/raw/download_manifest.json" ]] ||
  die "Missing $RUN_ROOT/raw/download_manifest.json; run download_server.sh first"

LOCAL_ENV="$RUN_ROOT/local_submission.env"
if [[ -f "$LOCAL_ENV" ]]; then
  previous_pid="$(sed -n 's/^LOCAL_PID=//p' "$LOCAL_ENV" | head -1)"
  if [[ -n "$previous_pid" ]] && kill -0 "$previous_pid" 2>/dev/null; then
    die "A local run is already active (PID $previous_pid)"
  fi
  [[ "${RESUME:-0}" == 1 ]] ||
    die "Previous local run record exists; set RESUME=1 to continue with $RUN_ROOT"
fi

mkdir -p "$OUTDIR" logs
STAMP="$(date +%Y%m%d_%H%M%S)"
LOGDIR="$PWD/logs/local_${STAMP}_$$"
mkdir -p "$LOGDIR"

{
  printf 'LOCAL_PID=%s\n' "$$"
  printf 'START=%s\n' "$(date '+%F %T')"
  printf 'COMMAND=%q\n' "$0 $*"
  printf 'RUN_ROOT=%q\n' "$RUN_ROOT"
  printf 'DATA_ROOT=%q\n' "$DATA_ROOT"
  printf 'OUTDIR=%q\n' "$OUTDIR"
  printf 'LOGDIR=%q\n' "$LOGDIR"
  printf 'R_BIN=%q\n' "$R_BIN"
  printf 'PYTHON_BIN=%q\n' "$PYTHON_BIN"
  printf 'B_PERM=%q\n' "$B_PERM"
  printf 'MAX_PARALLEL=%q\n' "$MAX_PARALLEL"
  printf 'ALLOW_GENE_FAILURES=%q\n' "$ALLOW_GENE_FAILURES"
} > "$LOCAL_ENV"

{
  printf 'export RUN_ROOT=%q\n' "$RUN_ROOT"
  printf 'export DATA_ROOT=%q\n' "$DATA_ROOT"
  printf 'export OUTDIR=%q\n' "$OUTDIR"
  printf 'export PYTHON_BIN=%q\n' "$PYTHON_BIN"
  printf 'export R_BIN=%q\n' "$R_BIN"
  printf 'export R_MODULE=\n'
  printf 'export B_PERM=%q ALPHA=%q SEED=%q\n' "$B_PERM" "$ALPHA" "$SEED"
  printf 'export ALLOW_GENE_FAILURES=%q\n' "$ALLOW_GENE_FAILURES"
  printf 'PREP_JOB=%q\nSCAN_JOB=%q\nFINAL_JOB=%q\n' 'local_prepare' 'local_array' 'local_finalize'
  printf 'CODE_DIR=%q\n' "$PWD"
} > "$RUN_ROOT/submission.env"

log "Local run $$: RUN_ROOT=$RUN_ROOT"
log "R=$R_BIN"
log "Python=$PYTHON_BIN"
log "B_PERM=$B_PERM MAX_PARALLEL=$MAX_PARALLEL STAGE=$STAGE ALLOW_GENE_FAILURES=$ALLOW_GENE_FAILURES"
log "Logs=$LOGDIR"

if [[ "$STAGE" == all || "$STAGE" == prepare ]]; then
  if [[ -f "$DATA_ROOT/PREPARED_SUCCESS" ]]; then
    log 'Preparation already complete; skipping'
  else
    if [[ -d "$DATA_ROOT" ]] && [[ -n "$(find "$DATA_ROOT" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
      die "Incomplete preparation exists in $DATA_ROOT; inspect it and use a fresh RUN_ROOT"
    fi
    log "Preparing inputs (log: $LOGDIR/prepare.log)"
    "$PYTHON_BIN" -u prepare_ratgtex.py --raw "$RUN_ROOT/raw" --out "$DATA_ROOT" \
      --expected-samples "$EXPECTED_SAMPLES" --maf "$MAF" --missing "$MISSING" \
      --window "$WINDOW" --grm-spacing "$GRM_SPACING" --grm-window "$GRM_WINDOW" \
      --grm-r2 "$GRM_R2" --min-grm "$MIN_GRM" > "$LOGDIR/prepare.log" 2>&1 ||
      die "Preparation failed; inspect $LOGDIR/prepare.log"
    log 'Preparation complete'
  fi
fi
[[ "$STAGE" == all || "$STAGE" == scan || "$STAGE" == finalize ]] || exit 0
[[ -f "$DATA_ROOT/PREPARED_SUCCESS" ]] || die 'PREPARED_SUCCESS missing; run the prepare stage first'

if [[ "$STAGE" == all || "$STAGE" == scan ]]; then
  for d in "$OUTDIR/kinship"/chr*; do
    [[ -d "$d/.RUNNING.lock" ]] || continue
    chr="$(basename "$d" | sed 's/^chr0*//')"
    if pgrep -f "run_chromosome.R kinship ${chr}([^0-9]|$)" >/dev/null 2>&1; then
      die "chr$chr still appears to be running; refusing to remove $d/.RUNNING.lock"
    fi
    log "Removing stale lock $d/.RUNNING.lock"
    rmdir "$d/.RUNNING.lock" 2>/dev/null || rm -rf "$d/.RUNNING.lock"
  done

  log "Scanning chromosomes 1-20 with $MAX_PARALLEL parallel process(es)"
  seq 1 20 | xargs -P "$MAX_PARALLEL" -I@ bash -c '
    chr="$1"; logdir="$2"; rbin="$3"
    tag="$(printf "chr%02d" "$chr")"
    "$rbin" --vanilla run_chromosome.R kinship "$chr" > "$logdir/$tag.log" 2>&1
    printf "%s\n" "$?" > "$logdir/$tag.status"
  ' _ @ "$LOGDIR" "$R_BIN"

  failed=0
  for chr in $(seq 1 20); do
    tag="$(printf 'chr%02d' "$chr")"
    status_file="$LOGDIR/$tag.status"
    if [[ ! -f "$status_file" || "$(cat "$status_file")" != 0 ]]; then
      failed=$((failed + 1))
      log "$tag FAILED; see $LOGDIR/$tag.log"
    else
      log "$tag complete"
    fi
  done
  (( failed == 0 )) || die "$failed chromosome job(s) failed; fix and rerun with RESUME=1"
fi

if [[ "$STAGE" == all || "$STAGE" == finalize ]]; then
  for chr in $(seq 1 20); do
    [[ -f "$OUTDIR/kinship/$(printf 'chr%02d' "$chr")/SUCCESS" ]] ||
      die "chr$chr has no SUCCESS; cannot finalize"
  done
  log "Computing pooled original FDR (log: $LOGDIR/finalize.log)"
  "$R_BIN" --vanilla finalize_results.R kinship > "$LOGDIR/finalize.log" 2>&1 ||
    die "Finalize failed; inspect $LOGDIR/finalize.log"
  [[ -f "$OUTDIR/kinship/global_results/SUCCESS" ]] || die 'Global SUCCESS marker missing'
fi

{
  printf 'END=%s\n' "$(date '+%F %T')"
  printf 'STATUS=DONE\n'
  printf 'GLOBAL_RESULTS=%s\n' "$OUTDIR/kinship/global_results"
} >> "$LOCAL_ENV"
log "DONE: $OUTDIR/kinship/global_results"
