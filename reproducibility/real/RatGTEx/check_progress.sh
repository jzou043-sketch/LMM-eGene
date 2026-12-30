#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
: "${RUN_ROOT:?Set RUN_ROOT to the submitted run directory}"
if [[ -f "$RUN_ROOT/submission.env" ]]; then
  source "$RUN_ROOT/submission.env"
  printf 'Prepare=%s Scan=%s Final=%s\n' "$PREP_JOB" "$SCAN_JOB" "$FINAL_JOB"
fi
if command -v squeue >/dev/null; then squeue -u "$USER"; fi
for c in $(seq 1 20); do
  d="${OUTDIR:-$RUN_ROOT/results}/kinship/$(printf 'chr%02d' "$c")"
  if [[ -f "$d/SUCCESS" ]]; then
    printf 'chr%02d COMPLETE\n' "$c"
  elif [[ -f "$d/progress.txt" ]]; then
    printf 'chr%02d ' "$c"
    tr '\n' ' ' < "$d/progress.txt"
    printf '\n'
  else
    printf 'chr%02d not started\n' "$c"
  fi
done
if [[ -f "${OUTDIR:-$RUN_ROOT/results}/kinship/global_results/SUCCESS" ]]; then
  echo 'GLOBAL FDR COMPLETE'
fi
