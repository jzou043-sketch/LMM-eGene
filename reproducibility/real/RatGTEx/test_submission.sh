#!/usr/bin/env bash
# Offline Slurm orchestration mock. No real sbatch invocation or network request.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
export RUN_ROOT="$(mktemp -d "${TMPDIR:-/tmp}/ratgtex_submit_test_XXXXXXXX")"
mkdir -p "$RUN_ROOT/raw"
printf '{}\n' > "$RUN_ROOT/raw/download_manifest.json"
export MOCK_COUNTER="$RUN_ROOT/counter"
export MOCK_CALLS="$RUN_ROOT/calls"
printf '7000\n' > "$MOCK_COUNTER"
sbatch() {
  local n
  n="$(< "$MOCK_COUNTER")"
  n=$((n+1))
  printf '%s\n' "$n" > "$MOCK_COUNTER"
  printf '%s\n' "$*" >> "$MOCK_CALLS"
  printf '%s\n' "$n"
}
export -f sbatch
export MAX_PARALLEL=4 B_PERM=20
bash submit_all.sh
source "$RUN_ROOT/submission.env"
[[ "$PREP_JOB" = 7001 && "$SCAN_JOB" = 7002 && "$FINAL_JOB" = 7003 ]]
grep -q -- '--dependency=afterok:7001 --array=1-20%4 submit_scan.sbatch' "$MOCK_CALLS"
grep -q -- '--dependency=afterok:7002 submit_finalize.sbatch' "$MOCK_CALLS"
if bash submit_all.sh; then echo 'FAIL: duplicate submission was accepted'; exit 1; fi
[[ "$(wc -l < "$MOCK_CALLS")" -eq 3 ]]
echo "PASS: prepare -> 20-autosome array (%4) -> global FDR dependency chain; duplicate submission refused."
echo "Synthetic mock records retained: $RUN_ROOT"
