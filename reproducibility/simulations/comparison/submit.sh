#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
: "${OUTDIR:?Set OUTDIR to an absolute project/scratch directory}"
[[ "$OUTDIR" = /* && "$OUTDIR" != / ]] || exit 1
mkdir -p "$OUTDIR" logs
test -w "$OUTDIR"
sha256sum --check SOURCE_SHA256SUMS.txt
export OUTDIR PROFILE=main INCLUDE_RAW="${INCLUDE_RAW:-1}"
[[ "$INCLUDE_RAW" =~ ^[01]$ ]] || exit 1
jid=$(sbatch --parsable --export=ALL --array="1-18%${MAX_PARALLEL:-1}" mixed.sbatch)
jid="${jid%%;*}"
echo "Array: $jid"
sbatch --export=ALL --dependency="afterany:$jid" summary.sbatch
echo "Output: $OUTDIR/summary"
