#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
: "${RUN_ROOT:?Set RUN_ROOT to an absolute project/scratch directory on the SERVER}"
[[ "$RUN_ROOT" = /* ]] || { echo 'RUN_ROOT must be absolute'; exit 1; }
PYTHON_BIN="${PYTHON_BIN:-$PWD/.venv/bin/python}"
"$PYTHON_BIN" download_server.py --root "$RUN_ROOT/raw"
