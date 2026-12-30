#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

find_r() {
  local candidate
  for candidate in "${R_BIN:-}" "$(command -v Rscript 2>/dev/null || true)" \
                   "$HOME"/.conda/envs/R451/bin/Rscript; do
    if [[ -n "$candidate" && -x "$candidate" ]] &&
       "$candidate" --vanilla -e 'library(utils)' >/dev/null 2>&1; then
      printf '%s\n' "$candidate"
      return 0
    fi
  done
  return 1
}

find_python() {
  local candidate
  for candidate in "${PYTHON_BIN:-}" "$PWD/.venv/bin/python" \
                   "$HOME"/.conda/envs/bench_py/bin/python \
                   "$HOME"/.conda/envs/scientific-skills/bin/python3 \
                   "$(command -v python3 2>/dev/null || true)"; do
    if [[ -n "$candidate" && -x "$candidate" ]] &&
       "$candidate" -c 'import sys; assert sys.version_info >= (3, 10)' >/dev/null 2>&1; then
      printf '%s\n' "$candidate"
      return 0
    fi
  done
  return 1
}

R_BIN="$(find_r || true)"
[[ -n "$R_BIN" ]] || { echo 'No working Rscript found. Load R or set R_BIN.'; exit 1; }
export PATH="$(dirname "$R_BIN"):$PATH"

PYTHON_BASE="$(find_python || true)"
[[ -n "$PYTHON_BASE" ]] || { echo 'Python >= 3.10 required. Load a Python module or set PYTHON_BIN.'; exit 1; }

CRAN_MIRROR="${CRAN_MIRROR:-https://mirrors.tuna.tsinghua.edu.cn/CRAN}"
PIP_INDEX_URL="${PIP_INDEX_URL:-https://pypi.tuna.tsinghua.edu.cn/simple}"

if "$PYTHON_BASE" -c 'import numpy, pandas' >/dev/null 2>&1; then
  PYTHON_BIN="$PYTHON_BASE"
else
  if [[ ! -x .venv/bin/python ]] ||
     ! .venv/bin/python -c 'import sys; assert sys.version_info >= (3, 10)' >/dev/null 2>&1; then
    "$PYTHON_BASE" -m venv .venv
  fi
  .venv/bin/python -m pip install --index-url "$PIP_INDEX_URL" --upgrade pip
  .venv/bin/python -m pip install --index-url "$PIP_INDEX_URL" -r requirements.txt
  PYTHON_BIN="$PWD/.venv/bin/python"
fi
"$PYTHON_BIN" -c 'import numpy, pandas; assert __import__("sys").version_info >= (3, 10)'

mkdir -p Rlib logs
export R_LIBS_USER="$PWD/Rlib"
R_MODULE="${R_MODULE-}"
export CRAN_MIRROR
"$R_BIN" --vanilla install_R_deps.R

"$PYTHON_BIN" -m pip freeze > python_environment.txt
"$R_BIN" --vanilla -e 'writeLines(capture.output(sessionInfo()), "R_environment.txt")'

{
  printf 'export R_BIN=%q\n' "$R_BIN"
  printf 'export PYTHON_BIN=%q\n' "$PYTHON_BIN"
  printf 'export R_MODULE=%q\n' "$R_MODULE"
  printf 'export CRAN_MIRROR=%q\n' "$CRAN_MIRROR"
  printf 'export PIP_INDEX_URL=%q\n' "$PIP_INDEX_URL"
} > .server_local.env

echo "R:      $R_BIN"
echo "Python: $PYTHON_BIN"
echo "Dependencies installed. No RatGTEx data were downloaded by this setup step."
