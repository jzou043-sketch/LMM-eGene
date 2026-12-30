#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
file=vendor/R-4.5.1.tar.gz
if [[ ! -f "$file" ]]; then
  tmp=$(mktemp vendor/r-source.XXXXXXXX)
  trap 'rm -f "$tmp"' EXIT
  curl --fail --location --retry 3 https://cran.r-project.org/src/base/R-4/R-4.5.1.tar.gz -o "$tmp"
  expected=$(awk '$2=="vendor/R-4.5.1.tar.gz" {print $1}' SOURCE_SHA256SUMS.txt)
  printf '%s  %s\n' "$expected" "$tmp" | sha256sum --check
  mv "$tmp" "$file"
fi
sha256sum --check SOURCE_SHA256SUMS.txt
