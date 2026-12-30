#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT="$PWD"; ENV="$ROOT/native_env"
test -f "$ENV/include/Rmath.h" || { echo 'Run build_rmath.sh first'; exit 1; }
mkdir -p tools/fastqtl-source bin
if [[ ! -f tools/fastqtl-source/Makefile ]]; then
  tar -xzf vendor/FastQTL-4d03819.tar.gz -C tools/fastqtl-source
fi
cd tools/fastqtl-source
make -B -C lib/Tabix lib CC=gcc "CFLAGS=-O2 -fPIC -I$ENV/include"
mkdir -p obj bin
objects=()
while IFS= read -r file; do
  object="obj/$(basename "${file%.cpp}").o"
  g++ -O3 -std=c++11 -D_FAST_CORRELATION -Wno-deprecated-declarations \
    -Isrc -Ilib/Tabix -Ilib/Eigen -I"$ENV/include" -c "$file" -o "$object"
  objects+=("$object")
done < <(find src -name '*.cpp' -type f | sort)
g++ -O3 "${objects[@]}" lib/Tabix/libtabix.a "$ENV/lib/libRmath.a" -L"$ENV/lib" \
  -Wl,--disable-new-dtags -Wl,-rpath,'$ORIGIN/../native_env/lib' -lboost_program_options -lboost_iostreams \
  -lgsl -lgslcblas -lz -lm -pthread -o "$ROOT/bin/fastQTL"
cd "$ROOT"
ln -sfn "$ENV/bin/bgzip" bin/bgzip
ln -sfn "$ENV/bin/tabix" bin/tabix
# Upstream 4d03819 exits with 1 after printing the help page.
help_status=0
./bin/fastQTL --help > tools/fastqtl_help.txt 2>&1 || help_status=$?
if (( help_status > 1 )) || ! grep -q -- '--permute' tools/fastqtl_help.txt; then
  cat tools/fastqtl_help.txt >&2
  exit 1
fi
sha256sum vendor/FastQTL-4d03819.tar.gz bin/fastQTL > installed_FastQTL_SHA256.txt
echo 'Built official hall-lab/FastQTL commit 4d038190b296bc4f23c67cf216b3ca1fd41b83cc.'
echo 'Only build paths/link flags are supplied externally; statistical C++ sources are not patched.'
