#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
ROOT="$PWD";ENV="$ROOT/native_env";SOURCE="$ROOT/tools/R-4.5.1"
if [[ ! -f "$SOURCE/configure" ]]; then tar -xzf vendor/R-4.5.1.tar.gz -C tools; fi
if [[ ! -f "$SOURCE/src/nmath/standalone/libRmath.a" ]]; then
  FC="$(command -v gfortran || true)"
  if [[ -z "$FC" ]]; then FC="$ENV/bin/x86_64-conda-linux-gnu-gfortran"; fi
  test -x "$FC" || { echo 'No Fortran compiler available for the R source configure step'; exit 1; }
  cd "$SOURCE"
  CC=gcc CXX=g++ FC="$FC" F77="$FC" CPPFLAGS="-I$ENV/include" LDFLAGS="-L$ENV/lib -Wl,-rpath,$ENV/lib" \
    ./configure --with-x=no --with-readline=no --with-blas=no --with-lapack=no \
      --with-recommended-packages=no --without-tcltk --disable-java \
      --without-cairo --without-libpng --without-jpeglib --without-libtiff \
      > "$ROOT/tools/Rmath_configure.log" 2>&1
  make -C src/nmath/standalone static > "$ROOT/tools/Rmath_build.log" 2>&1
fi
mkdir -p "$ENV/include" "$ENV/lib"
cp "$SOURCE/src/include/Rmath.h" "$ENV/include/Rmath.h"
cp "$SOURCE/src/nmath/standalone/libRmath.a" "$ENV/lib/libRmath.a"
echo 'Built standalone Rmath from bundled official R 4.5.1 sources, without modifying mathematical routines.'
