#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
[[ "$(uname -s)" = Linux && "$(uname -m)" = x86_64 ]] || { echo 'Linux x86_64 required'; exit 1; }
for x in Rscript curl tar make g++ gcc sha256sum; do command -v "$x" >/dev/null || { echo "Missing $x; load a compiler/R module"; exit 1; }; done
sha256sum --check SOURCE_SHA256SUMS.txt
mkdir -p tools bin Rlib logs
export R_LIBS_USER="$PWD/Rlib"
Rscript --vanilla install_R_dependencies.R
# A fresh R session is required after installing a package that was already loaded.
Rscript --vanilla check_dependencies.R
if [[ ! -x tools/bin/micromamba ]]; then
  curl --fail --location --retry 5 https://micro.mamba.pm/api/micromamba/linux-64/latest -o tools/micromamba.tar.bz2
  tar -xjf tools/micromamba.tar.bz2 -C tools bin/micromamba
fi
export MAMBA_ROOT_PREFIX="$PWD/tools/mamba_root"
ENV="$PWD/native_env"
if [[ ! -f "$ENV/conda-meta/history" ]]; then
  tools/bin/micromamba create --yes --override-channels --channel conda-forge --strict-channel-priority \
    --prefix "$ENV" python=3.11 pip numpy=2.2.6 msprime=1.3.4 'tskit>=0.6,<2' \
    gsl=2.7 boost-cpp=1.78 zlib htslib=1.21 gfortran_linux-64 pcre2 libcurl bzip2 xz
fi
tools/bin/micromamba list --prefix "$ENV" --explicit > installed_native_environment.txt
"$ENV/bin/python" -c 'import numpy,msprime,tskit; print(numpy.__version__,msprime.__version__,tskit.__version__)'
# Obtain an isolated ILP64 BLAS without changing the Python used by msprime.
if [[ ! -d tools/blas/numpy.libs ]]; then
  "$ENV/bin/python" -m pip install --no-deps --only-binary=:all: --target tools/blas numpy==2.2.6
fi
export KIN_BLAS
KIN_BLAS=$(find "$PWD/tools/blas/numpy.libs" -name 'libscipy_openblas64*.so*' -print -quit)
test -s "$KIN_BLAS"
export LD_LIBRARY_PATH="$PWD/tools/blas/numpy.libs:${LD_LIBRARY_PATH:-}"
bash build_rmath.sh
bash build_fastqtl.sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 Rscript --vanilla verify_kinship.R
echo 'Setup and boundary regression checks passed. No benchmark data have been screened.'
