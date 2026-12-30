# Browser kernel and validation

The published site is the parent directory. Serve the repository through a static HTTP server. It contains the compiled browser assets; no build is required to run it.

## Rebuild

Use Node.js 22+ and npm, WASI SDK 35, and the Eigen headers included with RcppEigen 0.3.4.0.2. Run in this directory:

```sh
npm ci
export WASI_SDK_PATH=/path/to/wasi-sdk
export EIGEN_INCLUDE="$(Rscript -e 'cat(system.file("include",package="RcppEigen"))')"
npm run build
npm test
```

Tests additionally require R, Rcpp, RcppEigen and the R C++ build toolchain. Set RSCRIPT to the Rscript executable if necessary. The build writes scan.wasm and worker.js into the parent directory. Use npm run bundle to rebuild only the JS worker. The same scripts accept a local development layout with assets in site/ instead.

## Numerical scope

kernel.cjs extracts the C++ profile, Brent search, scan, cache, boundary logic and ACAT loop from the root LMM_eGene.R. The Rcpp wrappers, R input processing and OpenMP scheduling are not executed in the browser. bridge.cpp supplies single worker bindings, design checks, Eigen cross products and the symmetric eigensolver. core.cjs aligns IDs, adds the intercept, computes two sided t probabilities using the incomplete beta function and applies BH once over the complete test set. Browser code does not perform QR residualization or permutation sampling.

check.cjs writes the three example inputs to a temporary directory, runs the actual R file via verify-acat.R and compares all 360 genes. It checks gene and lead SNP identity, degrees of freedom, fit status, variances, lambda, lead P, ACAT P, BH and eGene calls. It also checks one SNP per gene. Floating point results are not bit identical (eigenvectors, operation order and math libraries differ); near a cutoff, check sensitive results in R. This is numerical agreement testing, not a claim of FDR calibration in any dataset.
