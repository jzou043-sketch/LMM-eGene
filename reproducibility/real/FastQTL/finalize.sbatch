#!/usr/bin/env bash
#SBATCH --job-name=fastqtl_qvalue
set -euo pipefail
Rscript --vanilla "$1/finalize.R" "$2"
