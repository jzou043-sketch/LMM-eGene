#!/bin/bash
#SBATCH --job-name=lmm_real_fdr
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source server_environment.sh
: "${CASE:?CASE must be kinship or lowrank}"
Rscript --vanilla finalize_results.R "$CASE"
