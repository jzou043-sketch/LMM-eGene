#!/bin/bash
#SBATCH --job-name=rat_liver_FDR
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source server_environment.sh
Rscript --vanilla finalize_results.R kinship
echo "Final results: $OUTDIR/kinship/global_results"
