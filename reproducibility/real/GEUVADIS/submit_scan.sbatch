#!/bin/bash
#SBATCH --job-name=lmm_real
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=120:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source server_environment.sh
: "${CASE:?CASE must be kinship or lowrank}"
echo "Start: $(date); node: $(hostname); case: $CASE; chromosome: $SLURM_ARRAY_TASK_ID"
Rscript --vanilla run_chromosome.R "$CASE" "$SLURM_ARRAY_TASK_ID"
echo "Finish: $(date)"
