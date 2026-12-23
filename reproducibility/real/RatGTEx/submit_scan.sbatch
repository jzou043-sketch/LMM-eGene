#!/bin/bash
#SBATCH --job-name=rat_liver_scan
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=120:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source server_environment.sh
test -f "$DATA_ROOT/PREPARED_SUCCESS"
echo "Start: $(date); node: $(hostname); chr: $SLURM_ARRAY_TASK_ID; B=$B_PERM"
Rscript --vanilla run_chromosome.R kinship "$SLURM_ARRAY_TASK_ID"
echo "Finish: $(date)"
