#!/bin/bash
#SBATCH --job-name=rat_liver_prep
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=48:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source server_environment.sh
"$PYTHON_BIN" -u prepare_ratgtex.py --raw "$RUN_ROOT/raw" --out "$DATA_ROOT" \
  --expected-samples 411 --maf 0.05 --missing 0.05 --window 1000000 \
  --grm-spacing 50000 --grm-window 500000 --grm-r2 0.2 --min-grm 1000
echo "Preparation complete: $(date)"
