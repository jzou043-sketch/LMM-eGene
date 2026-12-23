#!/usr/bin/env bash
#SBATCH --job-name=fastqtl_real
set -euo pipefail
"${PYTHON:-python3}" "$1/run_fastqtl.py" run "$2" "$SLURM_ARRAY_TASK_ID"
