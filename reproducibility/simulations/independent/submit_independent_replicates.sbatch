#!/bin/bash -l
#SBATCH --job-name=lmm_egene_rep
#SBATCH --partition=epyc
#SBATCH --array=1-840%8
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=120:00:00
#SBATCH --output=logs/%x_%A_%a.out
#SBATCH --error=logs/%x_%A_%a.err

set -euo pipefail
cd "${SLURM_SUBMIT_DIR}"
module purge
module load "${R_MODULE:-R/4.5.2}"
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export VECLIB_MAXIMUM_THREADS="${SLURM_CPUS_PER_TASK}"
export BLIS_NUM_THREADS="${SLURM_CPUS_PER_TASK}"
export N_REPS="${N_REPS:-1000}"
export REPS_PER_TASK="${REPS_PER_TASK:-25}"
export B_PERM="${B_PERM:-20}"
export OUTDIR="${OUTDIR:-results_independent_R1000}"

echo "Only method: LMM eGene"
echo "Node: $(hostname)  Task: ${SLURM_ARRAY_TASK_ID}  Start: $(date)"
Rscript --vanilla run_independent_replicates.R
echo "Finish: $(date)"
