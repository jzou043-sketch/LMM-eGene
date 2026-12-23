#!/usr/bin/env bash
#SBATCH --job-name=mixed-summary
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/summary_%j.log
set -euo pipefail
cd "$SLURM_SUBMIT_DIR"
source server_environment.sh
export PROFILE=main
Rscript --vanilla assemble.R
if [[ "${INCLUDE_RAW:-0}" = 1 ]]; then
  Rscript --vanilla assemble.R cell
fi
Rscript --vanilla audit.R
if [[ "${INCLUDE_RAW:-0}" = 1 ]]; then
  Rscript --vanilla -e 'stopifnot(all(read.csv(file.path(Sys.getenv("OUTDIR"),"summary_cell","completion.csv"))$complete))'
fi
Rscript --vanilla -e 'stopifnot(all(read.csv(file.path(Sys.getenv("OUTDIR"),"summary","completion.csv"))$complete))'
Rscript --vanilla timing_summary.R
tar -czf "$OUTDIR/timing_results.tar.gz" -C "$OUTDIR" timing
