# LMM eGene: independent simulation repeats

Only LMM eGene is evaluated. FastQTL, ClipperQTL, EMMAX and lmer are NOT run.
The original Desktop/LMM-eGene code and old results are not modified.

## Design

| Setting | Subjects | Genes | SNPs/gene |
| --- | ---: | ---: | ---: |
| 1 | 500 | 1000 | 1000 |
| 2 | 200 | 1000 | 1000 |
| 3 | 1000 | 1000 | 1000 |
| 4 | 500 | 500 | 1000 |
| 5 | 500 | 2000 | 1000 |
| 6 | 500 | 1000 | 500 |
| 7 | 500 | 1000 | 2000 |

Each setting has subject_ri, kinship and lowrank scenarios. Each combination has
1000 independently regenerated datasets for calibration and another 1000 for
eGene evaluation. Thus there are 21,000 independent repeats and 42,000 datasets.
One repeat comprises BOTH a null dataset and a causal dataset, not two repeats.

Genotypes, expression, covariates and random effects are regenerated in every
repeat. Kinship matrices / low-rank designs are also regenerated. Seeds have
fixed, nonoverlapping strides independent of task chunk size. The data-generating
models match the earlier benchmark: independent binomial SNPs with MAF uniform
on [0.05, 0.5]; independent Gaussian random effects and errors; 50 cells/subject;
two covariates plus intercept; 10% causal probability/gene; one causal SNP per
causal gene; SNP effect 0.8; random-effect SD 0.7; error SD 1; low rank 20.
The causal gene count is random, not constrained to exactly 10%.

LMM eGene uses B=20 background permutations per causal dataset, fixing its
gene-specific null variance estimate during that dataset's permutations.
This is NOT 1000 permutations and NOT reuse of one dataset 1000 times.

## Estimator and interpretation

Subject RI always uses the existing residual ANOVA estimator.
Default VC_ESTIMATOR=legacy_he preserves the previous kinship/lowrank results:
the original code solves unconstrained HE moments and truncates negative values.
This must NOT be described as true REHE in a manuscript.
Optional VC_ESTIMATOR=rehe uses the nonnegative constrained two-component moment
solution, including boundary optima. This is a methodological change, so use a
different OUTDIR when changing this option. Zero residual variance is floored at
machine epsilon for covariance inversion, as in the original implementation.

The original background FDR rule and genotype-row permutations are retained.
The program measures their empirical behavior; it does not establish a general
FDR guarantee or exchangeability under realistic population structure.
The existing B-sensitivity figure is not replaced by this experiment.

## Upload and install

Upload the whole ZIP to your server home, then:

```bash
mkdir -p ~/LMM-eGene-independent-run
cd ~/LMM-eGene-independent-run
unzip ~/LMM-eGene-independent-replicates.zip
cd LMM-eGene-independent-replicates
module load slurm/24.11.1
module load R/4.5.2
Rscript --vanilla install_dependencies.R
mkdir -p logs
```

Rcpp is the only required R package. A C++ compiler is required. No other QTL
software is needed. If unzip reports existing files, avoid overwriting an active
experiment's scripts; use a new project folder for a revised code version.

## Small server smoke test: all three scenarios

```bash
OUTDIR=results_smoke N_REPS=2 REPS_PER_TASK=2 \
TEST_SUBJECTS=40 TEST_GENES=20 TEST_SNPS=30 CELLS_PER_SUBJECT=5 \
R_LOWRANK=4 B_PERM=3 \
sbatch --export=ALL --array=1-3%3 submit_independent_replicates.sbatch
```

Wait until those three tasks finish. Then:

```bash
N_REPS=2 Rscript --vanilla summarize_independent_replicates.R results_smoke
cat results_smoke/summary/completion.csv
```

The first three combinations should have two successes each. The other 18 are
marked missing because this is intentionally a smoke test of setting 1 only.
Testing overrides produce test_grid_* directories and cannot overwrite formal
settings. They are not part of the formal seven-setting results.
Smoke tests verify execution only. With very few genes and the conservative
one-count FDR offset, zero discoveries/zero Power can be expected; these small
tests must not be used to judge statistical performance.

## Formal 1000 repeats per combination

```bash
N_REPS=1000 REPS_PER_TASK=25 B_PERM=20 MAX_PARALLEL=8 \
OUTDIR=results_independent_R1000 VC_ESTIMATOR=legacy_he \
bash submit_replicates.sh
```

To evaluate the corrected REHE option instead, explicitly use:

```bash
N_REPS=1000 REPS_PER_TASK=25 B_PERM=20 MAX_PARALLEL=8 \
OUTDIR=results_independent_R1000_REHE VC_ESTIMATOR=rehe \
bash submit_replicates.sh
```

Do not merge these two estimator versions into one set of 1000 repeats.

Default scheduling: 840 array tasks, 25 repeats/task, at most 8 concurrently.
Each task requests 1 CPU, 64 GB and a five-day wall limit. Five days is the limit
PER TASK, not an estimate of total project completion time. Resources and the
epyc partition can be changed in the sbatch file. Measure smoke/pilot times
before estimating the total budget. The launcher computes the array length when
N_REPS or REPS_PER_TASK changes; do not rely on the sbatch default array then.
Slurm may limit queued jobs or array size; adjust chunk size to match your site's
limits (e.g., REPS_PER_TASK=50 produces 420 tasks).

## Progress and resume

```bash
squeue -u "$USER"
find results_independent_R1000 -type f -name 'repeat_*.rds' | wc -l
N_REPS=1000 Rscript --vanilla summarize_independent_replicates.R results_independent_R1000
```

The checkpoint file count includes failures. Use summary/completion.csv for
successful, failed and missing counts. Log lines identify repeat starts, seeds,
finishes and errors. Re-run the SAME submission command and OUTDIR to skip
successful repeats and retry failed ones. Code/configuration hashes are checked;
changed code or settings require a new OUTDIR.

Each repeat has a temporary directory lock. A time-limit kill or node failure
can leave a lock behind. ONLY after confirming no tasks for this OUTDIR remain
active, remove stale empty locks and resubmit:

```bash
find results_independent_R1000 -type d -name 'repeat_*.rds.lock' -empty -delete
```

Never remove locks belonging to active tasks. Never run overlapping summary
commands for the same output directory.

## Final summary

After all tasks finish:

```bash
N_REPS=1000 REQUIRE_COMPLETE=true \
Rscript --vanilla summarize_independent_replicates.R results_independent_R1000
```

| Output under summary/ | Contents |
| --- | --- |
| completion.csv | 21 combinations, successes/failures/missing; complete flag |
| repeat_status.csv | Every repeat's status, warning and error |
| per_repeat_type1_error.csv | Null rejection rates at 0.05, 0.01, 0.001, 0.0001 |
| per_repeat_gene_FDP_power.csv | TP, FP, FN, causal count, FDP, Power |
| summary_type1_error.csv | Mean per-repeat error rate, SD, MCSE, 95% interval |
| summary_FDR.csv | Mean FDP (empirical FDR), SD, MCSE, 95% interval |
| summary_power.csv | Mean Power, SD, MCSE, 95% interval |
| per_repeat_lambda_gc.csv / summary_lambda_gc.csv | GC calibration |
| per_repeat_runtime.csv / summary_runtime.csv | Simulation, scans, permutations and total time |
| configuration.rds | Code fingerprints, estimator, software and simulation settings |

MCSE = SD of independent-repeat metrics / sqrt(number of defined repeats).
Approximate 95% intervals use a t multiplier. SNP tests within a simulated
dataset are NOT treated as independent repetitions for the MCSE. Bounds are not
clipped to [0,1]; zero observed variation is not proof of exact zero risk.
FDP is zero for zero discoveries. Power is NA when a repeat has no causal genes;
the summary reports how many defined repeats were used. Invalid SNP p values
are counted explicitly. Invalid gene/permutation statistics cause a failed
repeat rather than silently declaring no discoveries.

Partial summaries explicitly report missing/failed repeats. Such means are
conditional on successful runs, can be biased, and must not be used as final
paper results. REQUIRE_COMPLETE=true exits with an error until all 21 x 1000
repeats succeed. Failures are never converted to zero FDP or zero Power.

Expression, genotype and every SNP p value are not retained: each repeat stores
compact metrics, provenance and status in repeat_XXXX.rds. SAVE_QQ=true optionally
stores up to 1000 QQ points per repeat inside those checkpoints, not a full
p-value matrix. Nothing here automatically writes or draws figures.
