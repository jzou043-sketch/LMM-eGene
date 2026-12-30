# Remaining real datasets: strict original LMM eGene core

## Scope

This package runs ONLY the two remaining prepared datasets:

| Case | Dataset folders | Autosome tasks | Prepared samples | Genes | Gene-SNP tests |
| --- | --- | --- | --- | --- | --- |
| kinship | AIL_HIP_chr1 ... AIL_HIP_chr19 | 19 | 208 mice | 11,276 | 5,986,756 |
| lowrank | GEUVADIS_chr1 ... GEUVADIS_chr22 | 22 | 421 donors | 15,501 | 71,841,690 |

These counts were checked against manifests in the user's uploaded lmm_ready.zip.
No OneK1K jobs are submitted. Existing OneK1K outputs are not read or modified.
No raw-data conversion, genotype regeneration, K construction or U estimation is
performed. The package reads the EXISTING converted binary inputs directly.
Do not point DATA_ROOT to the original download directory: it must contain the
converted AIL_HIP_chr* and GEUVADIS_chr* directories from lmm_ready.zip.

## Exact computational core

The included lmm_egene_subject_ri_rcpp.R is byte-for-byte identical to:
./lmm_egene_subject_ri_rcpp.R
MD5: 232a369f23dc5e1af0d0cd500ef8e3d2.
The original file is not edited, monkey-patched or replaced by a new estimator.

Kinship calls:
- scan_one_gene_lmm_kinship(..., lambda=NULL, eig=chromosome_eigen)
- permutation_T_for_many_genes_kinship(..., lambda=observed_lambda, B=20)

Low rank calls:
- scan_one_gene_lmm_lowrank(..., lambda=NULL, Z_re=existing_U)
- permutation_T_for_many_genes_lowrank(..., lambda=observed_lambda, B=20)

Each dataset is separately finalized with the original contrastive_fdr(...,
conservative=TRUE), pooled over ALL its required chromosomes. AIL, GEUVADIS and
OneK1K are NOT pooled into one FDR family. No chromosome-specific q values are
silently concatenated. Original q estimates above 1, if produced, are retained.

IMPORTANT STATISTICAL LIMITATIONS PRESERVED BY REQUEST:
1. Functions named REHE in this exact core solve an unconstrained HE moment
   equation and truncate negative variance estimates. This is NOT the genuinely
   constrained nonnegative REHE optimizer. The wrapper does not silently change
   it. See https://pmc.ncbi.nlm.nih.gov/articles/PMC8604792/ for the distinction.
2. Original background functions permute genotype sample rows, holding X and
   K/U fixed. Exchangeability is not established for related individuals or
   genotype-covariate structure. Therefore selected eGenes and q values reproduce
   the requested algorithm; they are not a proof of valid real-data FDR control.
3. The original background API returns gene maxima only. The wrapper validates
   every observed SNP result and all background maxima, but cannot audit each
   background SNP without changing that API. Invalid observed SNPs stop a gene;
   they are not silently removed or treated as nonsignificant.

No alternative background or estimator is enabled automatically. No pseudobulk,
FastQTL, ClipperQTL, EMMAX or other comparator is run by this package.

## Installation and input location

Upload ONLY this new code ZIP, since your real data is already on the server.
Extract it into a NEW code directory. Do not overwrite the running OneK1K code.

```bash
cd ~
unzip LMM-eGene-kinship-lowrank-server.zip
cd LMM-eGene-kinship-lowrank-server

# Enter the real existing server path, not a Windows path:
read -r -p "Absolute path to existing lmm_ready: " DATA_ROOT
export DATA_ROOT
test -f "$DATA_ROOT/AIL_HIP_chr19/CONVERSION_COMPLETE"
test -f "$DATA_ROOT/GEUVADIS_chr22/CONVERSION_COMPLETE"

# On a module cluster, default R_MODULE is R/4.5.2; override if necessary.
# Without modules, Rscript must already be on PATH.
source server_environment.sh
Rscript --vanilla install_R_deps.R
Rscript --vanilla self_test.R
```

The package requires R, Rcpp, jsonlite and an Rcpp-compatible compiler. It does
NOT need Python, fastQTL, emmax, htslib or ClipperQTL on the server. Dependency
installation may require network access. Analysis itself reads local files and
requires no internet after dependencies are installed. On Windows, Rtools must
match R; on Linux a working compiler and make are required.

## Slurm: first test the real server interfaces

```bash
MODE=pilot OUTDIR=pilot_remaining_B20 B_PERM=20 \
bash submit_all.sh both
```

Two pilot jobs: 3 genes x at most 25 cis SNPs, chr19 AIL and chr22 GEUVADIS.
These are interface tests, not a complete discovery analysis. They do not submit
global FDR jobs. Require COMPLETED, exit code 0:0 AND the corresponding SUCCESS
files before starting full data. The assistant has run synthetic tests locally,
not these real server pilots.

## Slurm: full datasets

```bash
OUTDIR=results_kinship_lowrank_B20 B_PERM=20 MAX_PARALLEL=4 \
bash submit_all.sh both
```

41 scan tasks: 19 kinship plus 22 low rank, followed by 2 dependent finalizers.
MAX_PARALLEL is PER DATASET: 4 + 4 means at most 8 scan tasks concurrently.
Eight concurrent scans request 8 CPUs and 128 GB in aggregate across allocations.
This is an upper concurrency limit, not a guarantee of immediate scheduling.
Only the array throttle changed; the model, per-gene seeds and statistics did not.
Each scan requests 1 CPU, 16 GB RAM and a 5-day limit. This is a resource budget,
not a measured memory requirement or a promise of completion within five days.
Each finalizer requests 1 CPU, 16 GB and 8 hours. Threads are set to 1.
No partition is hardcoded; Slurm's default partition is used. On your old UCR
cluster you may use PARTITION=epyc. Each finalizer depends only on its own dataset
array completing successfully, so the other dataset's failure does not block it.

To run only one dataset, replace both with kinship or lowrank.
Do not run two arrays into the same active dataset output directory.

If sbatch is not on PATH, submit_all.sh attempts to load slurm/24.11.1 when the
module system is available; override SLURM_MODULE if needed. It fails clearly
instead of silently skipping submission.

## Server without Slurm

```bash
MODE=pilot OUTDIR=pilot_remaining_B20 B_PERM=20 \
bash run_without_slurm.sh both

# After the pilot succeeds, run all chromosomes sequentially in the background:
mkdir -p logs
OUTDIR=results_kinship_lowrank_B20 B_PERM=20 \
nohup bash run_without_slurm.sh both > logs/full_remaining.out 2>&1 < /dev/null &
```

The non-Slurm script is sequential, not an array, and does not impose a scheduler
RAM or time limit. It still sets numerical library threads to 1. Do not use it
for heavy computation on a cluster login node; use only a server where running
analysis directly is permitted. Disconnecting does not stop the nohup job on a
normal persistent Linux server, but the server itself must stay running.

## Progress and failure checks

```bash
cat last_submission_kinship.txt
cat last_submission_lowrank.txt
squeue -u "$USER"
# Replace JOBID with the scan_job printed at submission:
sacct -j JOBID --format=JobID%28,State%18,ExitCode,Elapsed,MaxRSS
cat results_kinship_lowrank_B20/kinship/chr01/progress.txt
cat results_kinship_lowrank_B20/lowrank/chr22/progress.txt
find results_kinship_lowrank_B20 -maxdepth 3 -name SUCCESS -print
```

Logs are logs/lmm_real_JOBID_TASK.out and .err. An empty .err is not proof of
success. Original background functions do not log each of their B iterations.
Do not infer failure solely from a temporarily unchanged progress.txt.

## Resume after interruption

Keep the same code, inputs, paths, R/Rcpp versions, B, seed, alpha and limits.
Successful per-gene checkpoints are skipped; failed genes are retried. Changing
the code, parameters or input fingerprints requires a NEW OUTDIR. The new package
does not import checkpoints produced by the OneK1K wrapper.

After TIMEOUT/OOM/node failure, .RUNNING.lock may remain. Remove only the specific
stale lock AFTER confirming no live job/process uses that output directory.
Never remove locks for active jobs. Do not resubmit an entire array while parts
of the same array are still active. A single chromosome can be resubmitted:

```bash
mkdir -p logs
CASE=kinship OUTDIR=results_kinship_lowrank_B20 B_PERM=20 MAX_GENES=Inf MAX_SNPS=Inf \
sbatch --export=ALL --array=19 submit_scan.sbatch
```

When all required chromosomes are complete, a previously failed dependent
finalizer may need cancellation and fresh submission. Cancel ONLY that waiting
finalizer (not other running work) and submit:

```bash
CASE=kinship OUTDIR=results_kinship_lowrank_B20 \
sbatch --export=ALL submit_finalize.sbatch
CASE=lowrank OUTDIR=results_kinship_lowrank_B20 \
sbatch --export=ALL submit_finalize.sbatch
```

## Results

For each case under OUTDIR:
- chrXX/associations_original.tsv.gz: EVERY tested gene-SNP pair, original signed
  r_LMM, t, p, lambda, df, coordinate, ALT effect allele and REF other allele.
- chrXX/geneNNNNN.rds: original scan object and B background maxima per gene.
- chrXX/gene_results_no_fdr.csv: per-chromosome gene summaries, WITHOUT q values.
- chrXX/gene_background_original.rds, configuration.rds, scope.rds, progress.txt.
- global_results/gene_results_original.csv: ALL analyzed genes with pooled
  qvalue_original and significant_original. Also includes lead_r and lead_t.
- global_results/significant_eGenes_original.csv: selected eGenes.
- global_results/FDR_thresholds_original.csv, gene_background_original.rds.
- global_results/association_files.csv: paths to chromosome-level SNP tables.
- global_results/analysis_scope.csv, configurations.rds, run_summary.json,
  sessionInfo.txt, SUCCESS.

The original fit$beta contains fixed covariate coefficients, not SNP effects.
No SNP beta/SE is invented. Runtime columns include observed scan plus B original
background scans, but exclude the preceding genotype/expression read and final
SNP export. Summed per-gene elapsed times are not parallel wall-clock duration.
No empirical FDR, FDP, power or causal truth is fabricated for real data.

Each gene uses a deterministic seed based on case, chromosome and gene index.
This preserves the original per-gene permutation procedure, but not the RNG
traversal of a single all-genes nested permutation call. Fractional imputation
dosages are preserved. cis indices in manifest.json are converted from zero to
one exactly once; metadata.rds is not loaded to avoid double conversion.
The reader keeps only one gene's cis genotype block, not the whole chromosome G.
K eigen decomposition is reused within a chromosome. The AIL LOCO K and GEUVADIS
U are allowed to vary by chromosome, as encoded in your prepared data.

## Local validation

self_test.R constructs two synthetic chromosomes for each case, 48 samples,
4 genes and 10 selected noncontiguous cis SNPs per gene, with B=3. It checks:
binary I/O, cis indexing, original r/t/p versus dense GLS at the same lambda,
original permutation reproducibility, resume, rejection of changed configuration,
missing-chromosome failure, and pooled original q/significance output.
These are software/numerical checks, not validation of real-data FDR calibration.
The original core MD5 and shell/R syntax were also checked. No full real-data
analysis or server submission was executed by the assistant.
