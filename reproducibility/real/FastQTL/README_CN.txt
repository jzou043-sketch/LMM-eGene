FastQTL comparison on the previous three real cohorts
=====================================================

This package contains code and three existing LMM gene-level reference lists.
It does not contain or download genotype, expression, FASTQ or sample data.
Point it at the exact prepared matrices from the previous LMM analyses:

  OneK1K: input root containing OneK1K_CD4_NC_chr1 ... chr22
  RatGTEx: previous RatGTEx v4 Liver run's prepared/ directory
  GEUVADIS: input root containing GEUVADIS_chr1 ... chr22

Every chromosome needs its existing manifest.json, CONVERSION_COMPLETE,
X.bin, G.bin, Y.bin, samples.tsv, genes.tsv and markers.tsv. OneK1K also needs
donors.tsv and the zero-based cell-to-donor mapping in manifest.json.
The package stops on cohort, candidate SNP count or original gene-list mismatch.
Do not copy large prepared data to home or modify the original LMM directory.

Install/environment
-------------------
Requires Linux Slurm, Python >=3.10 with numpy, R with jsonlite and qvalue,
and the official FastQTL v2.0 executable, bgzip and tabix. For example, reuse
the Linux binaries previously built by setup_server.sh in
LMM-eGene-cached-FastQTL-lme4-server (the simulated-data comparison package).
If they are not on PATH, load the cluster modules and set absolute paths:

  module load R/4.5.2
  module load slurm/24.11.1
  export FASTQTL=/absolute/path/to/installed/bin/fastQTL
  export BGZIP=/absolute/path/to/installed/bin/bgzip
  export TABIX=/absolute/path/to/installed/bin/tabix
  export PYTHON=/absolute/path/to/python-with-numpy

Job environments inherit these settings. Set SLURM_PARTITION/SLURM_ACCOUNT
only if required by your cluster. R package installation is not done in jobs.

Run the three primary analyses (each output directory must be new)
----------------------------------------------------------------
  bash submit.sh onek_pseudobulk "$ONEK_READY" "$RESULTS/onek_pseudobulk"
  bash submit.sh ratgtex "$RAT_PREPARED" "$RESULTS/ratgtex"
  bash submit.sh geuvadis "$GEUVADIS_READY" "$RESULTS/geuvadis"

ONEK_READY, RAT_PREPARED, GEUVADIS_READY and RESULTS must be set to actual
absolute server paths. Use project/scratch space for RESULTS. If GEUVADIS
and OneK1K directories share the same parent, the two input roots can match.

Run OneK1K unaggregated cells (diagnostic, not a valid discovery benchmark)
--------------------------------------------------------------------------
  bash submit.sh onek_cell_pilot "$ONEK_READY" "$RESULTS/onek_cell_pilot"

It uses all 463,496 cells, one deterministic median-cis-size gene on chr22,
and 20 permutations for feasibility only. No gene q value is computed.
Borrowing a donor's genotype for each of its cells does not create independent
genotype observations: FastQTL does not model donor clustering and its cell
permutations do not preserve donor blocks. This is an intentionally naive
cell-level diagnostic, not evidence of more eGenes, calibration, or power.
It uses the original preprocessed cell expression, not raw FASTQ/read counts.

Inspect elapsed time and MaxRSS with sacct and check job success before the
full diagnostic. Temporary BGZF files can still be large. The supplied 96G
memory and wall-time requests are starting budgets, not benchmark measurements.
The official binary also matches sample headers by repeated searches, so
463,496 cell records can be costly even for a small genotype block.

  ALLOW_FULL_CELL=1 bash submit.sh onek_cell "$ONEK_READY" "$RESULTS/onek_cell"

Optional environment: SNPS_PER_TILE=6000, MAX_PARALLEL=2, MEMORY=96G,
WALLTIME=48:00:00, FASTQTL_TMPDIR=/path/to/large/scratch. The SNP target
is based on the union across genes in a tile. A single gene with a larger
cis set is kept whole. Temporary inputs are removed after each task.
If site defaults or array limits differ, adjust the job requests first.

Method and output
-----------------
Pseudobulk is the mean of the same normalized expression across cells from
each donor (not raw-count summation). Fixed covariates are averaged over the
same cells; an aggregated collinear column is not included. RatGTEx and
GEUVADIS retain individual expression and original fixed covariates, but
FastQTL does not use K or U. The +/-1 Mb candidate sets are checked against
the original prepared inputs and LMM-tested gene lists. Floating-point
genotype dosages are exported as DS, never rounded to hard calls.

The full runs use FastQTL with 1,000 permutations per gene, then apply Storey
qvalue once over the complete tested gene list for each run (not per chr).
A constant gene after pseudobulk aggregation is reported, not treated as a
test or an ordinary nonsignificant gene. Files: summary.csv (discovery counts
and overlap), fastqtl_gene_results.csv (lead SNP, lead nominal SNP p,
empirical gene p, Beta gene p and global gene q), and native*.log. The
gene table also carries the original LMM lead SNP, lead nominal p, gene q,
and previously recorded per-gene elapsed seconds. Only compare lead-SNP p
values as the same association if lead_snp_same is TRUE.
No summary is produced when tasks are missing or qvalue fails.
At q <= 0.05, counts in real data do not identify true or false positives.
The two OneK1K runs have different statistical units and should not be
combined for qvalue or interpreted as equivalent evidence.

Runtime and optional SNP-level output
--------------------------------------
timing_tasks.csv records each chromosome/tile: input export/indexing,
FastQTL permutation, optional nominal scan/compression, and elapsed time.
timing_summary.csv reports cumulative elapsed across tasks, slowest task,
actual elapsed from first task start to last finish and from first task
start to final summary, and global qvalue time. Cumulative task seconds
overlap under parallelism and are not cluster wall time. The wall interval
does not include waiting to start the first task. For Slurm queue time and
MaxRSS, use `sacct -j JOBID --format=JobID,Submit,Start,End,Elapsed,MaxRSS,State`.
Native FastQTL does not yield reliable per-gene elapsed time; do not compare
its tile/chr runtime directly with the LMM per-gene elapsed column.

By default, no all-SNP table is written. Set SAVE_NOMINAL=1 on submission
for a separate nominal pass and compressed nominalXXXXX.tsv.gz files with
gene ID, SNP ID, distance, correlation, nominal SNP p, and beta. This takes
additional time and disk space (the RatGTEx run may have ~80 million pairs).
Example (use a new output directory):

  SAVE_NOMINAL=1 bash submit.sh geuvadis "$GEUVADIS_READY" "$RESULTS/geuvadis_full_snp"

The one-gene pilot writes task00001.csv and time00001.csv without computing
global q values or a global summary. Use a new output path for a new run.
