# LMM-eGene: replication materials

Research companion to *LMM-eGene: A unified and efficient linear mixed model framework for eGene identification*.
This directory is separate from the [web interface](https://jzou043-sketch.github.io/LMM-eGene/). The website runs JavaScript/WebAssembly, not R. The research code here runs locally. No human participant-level matrices or personal identifiers are bundled.

## Quick start

Use R 4.5.x, Rcpp, RcppEigen and a C++ build toolchain (matching Rtools on Windows, or make and a C++ compiler on Linux). Tested with R 4.5.1. From this directory:

    Rscript -e "install.packages(c('Rcpp','RcppEigen','ragg','ggplot2','patchwork'),repos='https://cloud.r-project.org')"
    Rscript --vanilla run_examples.R

The first call compiles the kernels. Only the three small synthetic examples run. Expected eGene counts: subject_ri 61, kinship 60, lowrank 60 out of 120 each. Gene tables are written under output/. The script checks lead SNPs, lambda, nominal lead P values, raw gene q values and selection against frozen browser output. It does not contact the live site. The checks allow for floating-point differences; the browser can cap displayed q values at one.

## Method and input

Source R/LMM-eGene.R. Its public functions include lmm_egene(), lmm_egene_scan(), lmm_egene_initialize() and lmm_egene_fdr(). See run_examples.R for the complete calling sequence.

- Expression Y: observations by genes. Covariates X: the same observations in the same order, with an explicit intercept in R. Genotypes G: donors or people by SNPs. Match identifiers and order, not just dimensions.
- The cis map assigns SNP IDs to each gene. Four SNPs per gene is a demo choice, not a fixed limit.
- structure.csv: donor ID per cell, a square kinship matrix in sample order, or a low-rank design U. The example uses 384 cells from 96 donors or 96 individuals.
- orders.csv contains one-based row permutations, 20 per gene in expression-column order. web.csv is a reference output, never a model input. Gene symbols are used for synthetic examples, not evidence of real associations.
- The method fits a null variance ratio for each gene and scans covariance-weighted partial correlations with subject sums, kinship eigenvectors or a Woodbury calculation. The strongest absolute correlation is compared with a pooled permutation background. The nominal lead SNP P value is not the gene-level q value. Application to new populations requires checking the exchangeability assumptions of genotype permutations.

## Replot the deposited results

From this directory enter figures/ and run the following commands separately. No server or new simulations are needed.

    cd figures
    Rscript plot.R
    Rscript supplement.R
    Rscript permutation.R
    Rscript independent.R ../results/independent
    Rscript real.R

- plot.R: main Fig. 2, including 18 comparisons across six sizes for each of three models. Writes group counts, wall times, ROC coordinates and lead SNP correlations. Only the effect-group comparison uses exactly five false positives. ROC and correlations use all 6,000 genes per configuration. The timing data record 4 workers, 20 LMM permutations and 1,000 FastQTL permutations; they are not an equal-work benchmark.
- supplement.R: five smaller simulation sizes; plot.R and supplement.R use ragg. Set PRINT_TIFF=yes for high-resolution exports. Arial or a compatible font is recommended.
- permutation.R: agreement and FDP across the permutation grid. independent.R: detection, calibration and timing from independent simulations. Output from independent.R is in results/independent/figures_simulation/. Figure numbering in older scripts is local to that experiment. Layouts may differ from final typesetting.
- real.R: regenerate counts, chromosome plots, lead SNP signals, q comparisons and discovery overlaps from the paired result files. This is a reanalysis, not a pixel-identical rebuild of Figs. 3-6. It does not infer wall times or rerun enrichment. The plotted enrichment comparison table is results/real/enrichment_comparison.csv.

## Full experiments: server only

Do not launch these scripts as a quick test. Use separate working directories for each experiment. The historical analysis cores are retained where they differ from the current R interface.

1. simulations/permutation/: settings.csv contains all 21 parameter rows including the original seeds. Run one selected row with Rscript run_setting.R 1 (valid indices 1 through 21). B = 1,000 is the reference; the 50 resampling comparisons are not 50 independent populations. Archived raw comparisons and means are under results/permutation/.
2. simulations/independent/: follow README_SERVER.md and inspect Slurm allocations before running bash submit_replicates.sh. The 21,000 planned repetitions each include null and mixed data. There were 20,998 successes; the two failed kinship repetitions at 200 subjects are documented in results/independent/repeat_status.csv and excluded from estimates. Per-repeat and summary CSVs are included.
3. simulations/comparison/: read README_CN.md for the original server notes. Use Linux x86_64, Slurm, R, make, gcc/g++, curl, tar, bzip2 and sha256sum, in a new path without spaces. Run bash prepare_vendor.sh to retrieve the pinned R source for standalone Rmath and check the original source manifest. Then, after reviewing resources and loading modules:

       export OUTDIR="$PWD/results"
       export MAX_PARALLEL=1
       export INCLUDE_RAW=0
       bash launch.sh

   This runs one mixed dataset per configuration. The optional raw-cell FastQTL arm is not used in the deposited comparison. The OneK1K-like simulation uses donor means for FastQTL. See simulation_grid.csv, generate_data.R and genetics_msprime.py for settings and seeds. Run-specific host names and job IDs were removed from the timing CSV. The archived results are not an independent rerun performed during packaging.

## Real studies and limitations

See real/README.md for accessions and workflow coverage. See results/real/LMM-eGene/README.txt and results/real/FastQTL/README.txt for column definitions. The six tables cover the same 39,886 successfully paired gene entries across three datasets. Do not equate the number of discoveries with power in real data.

The package contains selected analysis and plotting scripts, not a complete one-command reconstruction of every manuscript figure, website screen, or real cohort from raw reads. No archival DOI is claimed. Verify checksums with sha256sum -c SHA256SUMS.txt before running any commands.

## Third-party code

The comparison workflow bundles unchanged source archives for [FastQTL](https://github.com/hall-lab/FastQTL/tree/4d038190b296bc4f23c67cf216b3ca1fd41b83cc) (see LICENCE inside the archive) and Bioconductor qvalue 2.40.0 (LGPL, see DESCRIPTION). Original authors and license terms apply. R 4.5.1 source is downloaded from CRAN separately. None of these dependencies is needed to run the small examples except an installed R environment with the listed packages.
