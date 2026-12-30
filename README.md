# LMM-eGene

[Run the web application](https://jzou043-sketch.github.io/LMM-eGene/) · [R source](./LMM_eGene.R) · [Browser source and tests](./web-src/) · [Original study archive](./reproducibility/)

**Version 2.0** identifies cis-eGenes using profile REML, covariance weighted partial correlations, equal weight ACAT and Benjamini–Hochberg (BH) adjustment. The browser and R versions share the C++ statistical kernel. No local R installation or account is required to use the website.

## Getting started

Choose a random effect structure, set the gene q threshold (default 0.05) and press **Run analysis**. The examples are synthetic with real human gene identifiers, not participant data. The threshold is applied to all genes tested together. No permutations or seed are needed.

| Example | Observations | Tested genes | cis pairs | eGenes at 0.05 |
|---|---:|---:|---:|---:|
| Subject random intercept | 384 cells, 96 donors | 120 | 480 | 61 |
| Kinship | 96 | 120 | 480 | 60 |
| Low rank | 96 | 120 | 480 | 60 |

Use **Local files** to analyse your own matrices. The **Documentation** tab describes formats. Provide an expression matrix, genotypes, a cis map and the model specific input (subject IDs, kinship matrix K, or factors U). Covariates are optional. The website matches IDs and adds the intercept; omit the intercept from the covariate file. The R function instead expects an intercept in X when X is supplied, and aligned row order. Save results before closing the tab.

## Computation and interpretation

For each gene, the null model estimates the variance ratio by profile REML using Brent optimization on [0, 10000] with tolerance 2e-5, checking boundaries separately. Subject sums, kinship eigenvectors or a Woodbury correction are reused in the scan. The lead SNP is the variant with the smallest nominal two sided P value using an approximate t reference. ACAT combines *all* tested cis-SNP P values within a gene, not just the lead SNP. The reported gene q value means the BH adjusted ACAT P value across all tested genes.

**Associations** and **Variance components** are views of the same results. The CSV includes gene_id, n_cis, lambda, sigma_e2, sigma_u2, reml_status, df, lead_snp, lead_p, gene_p (ACAT), bh_adjusted_p, gene_q (the same adjusted value), eGene and optional genomic coordinates. Status values are interior, zero_random, upper_bound or zero_residual (eligible pure kinship fits, lambda = Inf). Review boundary estimates. Filtering the table never changes the correction.

## Running the R implementation

Use R 4.0 or later, Rcpp, RcppEigen and a working C++ toolchain. See the [single file implementation](./LMM_eGene.R) for all three model calls and input checks. For example, with aligned numeric expression Y, genotype G, covariate X and factors U, and a gene/SNP mapping table map:

```r
source("LMM_eGene.R")
cis <- split(as.character(map$snp_id), as.character(map$gene_id))
fit <- lmm_egene_acat(Y, G, cis, X, random = "lowrank", U = U, alpha = 0.05)
write.csv(fit$genes, "genes.csv", row.names = FALSE)
```

The [reproducibility directory](./reproducibility/) is a **historical study snapshot**, including the original permutation method, scripts, checksums and results. It has not been recalculated with v2.0. Use the root R file for new analyses. The [previous web release](https://github.com/jzou043-sketch/LMM-eGene/tree/d981d4eebf1442195ffb2b5cbb1f45a51cdd6cbe) remains available for comparison.

## Functional enrichment

Select **GO + KEGG (automatic)** and an organism. The application requests permission for each analysis before sending selected eGene IDs (query), tested gene IDs (custom background) and the organism to the [g:Profiler API](https://biit.cs.ut.ee/gprofiler/page/apis). Do not authorize this for confidential or restricted gene lists. Sample IDs, input matrices, genotypes and association statistics are not transmitted. Declining keeps the data local, using built-in GO when available. Recalculation requires fresh approval. Database coverage and recognized IDs depend on the selected organism and genome build.

The online report shows the provider version, effective counts and retained overlapping terms with 5–500 background genes, excluding GO and KEGG roots. Nominal P values are computed locally from term counts using the upper hypergeometric tail. gProfiler_FDR is the service-reported FDR-adjusted P value, not a local correction on the displayed rows. The plot shows up to five terms per category with nominal P < 0.05 and at least three hits. This is not a native R or clusterProfiler run.

For fully local analysis there are 42 built-in GO snapshots; additional species can use local AnnotationHub OrgDb databases, authorized GMT files or custom annotation tables. Local tests use the full matched/deduplicated universe retaining unmatched IDs and BH across all eligible sets. Do not commit private data to a public repository.

## Scale and limits

CSV and TSV input files are read in chunks in a Web Worker. Previews show up to 100 rows and 50 columns. The table shows 200 results per page; export includes all tested genes. No fixed caps on gene, SNP, observation, pair or file size are imposed. Web browser memory and temporary storage still limit practical sizes. Full numeric matrices and indices are kept in memory; dense kinship decomposition is especially demanding. Each deployment should be validated against an independent reference before research use.

## Hosting

Publish the files in this directory at the root of a static site, keeping index.html, scan.wasm, worker.js and the .bin files together. Use HTTPS or a localhost web server, not a file URL. No build step is needed. See [NOTICES.txt](./NOTICES.txt) for credits.
