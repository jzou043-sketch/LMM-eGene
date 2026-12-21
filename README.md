# LMM-eGene

Browser-based research application for cis-eGene identification under subject random intercepts, kinship and low-rank random effects. No application server, API key or local R installation is required.

## Getting started

Open the published GitHub Pages URL in a modern browser. Choose a model and press **Run analysis**. Three synthetic examples use human gene identifiers, not participant records. With 20 permutations, a q-value threshold of 0.05 and seed 42, the default examples select 61, 60 and 60 of 120 genes, respectively.

Use **Local files** to analyse your own matrices. The **Documentation** tab describes file formats and current browser limits. Supply a cis-SNP map defining the desired windows. An intercept is added automatically. Use **Results** to export gene-level data, run details, enrichment tables and vector figures. Download results before closing the page.

## Computation and interpretation

A Web Worker fits gene-level variance ratios and runs a compiled WebAssembly kernel for covariance-weighted scans. The gene-level q estimate uses a pooled permutation background, not the nominal lead-SNP P value alone. Genotype permutations are unrestricted across subjects (donors in the repeated-observation model). Check exchangeability and null calibration for your study. The examples demonstrate operation and are not empirical validation of an arbitrary design.

## Functional enrichment

Select **GO + KEGG (automatic)** and an organism. The application requests permission for each analysis before sending selected eGene IDs (query), tested gene IDs (custom background) and the organism to the [g:Profiler API](https://biit.cs.ut.ee/gprofiler/page/apis). Do not authorize this for confidential or restricted gene lists. Sample IDs, input matrices, genotypes and association statistics are not transmitted. Declining keeps the data local, using built-in GO when available. Recalculation requires fresh approval. Database coverage and recognized IDs depend on the selected organism and genome build.

The online report shows the provider version, effective counts and retained overlapping terms with 5–500 background genes, excluding GO and KEGG roots. Nominal P values are computed locally from term counts using the upper hypergeometric tail. gProfiler_FDR is the service-reported FDR-adjusted P value, not a local correction on the displayed rows. The plot shows up to five terms per category with nominal P < 0.05 and at least three hits. This is not a native R or clusterProfiler run.

For fully local analysis there are 42 built-in GO snapshots; additional species can use local AnnotationHub OrgDb databases, authorized GMT files or custom annotation tables. Local tests use the full matched/deduplicated universe retaining unmatched IDs and BH across all eligible sets. Do not commit private data to a public repository.

## Scale and limits

CSV and TSV input files are read in chunks in a Web Worker. Previews show up to 100 rows and 50 columns. The table shows 200 results per page; export includes all tested genes. No fixed caps on gene, SNP, observation, pair or file size are imposed. Web browser memory and temporary storage still limit practical sizes. Full numeric matrices and indices are kept in memory; dense kinship decomposition is especially demanding. Each deployment should be validated against an independent reference before research use.

## Hosting

Publish the files in this directory at the root of a static site, keeping index.html, scan.wasm, worker.js and the .bin files together. Use HTTPS or a localhost web server, not a file URL. No build step is needed. See [NOTICES.txt](./NOTICES.txt) for credits.
