FastQTL real-data gene results

Source: FastQTL_real_v2_20261209_results_20261209.tar.gz.
Each CSV contains all tested genes in the corresponding archived run.
FastQTL values are preserved as stored; LMM-eGene comparison columns are omitted.

OneK1K_CD4_NC_FastQTL_gene_results.csv: 980 donor-level pseudobulk samples;
3,789 tested genes and 1,905 eGenes. This is not the direct-cell FastQTL run.
RatGTEx_liver_FastQTL_gene_results.csv: 411 individual-level samples;
20,596 tested genes and 11,045 eGenes.
GEUVADIS_FastQTL_gene_results.csv: 421 individual-level samples;
15,501 tested genes and 3,203 eGenes.

n_cis: Number of cis SNPs tested for the gene.
n_cis_expected: Number of cis SNPs in the expected input catalog.
lead_snp: Lead SNP reported by FastQTL.
lead_p: Nominal P value of the lead SNP, not a gene-level P value.
empirical_p: Empirical permutation P value at the gene level.
beta_p: Beta-approximated permutation P value at the gene level.
fastqtl_gene_q: Storey q value calculated from the gene-level beta P values.
fastqtl_eGene: Discovery flag at fastqtl_gene_q <= 0.05.
beta_shape1 / beta_shape2: Fitted parameters of the null Beta distribution.
effective_df: Effective degrees of freedom reported by FastQTL.
beta: The estimated lead SNP slope, not a Beta-distribution shape parameter.
distance: Lead SNP distance in base pairs reported by FastQTL.
status: Result status from the archived analysis.

All three runs used 1,000 permutations per gene. No timing from a
different expression-input mode is attached to these discovery tables.
