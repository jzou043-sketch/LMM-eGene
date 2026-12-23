LMM-eGene real-data outputs

These are byte-for-byte copies of the original gene-level result files.
They contain all successfully tested genes, not just significant eGenes.

OneK1K_CD4_NC_gene_results.csv: Subject random intercept; 3,789 genes; 1,685 eGenes.
RatGTEx_liver_gene_results.csv: Kinship; 20,596 genes; 8,563 eGenes.
GEUVADIS_gene_results.csv: Low rank; 15,501 genes; 5,752 eGenes.

gene_id / chromosome: Gene identifier and chromosome.
n_snps_tested: Number of cis SNPs tested for the gene.
n_snps_available: Number of cis SNPs available before testing, where reported.
lead_snp: Lead cis SNP reported by LMM-eGene.
lead_p: Nominal SNP-level P value of the lead SNP; not a gene-level P value.
lead_r / lead_t: Lead SNP correlation and t statistic, where reported.
T_gene: Maximum absolute LMM-adjusted partial correlation in the cis window.
lambda: Estimated random-to-residual variance-component ratio.
df: Reference degrees of freedom for the nominal SNP test.
qvalue_original: Gene-level q value from the original pooled permutation background.
significant_original: Gene discovery flag at qvalue_original <= 0.05.
elapsed_sec: Per-gene recorded scan and permutation time in seconds, not full-run wall time.

The original workflow used 20 genotype permutations per gene. FastQTL tables are in ../FastQTL/.
P values and q values have not been modified. The 20 failed RatGTEx scans are excluded
from the successful result set. The individual failure log is not included in this release.
