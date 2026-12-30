# Real-data workflows

The gene-level summaries are in ../results/real/. The three original studies retain control of their underlying data. Obtain them from the sources below and follow the applicable terms. No participant-level matrices are distributed.

## OneK1K and GEUVADIS

The archived human preparation script needs Python 3.10+, numpy, pandas, scipy and h5py. In human/ create OneK1K/ and GEUVADIS/ and place the following files directly inside their respective directories.

- [OneK1K processed release](https://doi.org/10.5281/zenodo.18910121): OneK1K_updated_14_celltypes_980_donors.h5ad, plink_genotype_merged_980_donors.zip, updated_covariates_OneK1K_980_donors.zip and OneK1K_TensorQTL_top_eQTL_summary.zip. The published summary is used for coordinates, not as ground truth.
- [GEUVADIS E-GEUV-1](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-GEUV-1): E-GEUV-1.sdrf.txt, GD660.GeneQuantCount.txt.gz, GD462.GeneQuantRPKM.50FN.samplename.resk10.txt.gz and the GEUVADIS.chr*.vcf.gz genotype files for the 22 autosomes. The converter uses the GD462 donor list and sums GD660 technical replicate counts by donor.

From human/ run each conversion separately on a machine with sufficient memory and disk. The default is chromosome 22 only. Use the comma-separated list below for a full conversion.

    autosomes=$(seq -s, 1 22)
    python3 conversion/convert_real_data.py --case geuv --rank 20 --chromosomes "$autosomes"
    python3 conversion/convert_real_data.py --case onek --cell-type CD4_NC --chromosomes "$autosomes"

Inspect harmonization and QC before using the output under human/lmm_ready/. In GEUVADIS/ follow README_SERVER.md with DATA_ROOT set to the absolute lmm_ready directory and run only bash submit_all.sh lowrank. The unrelated kinship example in that historical server runner is NOT the RatGTEx study.

The original full OneK1K pooled-permutation server driver was not recovered. Its preparation script and final gene tables are provided; the small subject_ri example demonstrates the R interface but is not a reproduction of the cohort. The OneK1K FastQTL comparison is donor-level pseudobulk (980 donors), not an analysis treating individual cells as independent subjects. No unverified real-data runtime has been added.

## RatGTEx

[Processed liver inputs, v4](https://ratgtex.org/download/); [raw reads, GSE200453](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200453). RatGTEx/ contains the archived analysis code from the results bundle and supporting server wrappers. Set RUN_ROOT to an absolute scratch directory and review download_server.sh, setup_server.sh and run_local.sh before use. The archived result excludes 20 genes with failed scans. The individual failure log is not included in this release. Review the ALLOW_GENE_FAILURES switch before reproducing that policy. Do not count failures as non-significant genes.

## Comparator

Use real/FastQTL/README_CN.txt (English instructions) with the prepared roots for onek_pseudobulk, ratgtex and geuvadis. The reference CSVs are lists for matching, not new discoveries. The original server jobs have not been rerun for this release. Archive-specific settings, preprocessing and historical code may differ from the current demo. The supplied enrichment comparison is a table of selected terms, not an annotation database or an end-to-end GO/KEGG pipeline.
