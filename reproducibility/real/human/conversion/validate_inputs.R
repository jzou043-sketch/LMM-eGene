if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE","English_United States.utf8"))
args <- commandArgs(trailingOnly=TRUE)
script <- sub("^--file=", "", grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
source(file.path(dirname(normalizePath(script)),"real_data_io.R"))
root <- if (length(args)) args[1] else "../lmm_ready"
directories <- list.dirs(root,recursive=FALSE,full.names=TRUE)
directories <- Filter(function(d) file.exists(file.path(d,"CONVERSION_COMPLETE")),directories)
rows <- lapply(directories,function(d) {
  dat <- load_real_lmm_data(d)
  for (j in seq_len(nrow(dat$genes))) read_real_gene(dat,j)
  # Save an R-native metadata file; matrices remain binary for memory-efficient reading.
  saveRDS(dat[setdiff(names(dat),c("G","X","K","U"))],file.path(d,"metadata.rds"))
  out <- data.frame(dataset=basename(d),scenario=dat$scenario,n_observations=nrow(dat$X),
    n_genotype_samples=nrow(dat$G),n_genes=nrow(dat$genes),n_snps=ncol(dat$G),
    n_tests=sum(lengths(dat$cis)),covariate_rank=ncol(dat$X),status="validated")
  print(out);out
})
write.csv(do.call(rbind,rows),file.path(root,"validation_summary.csv"),row.names=FALSE)
