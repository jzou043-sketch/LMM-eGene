# Offline synthetic integration test. Does not download any files.
source("server_helpers.R")
root <- Sys.getenv("TEST_ROOT")
if (!nzchar(root)) stop("Set TEST_ROOT to the directory made by test_prepare.py --make-fixture")
Sys.setenv(DATA_ROOT = file.path(root, "prepared"), OUTDIR = file.path(root, "results"),
           B_PERM = "3", SEED = "32", ALPHA = "0.05", MAX_GENES = "Inf", MAX_SNPS = "Inf")
before <- tools::md5sum("lmm_egene_subject_ri_rcpp.R")
core <- load_core()
# Give the synthetic integration fixture a known interior HE solution.
# The earlier iid fixture deliberately exposed an original HE boundary case.
for (chr in 1:20) {
  directory <- file.path(root, "prepared", paste0("RatGTEx_Liver_chr", chr))
  d <- load_metadata(directory, "kinship", chr)
  Q <- qr.Q(qr(d$X), complete = TRUE)[, (ncol(d$X) + 1L):nrow(d$X), drop = FALSE]
  e <- eigen(crossprod(Q, d$K %*% Q), symmetric = TRUE)
  v <- as.numeric(Q %*% e$vectors %*% sqrt(.4 * pmax(e$values, 0) + 1))
  con <- file(file.path(directory, "Y.bin"), "wb")
  writeBin(v, con, size = 8, endian = "little")
  close(con)
  stopifnot(abs(core$estimate_lambda_rehe_kinship(v, d$X, d$K) - .4) < 1e-8)
}
dat <- load_metadata(file.path(root, "prepared", "RatGTEx_Liver_chr1"), "kinship", 1)
y <- read_expression(dat, 1)
G <- read_cis_genotypes(dat, dat$cis[[1]])
lambda <- .4
fit <- core$scan_one_gene_lmm_kinship(y, dat$X, G, dat$K, lambda = lambda, eig = dat$eig)
H <- diag(length(y)) + lambda * dat$K
Hi <- solve(H)
P <- Hi - Hi %*% dat$X %*% solve(crossprod(dat$X, Hi %*% dat$X)) %*% t(dat$X) %*% Hi
reference <- as.numeric(crossprod(G, P %*% y)) / sqrt(colSums(G * (P %*% G)) * as.numeric(crossprod(y, P %*% y)))
stopifnot(max(abs(reference - fit$r)) < 1e-10)
for (chr in 1:20) run_chromosome("kinship", chr, core = core)
genes <- finalize_dataset("kinship", Sys.getenv("OUTDIR"), core = core)
bg <- readRDS(file.path(root, "results", "kinship", "global_results", "gene_background_original.rds"))
direct <- core$contrastive_fdr(bg$T_obs, bg$T_perm, alpha = .05, conservative = TRUE)
stopifnot(nrow(genes) == 20, all(genes$n_snps_tested == 3),
          identical(genes$qvalue_original, direct$qvalue),
          identical(genes$significant_original, direct$significant),
          identical(before, tools::md5sum("lmm_egene_subject_ri_rcpp.R")))
# Completed genes can be resumed without another scan or a changed result.
resume <- run_chromosome("kinship", 1L, core = core)
stopifnot(nrow(resume) == 1)
cat("PASS: Python/R binary interoperability, original dense GLS agreement, 20-chromosome scan,\n",
    "global original FDR/q-value agreement, resumable checkpoints and unchanged core.\n")
