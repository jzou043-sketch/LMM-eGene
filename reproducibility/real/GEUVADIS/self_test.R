# Synthetic fixtures only; no user's real expression or genotypes are scanned.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
source("server_helpers.R")
root <- tempfile("lmm-server-self-test-")
dir.create(root)
core <- load_core()
assert_close <- function(a, b, label, tol = 1e-9) {
  if (length(a) != length(b) || any(!is.finite(a)) || any(!is.finite(b)) || max(abs(a - b)) > tol)
    stop("Failed numerical check: ", label)
}
write_matrix <- function(value, path) {
  con <- file(path, "wb")
  on.exit(close(con))
  writeBin(as.double(value), con, size = 8, endian = "little")
}
make_fixture <- function(case, chr) {
  set.seed(321 + chr + match(case, c("kinship", "lowrank")) * 100)
  n <- 48L
  X <- cbind(Intercept = 1, age = rnorm(n), sex = rep(0:1, length.out = n))
  G <- matrix(rbinom(n * 30L, 2, .35), n, 30L)
  idx <- c(1L, 4L, 8L, 9L, 10L, 18L, 19L, 20L, 23L, 24L)
  U <- qr.resid(qr(X), matrix(rnorm(n * 5L), n, 5L))
  U <- U / sqrt(sum(U^2) / n)
  K <- tcrossprod(U) + diag(.4, n)
  K <- K / mean(diag(K))
  random <- if (case == "kinship") t(chol(K)) %*% rnorm(n) else U %*% rnorm(ncol(U))
  Y <- vapply(1:4, function(j) as.numeric(X %*% c(.3, .2, -.1) + .5 * G[, idx[j]] + .4 * random + rnorm(n)), numeric(n))
  d <- file.path(root, paste0(dataset_spec(case)$prefix, "_chr", chr))
  dir.create(d)
  matrices <- list(X = X, Y = Y, G = G)
  if (case == "kinship") matrices$K <- K else matrices$U <- U
  for (name in names(matrices)) write_matrix(matrices[[name]], file.path(d, paste0(name, ".bin")))
  genes <- data.frame(gene_id = paste(case, chr, 1:4, sep = "_"), chr = chr, center = 1200)
  markers <- data.frame(snp_id = paste0(chr, ":", 1000 + 1:30 * 10), chr = chr,
    pos = 1000 + 1:30 * 10, ref = "A", alt = "G")
  write.table(genes, file.path(d, "genes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(markers, file.path(d, "markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(sample_id = paste0("sample", 1:n)), file.path(d, "samples.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
  meta <- list(schema = "lmm-real-v1", scenario = case, dims = lapply(matrices, dim),
    notes = list(source = "synthetic self-test fixture, not real data", effect_allele = "ALT"),
    cis = rep(list(idx - 1L), 4L), dtype = "float64", endian = "little", order = "F",
    cis_window_bp = 1000000, x_names = colnames(X), truth_available = FALSE)
  jsonlite::write_json(meta, file.path(d, "manifest.json"), auto_unbox = TRUE)
  writeLines("Synthetic conversion complete", file.path(d, "CONVERSION_COMPLETE"))
  list(directory = d, X = X, Y = Y, G = G, K = K, U = U, idx = idx)
}
opts <- list(data_root = root, outdir = file.path(root, "outputs"), B = 3L,
             alpha = .05, seed = 123L, max_genes = Inf, max_snps = Inf)
for (case in c("kinship", "lowrank")) {
  for (chr in 1:2) {
    fixture <- make_fixture(case, chr)
    dat <- load_metadata(fixture$directory, case, chr)
    G <- read_cis_genotypes(dat, fixture$idx)
    assert_close(as.numeric(G), as.numeric(fixture$G[, fixture$idx]), "noncontiguous cis read")
    assert_close(read_expression(dat, 1L), fixture$Y[, 1L], "expression column read")
    genes <- run_chromosome(case, chr, opts, core = core)
    checkpoint <- readRDS(file.path(opts$outdir, case, sprintf("chr%02d", chr), "gene00001.rds"))
    fit <- checkpoint$scan_original
    covariance <- if (case == "kinship") dat$K else tcrossprod(dat$U)
    Hinv <- solve(diag(nrow(G)) + fit$lambda * covariance)
    HX <- Hinv %*% dat$X
    P <- Hinv - HX %*% solve(crossprod(dat$X, HX), t(HX))
    y <- fixture$Y[, 1L]
    expected_r <- as.numeric(crossprod(G, P %*% y)) /
      sqrt(colSums(G * (P %*% G)) * as.numeric(crossprod(y, P %*% y)))
    assert_close(fit$r, expected_r, paste(case, "dense GLS correlation"))
    expected_t <- expected_r * sqrt(fit$df / (1 - expected_r^2))
    assert_close(fit$t, expected_t, paste(case, "t statistic"))
    assert_close(fit$p, 2 * pt(-abs(expected_t), fit$df), paste(case, "p value"))
    seed <- opts$seed + match(case, c("kinship", "lowrank")) * 10000000 + chr * 100000 + 1L
    expected_bg <- background_original(core, dat, case, y, G, fit, opts$B, as.integer(seed))
    assert_close(checkpoint$T_perm_original, expected_bg, "original permutation reproducibility")
    again <- run_chromosome(case, chr, opts, core = core)
    if (!identical(genes, again)) stop("Resume changed gene results")
    changed <- opts
    changed$seed <- changed$seed + 1L
    bad <- try(run_chromosome(case, chr, changed, core = core), silent = TRUE)
    if (!inherits(bad, "try-error")) stop("Changed config was not rejected")
    if (dir.exists(file.path(opts$outdir, case, sprintf("chr%02d/.RUNNING.lock", chr)))) stop("Lock not cleaned")
  }
  combined <- finalize_dataset(case, opts$outdir, chromosomes = 1:2, core = core)
  if (nrow(combined) != 8L || anyDuplicated(combined$gene_id)) stop("Global merge failed")
  global <- file.path(opts$outdir, case, "global_results")
  bg <- readRDS(file.path(global, "gene_background_original.rds"))
  expected <- core$contrastive_fdr(combined$T_gene, bg$T_perm, alpha = opts$alpha, conservative = TRUE)
  assert_close(combined$qvalue_original, expected$qvalue, "pooled original q values")
  if (!identical(combined$significant_original, expected$significant)) stop("Pooled significance mismatch")
  if (!file.exists(file.path(global, "SUCCESS"))) stop("Global SUCCESS missing")
  # Missing a required chromosome must not silently produce a complete result.
  incomplete <- try(finalize_dataset(case, opts$outdir, chromosomes = 1:3, core = core), silent = TRUE)
  if (!inherits(incomplete, "try-error")) stop("Missing chromosome was not rejected")
  cat("PASS:", case, "I/O, original scan, dense GLS, permutations, resume and global FDR\n")
}
cat("ALL SYNTHETIC SELF TESTS PASSED. Temporary fixtures:", root, "\n")
