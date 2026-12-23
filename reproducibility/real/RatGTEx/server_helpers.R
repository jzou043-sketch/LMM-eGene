# I/O and orchestration only. Statistics are delegated to the unmodified core.
dataset_spec <- function(case) {
  switch(case,
    kinship = list(prefix = "RatGTEx_Liver", chromosomes = 1:20, covariance = "K"),
    lowrank = list(prefix = "GEUVADIS", chromosomes = 1:22, covariance = "U"),
    stop("case must be kinship or lowrank"))
}

env_number <- function(name, default, integer = FALSE, min_value = 0, allow_inf = FALSE) {
  x <- suppressWarnings(as.numeric(Sys.getenv(name, default)))
  if (length(x) != 1L || is.na(x) || x < min_value ||
      (!is.finite(x) && !(allow_inf && x == Inf)) ||
      (integer && is.finite(x) && x != floor(x))) stop("Invalid ", name)
  x
}

run_options <- function() {
  root <- Sys.getenv("DATA_ROOT")
  if (!nzchar(root) || !dir.exists(root)) stop("Set DATA_ROOT to the existing lmm_ready directory")
  alpha <- env_number("ALPHA", "0.05", min_value = .Machine$double.eps)
  if (alpha >= 1) stop("ALPHA must be below 1")
  seed <- env_number("SEED", "20261017", integer = TRUE)
  if (seed > .Machine$integer.max - 30000000) stop("SEED is too large")
  allow_failures <- Sys.getenv("ALLOW_GENE_FAILURES", "0")
  if (!allow_failures %in% c("0", "1")) stop("ALLOW_GENE_FAILURES must be 0 or 1")
  list(data_root = normalizePath(root, winslash = "/"),
    outdir = Sys.getenv("OUTDIR", "results_kinship_lowrank_B20"),
    B = env_number("B_PERM", "20", integer = TRUE, min_value = 1), alpha = alpha, seed = seed,
    max_genes = env_number("MAX_GENES", "Inf", TRUE, 1, TRUE),
    max_snps = env_number("MAX_SNPS", "Inf", TRUE, 1, TRUE),
    allow_gene_failures = allow_failures == "1")
}

atomic_rds <- function(object, path) {
  tmp <- tempfile(".saving-", tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  saveRDS(object, tmp)
  if (file.exists(path) && !file.remove(path)) stop("Cannot replace ", path)
  if (!file.rename(tmp, path)) stop("Cannot publish ", path)
}

shape_of <- function(dims, name) {
  s <- as.integer(unlist(dims[[name]]))
  if (length(s) != 2L || anyNA(s) || any(s < 1L)) stop("Invalid dimensions for ", name)
  s
}

read_matrix_bin <- function(directory, name, dims) {
  shape <- shape_of(dims, name)
  path <- file.path(directory, paste0(name, ".bin"))
  count <- prod(as.double(shape))
  if (!file.exists(path) || file.info(path)$size != count * 8) stop("Invalid binary file: ", path)
  con <- file(path, "rb")
  on.exit(close(con))
  v <- readBin(con, "double", n = count, size = 8, endian = "little")
  if (length(v) != count || any(!is.finite(v))) stop("Invalid matrix values: ", path)
  matrix(v, shape[1], shape[2])
}

input_fingerprint <- function(directory, case) {
  covariance <- dataset_spec(case)$covariance
  names <- c("manifest.json", "genes.tsv", "markers.tsv", "samples.tsv",
             "X.bin", "Y.bin", "G.bin", paste0(covariance, ".bin"), "CONVERSION_COMPLETE")
  paths <- file.path(directory, names)
  if (any(!file.exists(paths))) stop("Missing input files under ", directory)
  list(directory = normalizePath(directory, winslash = "/"), files = names,
    bytes = unname(file.info(paths)$size), mtime = unname(as.numeric(file.info(paths)$mtime)),
    metadata_md5 = unname(tools::md5sum(paths[1:4])))
}

code_fingerprint <- function() {
  files <- c("lmm_egene_subject_ri_rcpp.R", "server_helpers.R", "run_chromosome.R", "finalize_results.R")
  if (any(!file.exists(files))) stop("Run from the extracted code directory")
  setNames(unname(tools::md5sum(files)), files)
}

load_core <- function() {
  expected <- "232a369f23dc5e1af0d0cd500ef8e3d2"
  if (!identical(unname(tools::md5sum("lmm_egene_subject_ri_rcpp.R")), expected))
    stop("Original core checksum changed; restore the packaged original file")
  if (!requireNamespace("Rcpp", quietly = TRUE) || !requireNamespace("jsonlite", quietly = TRUE))
    stop("Install Rcpp and jsonlite using install_R_deps.R")
  core <- new.env(parent = .GlobalEnv)
  sys.source("lmm_egene_subject_ri_rcpp.R", envir = core)
  required <- c("scan_one_gene_lmm_kinship", "scan_one_gene_lmm_lowrank", "contrastive_fdr",
    "permutation_T_for_many_genes_kinship", "permutation_T_for_many_genes_lowrank")
  if (!all(vapply(required, exists, logical(1), envir = core, inherits = FALSE))) stop("Missing original core functions")
  core
}

load_metadata <- function(directory, case, chromosome) {
  spec <- dataset_spec(case)
  input_fingerprint(directory, case)
  # Only manifest.json is used here: its cis indices are ZERO based.
  # metadata.rds has already converted indices and is deliberately not loaded.
  meta <- jsonlite::fromJSON(file.path(directory, "manifest.json"), simplifyMatrix = FALSE)
  if (!identical(meta$schema, "lmm-real-v1") || !identical(meta$scenario, case) ||
      !identical(meta$dtype, "float64") || !identical(meta$endian, "little") ||
      !identical(meta$order, "F")) stop("Unsupported input schema, scenario or binary layout")
  dat <- list(directory = directory, dims = meta$dims, notes = meta$notes,
    genes = read.delim(file.path(directory, "genes.tsv"), check.names = FALSE),
    markers = read.delim(file.path(directory, "markers.tsv"), check.names = FALSE),
    samples = read.delim(file.path(directory, "samples.tsv"), check.names = FALSE, colClasses = "character"),
    cis = lapply(meta$cis, function(x) as.integer(unlist(x)) + 1L))
  n <- shape_of(dat$dims, "Y")[1]
  ng <- shape_of(dat$dims, "Y")[2]
  n_snp <- shape_of(dat$dims, "G")[2]
  if (shape_of(dat$dims, "G")[1] != n || shape_of(dat$dims, "X")[1] != n ||
      nrow(dat$samples) != n || nrow(dat$genes) != ng || length(dat$cis) != ng ||
      nrow(dat$markers) != n_snp) stop("Dimension mismatch")
  if (!all(c("gene_id", "chr", "center") %in% names(dat$genes)) ||
      !all(c("snp_id", "chr", "pos", "ref", "alt") %in% names(dat$markers)) ||
      !"sample_id" %in% names(dat$samples)) stop("Missing annotation columns")
  if (anyNA(dat$genes$gene_id) || anyDuplicated(dat$genes$gene_id) ||
      anyNA(dat$markers$snp_id) || anyDuplicated(dat$markers$snp_id) ||
      anyNA(dat$samples$sample_id) || anyDuplicated(dat$samples$sample_id)) stop("Invalid identifiers")
  normalize_chr <- function(x) sub("^chr", "", as.character(x), ignore.case = TRUE)
  window <- as.numeric(meta$cis_window_bp)
  if (length(window) != 1L || !is.finite(window) || window <= 0) stop("Invalid cis window")
  if (anyNA(dat$genes$chr) || any(normalize_chr(dat$genes$chr) != as.character(chromosome)))
    stop("Unexpected gene chromosome")
  for (j in seq_along(dat$cis)) {
    idx <- dat$cis[[j]]
    if (!length(idx) || anyNA(idx) || any(idx < 1L | idx > n_snp) || anyDuplicated(idx) ||
        anyNA(dat$markers$pos[idx]) || !is.finite(dat$genes$center[j]) ||
        any(normalize_chr(dat$markers$chr[idx]) != normalize_chr(dat$genes$chr[j])) ||
        any(abs(dat$markers$pos[idx] - dat$genes$center[j]) > window)) stop("Invalid cis SNP list for ", dat$genes$gene_id[j])
  }
  for (name in c("X", "Y", "G", spec$covariance)) {
    f <- file.path(directory, paste0(name, ".bin"))
    if (file.info(f)$size != prod(as.double(shape_of(dat$dims, name))) * 8) stop("Truncated ", f)
  }
  dat$X <- read_matrix_bin(directory, "X", dat$dims)
  if (length(meta$x_names) == ncol(dat$X)) colnames(dat$X) <- make.names(unlist(meta$x_names), unique = TRUE)
  if (qr(dat$X)$rank != ncol(dat$X) || n - ncol(dat$X) - 1 <= 0) stop("Invalid fixed effect design")
  if (case == "kinship") {
    dat$K <- read_matrix_bin(directory, "K", dat$dims)
    if (nrow(dat$K) != n || ncol(dat$K) != n || max(abs(dat$K - t(dat$K))) > 1e-8) stop("Invalid K")
    dat$eig <- eigen(dat$K, symmetric = TRUE)
    if (min(dat$eig$values) < -1e-8) stop("K is not positive semidefinite")
  } else {
    dat$U <- read_matrix_bin(directory, "U", dat$dims)
    if (nrow(dat$U) != n || sum(dat$U^2) <= 0) stop("Invalid U")
  }
  dat
}

read_expression <- function(dat, j) {
  n <- shape_of(dat$dims, "Y")[1]
  con <- file(file.path(dat$directory, "Y.bin"), "rb")
  on.exit(close(con))
  seek(con, as.double(j - 1L) * n * 8, origin = "start")
  y <- readBin(con, "double", n = n, size = 8, endian = "little")
  if (length(y) != n || any(!is.finite(y)) || var(y) <= 0) stop("Invalid expression")
  y
}

read_cis_genotypes <- function(dat, idx) {
  n <- shape_of(dat$dims, "G")[1]
  G <- matrix(NA_real_, n, length(idx))
  con <- file(file.path(dat$directory, "G.bin"), "rb")
  on.exit(close(con))
  blocks <- split(seq_along(idx), cumsum(c(TRUE, diff(idx) != 1L)))
  for (b in blocks) {
    seek(con, as.double(idx[b[1L]] - 1L) * n * 8, origin = "start")
    v <- readBin(con, "double", n = as.double(n) * length(b), size = 8, endian = "little")
    if (length(v) != as.double(n) * length(b)) stop("Truncated genotype block")
    G[, b] <- matrix(v, n, length(b))
  }
  if (any(!is.finite(G)) || any(G < 0 | G > 2)) stop("Invalid genotype dosage")
  colnames(G) <- dat$markers$snp_id[idx]
  G
}

validate_fit <- function(fit, q) {
  if (!all(vapply(fit[c("r", "t", "p")], length, integer(1)) == q) ||
      any(!is.finite(c(fit$r, fit$t, fit$p, fit$T_gene, fit$lambda, fit$df))) ||
      any(abs(fit$r) > 1) || any(fit$p < 0 | fit$p > 1) || fit$lambda < 0 || fit$df <= 0 ||
      abs(fit$T_gene - max(abs(fit$r))) > 1e-12)
    stop("Invalid original scan; no SNPs silently dropped. lambda=", fit$lambda,
         "; nonfinite r/t/p=", sum(!is.finite(c(fit$r, fit$t, fit$p))),
         ". Inspect original HE boundary/numerical behavior; no alternative estimator was substituted.")
}

scan_original <- function(core, dat, case, y, G) {
  if (case == "kinship") core$scan_one_gene_lmm_kinship(y, dat$X, G, dat$K, eig = dat$eig)
  else core$scan_one_gene_lmm_lowrank(y, dat$X, G, dat$U)
}

background_original <- function(core, dat, case, y, G, fit, B, seed) {
  Y <- matrix(y, ncol = 1L)
  if (case == "kinship") value <- core$permutation_T_for_many_genes_kinship(
    Y, dat$X, list(G), dat$K, B = B, lambda = fit$lambda, eig = dat$eig, seed = seed, blocks = NULL)
  else value <- core$permutation_T_for_many_genes_lowrank(
    Y, dat$X, list(G), dat$U, B = B, lambda = fit$lambda, seed = seed, blocks = NULL)
  value <- as.numeric(value)
  if (length(value) != B || any(!is.finite(value)) || any(value < 0 | value > 1)) stop("Invalid original background maxima")
  value
}

checkpoint_summary <- function(r) {
  f <- r$scan_original
  lead <- which.max(abs(f$r))
  data.frame(gene_id = r$gene_id, chromosome = r$chromosome,
    n_snps_available = r$n_snps_available, n_snps_tested = nrow(r$markers),
    lead_snp = r$markers$snp_id[lead], lead_r = f$r[lead], lead_t = f$t[lead],
    lead_p = f$p[lead], T_gene = f$T_gene, lambda = f$lambda, df = f$df,
    elapsed_sec = r$elapsed_sec, row.names = NULL)
}

export_chromosome <- function(paths, directory, B, allow_failures = FALSE) {
  status <- vapply(paths, function(p) {
    if (!file.exists(p)) return(NA_character_)
    as.character(readRDS(p)$status)
  }, character(1))
  if (anyNA(status)) stop("Missing gene checkpoints in ", directory)
  failures <- which(status == "failed")
  if (length(failures) && !allow_failures) stop("Incomplete checkpoint")
  failure_file <- file.path(directory, "gene_failures_no_fdr.csv")
  if (length(failures)) {
    fail_rows <- lapply(paths[failures], function(p) {
      r <- readRDS(p)
      data.frame(gene_id = r$gene_id, chromosome = r$chromosome,
                 status = r$status,
                 error = if (is.null(r$error)) "" else r$error,
                 stringsAsFactors = FALSE)
    })
    write.csv(do.call(rbind, fail_rows), failure_file, row.names = FALSE)
  } else if (file.exists(failure_file)) {
    file.remove(failure_file)
  }
  paths <- paths[status == "success"]
  if (!length(paths)) stop("No successful genes in ", directory)
  rows <- vector("list", length(paths))
  bg <- matrix(NA_real_, length(paths), B)
  tmp <- file.path(directory, ".associations.tmp.tsv.gz")
  con <- gzfile(tmp, "wt")
  opened <- TRUE
  on.exit(if (opened) close(con), add = TRUE)
  for (j in seq_along(paths)) {
    r <- readRDS(paths[j])
    f <- r$scan_original
    validate_fit(f, nrow(r$markers))
    a <- data.frame(gene_id = r$gene_id, chromosome = r$chromosome,
      snp_id = r$markers$snp_id, snp_position = r$markers$pos,
      effect_allele = r$markers$alt, other_allele = r$markers$ref,
      r_LMM = as.numeric(f$r), t = as.numeric(f$t), p = as.numeric(f$p), lambda = f$lambda, df = f$df)
    write.table(a, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = j == 1L)
    rows[[j]] <- checkpoint_summary(r)
    if (length(r$T_perm_original) != B || any(!is.finite(r$T_perm_original))) stop("Invalid checkpoint background")
    bg[j, ] <- r$T_perm_original
  }
  close(con)
  opened <- FALSE
  dest <- file.path(directory, "associations_original.tsv.gz")
  if (file.exists(dest) && !file.remove(dest)) stop("Cannot replace SNP output")
  if (!file.rename(tmp, dest)) stop("Cannot publish SNP output")
  genes <- do.call(rbind, rows)
  write.csv(genes, file.path(directory, "gene_results_no_fdr.csv"), row.names = FALSE)
  atomic_rds(list(gene_id = genes$gene_id, T_perm = bg), file.path(directory, "gene_background_original.rds"))
  genes
}

run_chromosome <- function(case, chromosome, opts = run_options(), core = NULL) {
  spec <- dataset_spec(case)
  if (length(chromosome) != 1L || is.na(chromosome) || !chromosome %in% spec$chromosomes)
    stop("Invalid chromosome for ", case)
  directory <- file.path(opts$data_root, paste0(spec$prefix, "_chr", chromosome))
  out <- file.path(opts$outdir, case, sprintf("chr%02d", chromosome))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(out, ".RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Output locked: ", lock)
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  cfg <- list(case = case, chromosome = chromosome, input = input_fingerprint(directory, case),
    code_md5 = code_fingerprint(), B = opts$B, alpha = opts$alpha, seed = opts$seed,
    max_genes = opts$max_genes, max_snps = opts$max_snps,
    allow_gene_failures = isTRUE(opts$allow_gene_failures),
    R = R.version.string, Rcpp = as.character(utils::packageVersion("Rcpp")),
    association = "unmodified user core, original default variance estimator",
    variance_caveat = "Functions named REHE in this core solve unconstrained HE then truncate negative components",
    background = "unmodified original genotype row permutation; X and K/U held fixed; exchangeability not established",
    per_gene_seed = "seed + case_index*10000000 + chromosome*100000 + gene_index")
  cfg_path <- file.path(out, "configuration.rds")
  if (file.exists(cfg_path) && !identical(cfg, readRDS(cfg_path))) stop("Configuration changed; choose a new OUTDIR")
  if (!file.exists(cfg_path)) atomic_rds(cfg, cfg_path)
  success <- file.path(out, "SUCCESS")
  if (file.exists(success) && !file.remove(success)) stop("Cannot reset SUCCESS")
  if (is.null(core)) core <- load_core()
  cat(format(Sys.time()), case, "chr", chromosome, "loading metadata and covariance\n")
  cat("NOTICE: original HE truncation and original row permutation are preserved, not silently replaced.\n")
  dat <- load_metadata(directory, case, chromosome)
  ids <- seq_len(min(opts$max_genes, nrow(dat$genes)))
  if (!length(ids)) stop("No genes selected")
  scope <- list(case = case, chromosome = chromosome, n_samples = nrow(dat$X),
    n_covariates = ncol(dat$X), available_genes = nrow(dat$genes),
    selected_gene_ids = dat$genes$gene_id[ids], expected_snps_available = lengths(dat$cis)[ids],
    expected_snps_tested = pmin(lengths(dat$cis)[ids], opts$max_snps),
    complete_chromosome = length(ids) == nrow(dat$genes) && is.infinite(opts$max_snps),
    allow_gene_failures = isTRUE(opts$allow_gene_failures),
    notes = dat$notes)
  atomic_rds(scope, file.path(out, "scope.rds"))
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  paths <- file.path(out, sprintf("gene%05d.rds", ids))
  for (j in ids) {
    path <- paths[j]
    if (file.exists(path)) {
      previous <- readRDS(path)
      if (identical(previous$status, "success")) {
        cat(format(Sys.time()), "SKIP", dat$genes$gene_id[j], "\n")
        next
      }
      if (identical(previous$status, "failed") && isTRUE(opts$allow_gene_failures)) {
        cat(format(Sys.time()), "SKIP RECORDED FAILURE", dat$genes$gene_id[j], "\n")
        next
      }
    }
    r <- tryCatch({
      idx <- head(dat$cis[[j]], opts$max_snps)
      y <- read_expression(dat, j)
      G <- read_cis_genotypes(dat, idx)
      started <- proc.time()[["elapsed"]]
      writeLines(c(format(Sys.time()), paste("Observed scan", dat$genes$gene_id[j]),
        paste("Gene", j, "of", length(ids), "SNPs", ncol(G))), file.path(out, "progress.txt"))
      cat(format(Sys.time()), "START", j, "/", length(ids), dat$genes$gene_id[j], "SNPs", ncol(G), "\n")
      fit <- scan_original(core, dat, case, y, G)
      validate_fit(fit, ncol(G))
      writeLines(c(format(Sys.time()), paste("Original background", dat$genes$gene_id[j]),
                   paste("B", opts$B)), file.path(out, "progress.txt"))
      gene_seed <- opts$seed + match(case, c("kinship", "lowrank")) * 10000000 + chromosome * 100000 + j
      if (gene_seed > .Machine$integer.max) stop("Gene seed overflow")
      bg <- background_original(core, dat, case, y, G, fit, opts$B, as.integer(gene_seed))
      list(status = "success", chromosome = chromosome, gene_index = j,
        gene_id = dat$genes$gene_id[j], n_snps_available = length(dat$cis[[j]]),
        markers = dat$markers[idx, c("snp_id", "pos", "ref", "alt"), drop = FALSE],
        scan_original = fit, T_perm_original = bg,
        elapsed_sec = proc.time()[["elapsed"]] - started)
    }, error = function(e) list(status = "failed", gene_id = dat$genes$gene_id[j],
                               chromosome = chromosome, error = conditionMessage(e)))
    atomic_rds(r, path)
    if (r$status != "success") {
      if (isTRUE(opts$allow_gene_failures)) {
        cat(format(Sys.time()), "FAILED", r$gene_id, ":", r$error, "\n")
        writeLines(c(format(Sys.time()), paste("Recorded gene failure", r$gene_id)),
                   file.path(out, "progress.txt"))
        next
      }
      stop("Failed ", r$gene_id, ": ", r$error)
    }
    cat(format(Sys.time()), "DONE", r$gene_id, "seconds", round(r$elapsed_sec, 3), "\n")
    writeLines(c(format(Sys.time()), paste("Completed gene", r$gene_id)), file.path(out, "progress.txt"))
    rm(r)
    gc(FALSE)
  }
  genes <- export_chromosome(paths, out, opts$B, isTRUE(opts$allow_gene_failures))
  writeLines(if (isTRUE(opts$allow_gene_failures))
    "Completed selected chromosome scope with recorded gene failures; global FDR not yet computed"
    else "Completed selected chromosome scope; global FDR not yet computed", success)
  writeLines(c(format(Sys.time()), "Selected chromosome complete"), file.path(out, "progress.txt"))
  cat("Chromosome complete:", nrow(genes), "genes;", sum(genes$n_snps_tested), "pairs\n")
  invisible(genes)
}

finalize_dataset <- function(case, outdir, chromosomes = dataset_spec(case)$chromosomes, core = NULL) {
  spec <- dataset_spec(case)
  if (!length(chromosomes) || anyDuplicated(chromosomes) || any(!chromosomes %in% spec$chromosomes))
    stop("Invalid finalization chromosome scope")
  dirs <- file.path(outdir, case, sprintf("chr%02d", chromosomes))
  if (any(!file.exists(file.path(dirs, "SUCCESS")))) stop("Not every required chromosome has SUCCESS")
  configs <- lapply(file.path(dirs, "configuration.rds"), readRDS)
  ref <- configs[[1]]
  compare <- c("case", "code_md5", "B", "alpha", "seed", "max_genes", "max_snps",
               "allow_gene_failures", "R", "Rcpp", "association", "background")
  if (!all(vapply(configs, function(x) identical(x[compare], ref[compare]), logical(1)))) stop("Mixed run configurations")
  if (!is.infinite(ref$max_genes) || !is.infinite(ref$max_snps)) stop("Pilot outputs cannot be finalized as full data")
  if (!identical(code_fingerprint(), ref$code_md5)) stop("Code changed since scans")
  if (!identical(R.version.string, ref$R) || as.character(utils::packageVersion("Rcpp")) != ref$Rcpp)
    stop("Use the same R and Rcpp versions as the scan jobs")
  final <- file.path(outdir, case, "global_results")
  dir.create(final, recursive = TRUE, showWarnings = FALSE)
  lock <- file.path(final, ".RUNNING.lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Final output locked")
  on.exit(unlink(lock, recursive = TRUE), add = TRUE)
  success <- file.path(final, "SUCCESS")
  if (file.exists(success) && !file.remove(success)) stop("Cannot reset global SUCCESS")
  tables <- backgrounds <- scopes <- failure_tables <- vector("list", length(dirs))
  for (i in seq_along(dirs)) {
    cfg <- configs[[i]]
    if (cfg$case != case || cfg$chromosome != chromosomes[i]) stop("Wrong chromosome configuration")
    if (!identical(input_fingerprint(cfg$input$directory, case), cfg$input)) stop("Inputs changed since scans")
    scope <- readRDS(file.path(dirs[i], "scope.rds"))
    genes <- read.csv(file.path(dirs[i], "gene_results_no_fdr.csv"), check.names = FALSE,
                      stringsAsFactors = FALSE)
    bg <- readRDS(file.path(dirs[i], "gene_background_original.rds"))
    failure_file <- file.path(dirs[i], "gene_failures_no_fdr.csv")
    failures <- if (file.exists(failure_file)) {
      read.csv(failure_file, check.names = FALSE, stringsAsFactors = FALSE)
    } else {
      data.frame(gene_id = character(), chromosome = integer(), status = character(),
                 error = character(), stringsAsFactors = FALSE)
    }
    if (nrow(failures) && !isTRUE(ref$allow_gene_failures))
      stop("Unexpected gene failures in ", dirs[i])
    selected <- as.character(scope$selected_gene_ids)
    tested <- setdiff(selected, as.character(failures$gene_id))
    if (!isTRUE(scope$complete_chromosome) ||
        !identical(sort(c(as.character(genes$gene_id), as.character(failures$gene_id))), sort(selected)) ||
        anyDuplicated(c(as.character(genes$gene_id), as.character(failures$gene_id))) ||
        !identical(as.character(bg$gene_id), as.character(genes$gene_id)) ||
        !all(genes$chromosome == chromosomes[i]) ||
        !all(genes$n_snps_tested == scope$expected_snps_tested[match(as.character(genes$gene_id), selected)]) ||
        !all(genes$n_snps_available == scope$expected_snps_available[match(as.character(genes$gene_id), selected)]) ||
        !identical(as.character(genes$gene_id), tested) ||
        nrow(bg$T_perm) != nrow(genes) || ncol(bg$T_perm) != ref$B ||
        any(!is.finite(bg$T_perm)) || any(!is.finite(as.matrix(genes[c("T_gene", "lead_p", "lambda", "df")]))))
      stop("Invalid chromosome outputs: ", dirs[i])
    tables[[i]] <- genes
    backgrounds[[i]] <- bg$T_perm
    scopes[[i]] <- scope
    failure_tables[[i]] <- failures
  }
  genes <- do.call(rbind, tables)
  bg <- do.call(rbind, backgrounds)
  failures <- do.call(rbind, failure_tables)
  if (anyDuplicated(c(as.character(genes$gene_id), as.character(failures$gene_id))))
    stop("Duplicate gene IDs across chromosomes")
  if (is.null(core)) core <- load_core()
  fdr <- core$contrastive_fdr(genes$T_gene, bg, alpha = ref$alpha, conservative = TRUE)
  if (length(fdr$qvalue) != nrow(genes) || any(!is.finite(fdr$qvalue)) ||
      length(fdr$significant) != nrow(genes)) stop("Invalid original global FDR output")
  genes$qvalue_original <- fdr$qvalue
  genes$significant_original <- fdr$significant
  write.csv(genes, file.path(final, "gene_results_original.csv"), row.names = FALSE)
  write.csv(genes[genes$significant_original, ], file.path(final, "significant_eGenes_original.csv"), row.names = FALSE)
  write.csv(fdr$table, file.path(final, "FDR_thresholds_original.csv"), row.names = FALSE)
  write.csv(failures, file.path(final, "gene_failures_original.csv"), row.names = FALSE)
  atomic_rds(list(gene_id = genes$gene_id, T_obs = genes$T_gene, T_perm = bg, fdr_original = fdr),
             file.path(final, "gene_background_original.rds"))
  atomic_rds(configs, file.path(final, "configurations.rds"))
  associations <- file.path(dirs, "associations_original.tsv.gz")
  if (any(!file.exists(associations))) stop("Missing SNP result files")
  write.csv(data.frame(chromosome = chromosomes, association_file = normalizePath(associations, winslash = "/")),
            file.path(final, "association_files.csv"), row.names = FALSE)
  scope_table <- do.call(rbind, lapply(seq_along(scopes), function(i) {
    s <- scopes[[i]]
    data.frame(chromosome = s$chromosome, n_samples = s$n_samples,
      n_covariates = s$n_covariates, n_genes = s$available_genes,
      n_selected_genes = length(s$selected_gene_ids),
      n_tested_genes = nrow(tables[[i]]),
      n_failed_genes = nrow(failure_tables[[i]]))
  }))
  write.csv(scope_table, file.path(final, "analysis_scope.csv"), row.names = FALSE)
  jsonlite::write_json(list(dataset = spec$prefix, case = case, chromosomes = chromosomes,
    full_prepared_autosomes = setequal(chromosomes, spec$chromosomes), n_samples_by_chromosome = scope_table,
    genes = nrow(genes), failed_genes = nrow(failures),
    failure_policy = if (nrow(failures)) "recorded and excluded from pooled original FDR" else "none",
    associations = sum(genes$n_snps_tested), B = ref$B, alpha = ref$alpha,
    significant_genes = sum(genes$significant_original), summed_gene_scan_elapsed_sec = sum(genes$elapsed_sec),
    core_md5 = unname(ref$code_md5["lmm_egene_subject_ri_rcpp.R"]),
    variance_caveat = ref$variance_caveat, background_caveat = ref$background,
    empirical_FDR_or_power_computed = FALSE), file.path(final, "run_summary.json"),
    auto_unbox = TRUE, pretty = TRUE)
  writeLines(capture.output(sessionInfo()), file.path(final, "sessionInfo.txt"))
  writeLines(if (nrow(failures))
    "Completed specified chromosome scope and pooled original FDR; failed genes recorded separately"
    else "Completed specified chromosome scope and pooled original FDR", success)
  cat(case, "global results:", nrow(genes), "genes;", sum(genes$significant_original),
      "selected eGenes;", nrow(failures), "recorded gene failures\n")
  invisible(genes)
}
