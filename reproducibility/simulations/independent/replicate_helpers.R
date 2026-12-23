env_integer <- function(name, default, minimum = 1L) {
  value <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (length(value) != 1L || !is.finite(value) || value != floor(value) ||
      value < minimum || value > .Machine$integer.max) stop("Invalid ", name)
  as.integer(value)
}

env_number <- function(name, default) {
  value <- suppressWarnings(as.numeric(Sys.getenv(name, as.character(default))))
  if (length(value) != 1L || !is.finite(value)) stop("Invalid ", name)
  value
}

env_flag <- function(name, default = FALSE) {
  value <- tolower(Sys.getenv(name, if (default) "true" else "false"))
  if (!value %in% c("true", "false", "1", "0")) stop("Invalid ", name)
  value %in% c("true", "1")
}

parameter_grid <- function() {
  out <- data.frame(
    subjects = c(500L, 200L, 1000L, 500L, 500L, 500L, 500L),
    genes = c(1000L, 1000L, 1000L, 500L, 2000L, 1000L, 1000L),
    snps_per_gene = c(1000L, 1000L, 1000L, 1000L, 1000L, 500L, 2000L)
  )
  out$setting_id <- with(out, paste0("subjects_", subjects, "_genes_", genes,
                                    "_snps_per_gene_", snps_per_gene))
  out
}

task_mapping <- function(task_id, n_reps, reps_per_task) {
  chunks <- ceiling(n_reps / reps_per_task)
  if (task_id < 1L || task_id > 21L * chunks) stop("Task ID outside array range")
  combination <- floor((task_id - 1L) / chunks) + 1L
  chunk <- (task_id - 1L) %% chunks + 1L
  first <- (chunk - 1L) * reps_per_task + 1L
  list(combination = combination, setting_index = (combination - 1L) %/% 3L + 1L,
       scenario = c("subject_ri", "kinship", "lowrank")[(combination - 1L) %% 3L + 1L],
       repetitions = seq.int(first, min(chunk * reps_per_task, n_reps)))
}

read_configuration <- function() {
  cfg <- list(
    cells_per_subject = env_integer("CELLS_PER_SUBJECT", 50L),
    B = env_integer("B_PERM", 20L),
    causal_fraction = env_number("CAUSAL_FRACTION", 0.10),
    beta_causal = env_number("BETA_CAUSAL", 0.8),
    sigma_re = env_number("SIGMA_RE", 0.7),
    sigma_e = env_number("SIGMA_E", 1.0),
    r_lowrank = env_integer("R_LOWRANK", 20L),
    alpha = env_number("FDR_ALPHA", 0.05),
    alpha_grid = c(0.05, 0.01, 0.001, 1e-4),
    seed_base = env_integer("SEED_BASE", 20261008L, 0L),
    vc_estimator = Sys.getenv("VC_ESTIMATOR", "legacy_he"),
    subject_engine = "matrixized",
    conservative = env_flag("CONSERVATIVE", TRUE),
    save_qq = env_flag("SAVE_QQ", FALSE)
  )
  if (cfg$causal_fraction <= 0 || cfg$causal_fraction >= 1 || cfg$sigma_e <= 0 ||
      cfg$sigma_re < 0 || cfg$alpha <= 0 || cfg$alpha >= 1 ||
      !cfg$vc_estimator %in% c("legacy_he", "rehe")) stop("Invalid simulation configuration")
  # Small overrides are for smoke tests; leave these unset for the formal seven settings.
  cfg$subjects_override <- Sys.getenv("TEST_SUBJECTS", "")
  cfg$genes_override <- Sys.getenv("TEST_GENES", "")
  cfg$snps_override <- Sys.getenv("TEST_SNPS", "")
  cfg
}

setting_for_task <- function(mapping, cfg) {
  row <- parameter_grid()[mapping$setting_index, , drop = FALSE]
  row$nominal_setting_id <- row$setting_id
  row$grid_setting_index <- mapping$setting_index
  overridden <- FALSE
  for (entry in list(c("subjects", "TEST_SUBJECTS"), c("genes", "TEST_GENES"),
                     c("snps_per_gene", "TEST_SNPS"))) {
    if (nzchar(Sys.getenv(entry[2], ""))) {
      row[[entry[1]]] <- env_integer(entry[2], 1L, 4L)
      overridden <- TRUE
    }
  }
  row$setting_id <- with(row, paste0("subjects_", subjects, "_genes_", genes,
                                    "_snps_per_gene_", snps_per_gene))
  if (overridden) row$setting_id <- paste0("test_grid_", mapping$setting_index, "_", row$setting_id)
  row
}

simulation_seeds <- function(combination, repetition, seed_base) {
  # Fixed strides keep a repeat's seeds independent of chunking and requested repeat count.
  value <- as.double(seed_base) + combination * 1000000 + repetition * 10
  if (value + 2 > .Machine$integer.max) stop("Seed overflow")
  setNames(as.integer(value + 0:2), c("null", "causal", "permutation"))
}

simulate_data <- function(scenario, setting, cfg, seed, null_only) {
  set.seed(seed)
  n <- setting$subjects
  p <- setting$genes
  q <- setting$snps_per_gene
  truth <- if (null_only) rep(FALSE, p) else runif(p) < cfg$causal_fraction
  G_list <- vector("list", p)
  if (scenario == "subject_ri") {
    subject <- rep(seq_len(n), each = cfg$cells_per_subject)
    X <- cbind(intercept = 1, batch = rbinom(length(subject), 1, 0.5),
               pc1 = rnorm(length(subject)))
    fixed <- 0.25 * X[, "batch"] + 0.15 * X[, "pc1"]
  } else {
    subject <- NULL
    X <- cbind(intercept = 1, cov1 = rnorm(n), cov2 = rnorm(n))
    fixed <- 0.25 * X[, "cov1"] + 0.15 * X[, "cov2"]
  }
  K <- eig <- Z_re <- NULL
  if (scenario == "kinship") {
    M <- scale(matrix(rnorm(n * 800L), n, 800L))
    K <- tcrossprod(M) / ncol(M)
    K <- K / mean(diag(K))
    eig <- eigen(K, symmetric = TRUE)
    rm(M)
  } else if (scenario == "lowrank") {
    Z_re <- scale(matrix(rnorm(n * cfg$r_lowrank), n, cfg$r_lowrank)) /
      sqrt(cfg$r_lowrank)
  }
  Y <- matrix(NA_real_, nrow(X), p)
  for (j in seq_len(p)) {
    maf <- runif(q, 0.05, 0.5)
    G <- matrix(rbinom(n * q, 2, rep(maf, each = n)), n, q)
    colnames(G) <- paste0("gene", j, "_snp", seq_len(q))
    u <- switch(scenario,
      subject_ri = rnorm(n, 0, cfg$sigma_re)[subject],
      kinship = as.numeric(eig$vectors %*%
        (sqrt(pmax(eig$values, 0)) * rnorm(n, 0, cfg$sigma_re))),
      lowrank = as.numeric(Z_re %*% rnorm(cfg$r_lowrank, 0, cfg$sigma_re)))
    y <- fixed + u + rnorm(length(fixed), 0, cfg$sigma_e)
    if (truth[j]) {
      causal_snp <- sample.int(q, 1L)
      z <- if (scenario == "subject_ri") G[subject, causal_snp] else G[, causal_snp]
      y <- y + cfg$beta_causal * z
    }
    Y[, j] <- y
    G_list[[j]] <- G
  }
  colnames(Y) <- paste0("gene", seq_len(p))
  names(G_list) <- colnames(Y)
  list(Y = Y, X = X, G_list = G_list, subject = subject, K = K,
       eig = eig, Z_re = Z_re, truth = truth, scenario = scenario)
}

nonnegative_moments <- function(A, b) {
  # The optimum of this two-component quadratic is interior, on an axis, or at the origin.
  candidates <- list(c(0, 0), c(max(0, b[1] / A[1, 1]), 0),
                     c(0, max(0, b[2] / A[2, 2])))
  interior <- tryCatch(as.numeric(solve(A, b)), error = function(e) NULL)
  if (!is.null(interior) && all(is.finite(interior)) && all(interior >= 0)) {
    candidates[[length(candidates) + 1L]] <- interior
  }
  candidates <- Filter(function(v) all(is.finite(v)), candidates)
  objective <- vapply(candidates, function(v) as.numeric(crossprod(v, A %*% v)) -
                       2 * sum(b * v), numeric(1))
  candidates[[which.min(objective)]]
}

enable_rehe <- function() {
  estimate_kinship <- function(y, X, K) {
    r <- residualize_vector(y, X)
    MK <- residualize_matrix(K, X)
    tr_KM <- sum(diag(MK))
    A <- matrix(c(sum(t(MK) * MK), tr_KM, tr_KM,
                  length(y) - qr(X)$rank), 2L)
    b <- c(as.numeric(crossprod(r, K %*% r)), sum(r * r))
    vc <- nonnegative_moments(A, b)
    vc[1] / max(.Machine$double.eps, vc[2])
  }
  estimate_lowrank <- function(y, X, Z_re) {
    r <- residualize_vector(y, X)
    Zr <- residualize_matrix(Z_re, X)
    C <- crossprod(Zr)
    tr_KM <- sum(Zr * Zr)
    A <- matrix(c(sum(C * C), tr_KM, tr_KM, length(y) - qr(X)$rank), 2L)
    b <- c(sum(crossprod(Z_re, r)^2), sum(r * r))
    vc <- nonnegative_moments(A, b)
    vc[1] / max(.Machine$double.eps, vc[2])
  }
  assign("estimate_lambda_rehe_kinship", estimate_kinship, envir = .GlobalEnv)
  assign("estimate_lambda_rehe_lowrank", estimate_lowrank, envir = .GlobalEnv)
}

scan_data <- function(dat, cfg) {
  switch(dat$scenario,
    subject_ri = scan_many_genes_lmm(dat$Y, dat$X, dat$G_list, dat$subject,
                                   engine = cfg$subject_engine),
    kinship = scan_many_genes_lmm_kinship(dat$Y, dat$X, dat$G_list, dat$K, eig = dat$eig),
    lowrank = scan_many_genes_lmm_lowrank(dat$Y, dat$X, dat$G_list, dat$Z_re))
}

permutation_data <- function(dat, scan, cfg, seed) {
  lambda <- vapply(scan, function(v) v$lambda, numeric(1))
  switch(dat$scenario,
    subject_ri = permutation_T_for_many_genes(dat$Y, dat$X, dat$G_list, dat$subject,
      B = cfg$B, lambda = lambda, seed = seed, engine = cfg$subject_engine),
    kinship = permutation_T_for_many_genes_kinship(dat$Y, dat$X, dat$G_list, dat$K,
      B = cfg$B, lambda = lambda, eig = dat$eig, seed = seed),
    lowrank = permutation_T_for_many_genes_lowrank(dat$Y, dat$X, dat$G_list, dat$Z_re,
      B = cfg$B, lambda = lambda, seed = seed))
}

null_metrics <- function(scan, cfg) {
  p <- unlist(lapply(scan, function(v) v$p), use.names = FALSE)
  valid <- is.finite(p) & p >= 0 & p <= 1
  if (!any(valid)) stop("No valid null p values")
  invalid <- sum(!valid)
  p <- p[valid]
  type1 <- do.call(rbind, lapply(cfg$alpha_grid, function(a) {
    data.frame(alpha = a, n_tests = length(p), n_invalid = invalid,
      n_rejected = sum(p < a), empirical_type1 = mean(p < a), ratio = mean(p < a) / a)
  }))
  # Upper-tail inversion avoids 1-p rounding to one for tiny p values.
  chisq <- qchisq(pmax(p, .Machine$double.xmin), 1, lower.tail = FALSE)
  gc <- data.frame(n_tests = length(p), n_invalid = invalid,
                   lambda_gc = median(chisq) / qchisq(0.5, 1))
  qq <- NULL
  if (cfg$save_qq) {
    p <- sort(p)
    idx <- unique(round(seq(1, length(p), length.out = min(1000L, length(p)))))
    qq <- data.frame(rank = idx, n_tests = length(p),
      expected_neglog10p = -log10((idx - 0.5) / length(p)),
      observed_neglog10p = -log10(pmax(p[idx], .Machine$double.xmin)))
  }
  list(type1 = type1, gc = gc, qq = qq)
}

gene_metrics <- function(scan, perm, truth, cfg) {
  obs <- vapply(scan, function(v) v$T_gene, numeric(1))
  if (length(obs) != length(truth) || any(!is.finite(obs)) ||
      any(!is.finite(perm))) stop("Invalid gene or permutation statistic; FDR not computed")
  fit <- contrastive_fdr(obs, perm, alpha = cfg$alpha, conservative = cfg$conservative)
  call <- fit$significant
  tp <- sum(call & truth)
  fp <- sum(call & !truth)
  n_causal <- sum(truth)
  data.frame(alpha = cfg$alpha, B = cfg$B, n_genes = length(truth),
    n_causal = n_causal, n_called = sum(call), TP = tp, FP = fp,
    FN = sum(!call & truth), FDP = fp / max(1L, sum(call)),
    power = if (n_causal > 0) tp / n_causal else NA_real_,
    n_zero_random_variance = sum(vapply(scan, function(v) v$lambda == 0, logical(1))))
}

run_one_repeat <- function(scenario, setting, cfg, seeds, outdir) {
  timings <- list()
  time_stage <- function(name, expression) {
    t <- system.time(value <- force(expression))
    timings[[name]] <<- data.frame(stage = name, elapsed_sec = unname(t["elapsed"]))
    value
  }
  started <- proc.time()[["elapsed"]]
  dat <- time_stage("null_simulation", simulate_data(scenario, setting, cfg, seeds["null"], TRUE))
  scan <- time_stage("null_scan", scan_data(dat, cfg))
  metrics <- time_stage("null_metrics", null_metrics(scan, cfg))
  rm(dat, scan)
  gc(FALSE)
  dat <- time_stage("causal_simulation", simulate_data(scenario, setting, cfg, seeds["causal"], FALSE))
  scan <- time_stage("causal_scan", scan_data(dat, cfg))
  perm <- time_stage("causal_permutations", permutation_data(dat, scan, cfg, seeds["permutation"]))
  genes <- time_stage("gene_metrics", gene_metrics(scan, perm, dat$truth, cfg))
  timings$total_repeat <- data.frame(stage = "total_repeat",
                                     elapsed_sec = proc.time()[["elapsed"]] - started)
  list(type1 = metrics$type1, lambda_gc = metrics$gc, qq = metrics$qq,
       gene = genes, runtime = do.call(rbind, timings))
}

atomic_save <- function(value, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temp <- tempfile(".repeat-", tmpdir = dirname(path))
  on.exit(unlink(temp), add = TRUE)
  saveRDS(value, temp, compress = TRUE)
  if (file.exists(path) && !file.remove(path)) stop("Cannot replace ", path)
  if (!file.rename(temp, path)) stop("Cannot publish ", path)
}

bind_tables <- function(tables) {
  tables <- Filter(function(x) !is.null(x) && nrow(x) > 0, tables)
  if (!length(tables)) return(data.frame())
  out <- do.call(rbind, tables)
  rownames(out) <- NULL
  out
}

metric_summary <- function(values) {
  values <- values[is.finite(values)]
  n <- length(values)
  average <- if (n) mean(values) else NA_real_
  sd_value <- if (n > 1L) sd(values) else NA_real_
  se <- sd_value / sqrt(n)
  margin <- if (n > 1L) qt(0.975, n - 1L) * se else NA_real_
  data.frame(n_repeats_used = n, mean = average, sd = sd_value, mcse = se,
             ci95_lower = average - margin, ci95_upper = average + margin)
}
