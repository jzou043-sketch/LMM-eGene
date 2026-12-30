## Permutation sensitivity for the LMM-eGene framework
##
## Goal:
##   Emulate the ClipperQTL-style question:
##   how many background permutations are enough for gene-level FDR?
##
## Strategy:
##   1. Simulate a multi-gene data set for one random-effect setting.
##   2. Compute observed gene statistics T_obs.
##   3. Generate a relatively large reference background T_perm_ref.
##   4. For B in a grid such as 1, 5, 10, 20, 50, 100, compare the eGene calls
##      against the reference B_ref result and against known truth.
##
## Run examples:
##   source("./lmm_egene_permutation_sensitivity.R")
##   ans <- run_permutation_sensitivity_demo(random = "subject_ri")
##   ans <- run_permutation_sensitivity_demo(random = "kinship")
##   ans <- run_permutation_sensitivity_demo(random = "lowrank")

suppressPackageStartupMessages({
  library(Rcpp)
})

this_file <- tryCatch(normalizePath(sys.frame(1)$ofile, mustWork = FALSE),
                      error = function(e) "lmm_egene_permutation_sensitivity.R")
script_dir <- dirname(this_file)
local_method_file <- file.path(script_dir, "lmm_egene_subject_ri_rcpp.R")
windows_method_file <- "./lmm_egene_subject_ri_rcpp.R"
if (file.exists(local_method_file)) {
  source(local_method_file)
} else {
  source(windows_method_file)
}

simulate_lmm_egene_dataset <- function(random = c("subject_ri", "kinship", "lowrank"),
                                       n_subjects = 160,
                                       cells_per_subject = 30,
                                       n_genes = 200,
                                       q = 200,
                                       causal_fraction = 0.10,
                                       beta_causal = 0.8,
                                       sigma_re = 0.7,
                                       sigma_e = 1.0,
                                       r_lowrank = 12,
                                       seed = 20260612) {
  random <- match.arg(random)
  set.seed(seed)

  is_causal <- runif(n_genes) < causal_fraction
  causal_snp <- rep(NA_integer_, n_genes)

  if (random == "subject_ri") {
    subject <- rep(seq_len(n_subjects), each = cells_per_subject)
    n_cells <- length(subject)
    X <- cbind(intercept = 1, batch = rbinom(n_cells, 1, 0.5), pc1 = rnorm(n_cells))
    Y <- matrix(NA_real_, n_cells, n_genes)
    G_list <- vector("list", n_genes)

    for (j in seq_len(n_genes)) {
      G <- matrix(rbinom(n_subjects * q, 2, 0.3), n_subjects, q)
      colnames(G) <- paste0("gene", j, "_snp", seq_len(q))
      G_list[[j]] <- G
      b <- rnorm(n_subjects, 0, sigma_re)
      y <- 0.25 * X[, "batch"] + 0.15 * X[, "pc1"] + b[subject] + rnorm(n_cells, 0, sigma_e)
      if (is_causal[j]) {
        causal_snp[j] <- sample.int(q, 1)
        y <- y + beta_causal * G[subject, causal_snp[j]]
      }
      Y[, j] <- y
    }
    colnames(Y) <- paste0("gene", seq_len(n_genes))
    return(list(random = random, Y = Y, X = X, G_list = G_list, subject = subject,
                truth = is_causal, causal_snp = causal_snp))
  }

  n <- n_subjects
  X <- cbind(intercept = 1, cov1 = rnorm(n), cov2 = rnorm(n))
  Y <- matrix(NA_real_, n, n_genes)
  G_list <- vector("list", n_genes)

  if (random == "kinship") {
    M <- scale(matrix(rnorm(n * 800), n, 800), center = TRUE, scale = TRUE)
    K <- tcrossprod(M) / ncol(M)
    K <- K / mean(diag(K))
    eig <- eigen(K, symmetric = TRUE)
    for (j in seq_len(n_genes)) {
      G <- matrix(rbinom(n * q, 2, 0.3), n, q)
      colnames(G) <- paste0("gene", j, "_snp", seq_len(q))
      G_list[[j]] <- G
      u <- eig$vectors %*% (sqrt(pmax(eig$values, 0)) * rnorm(n, 0, sigma_re))
      y <- 0.25 * X[, "cov1"] + 0.15 * X[, "cov2"] + as.numeric(u) + rnorm(n, 0, sigma_e)
      if (is_causal[j]) {
        causal_snp[j] <- sample.int(q, 1)
        y <- y + beta_causal * G[, causal_snp[j]]
      }
      Y[, j] <- y
    }
    colnames(Y) <- paste0("gene", seq_len(n_genes))
    return(list(random = random, Y = Y, X = X, G_list = G_list, K = K, eig = eig,
                truth = is_causal, causal_snp = causal_snp))
  }

  Z_re <- scale(matrix(rnorm(n * r_lowrank), n, r_lowrank), center = TRUE, scale = TRUE) /
    sqrt(r_lowrank)
  for (j in seq_len(n_genes)) {
    G <- matrix(rbinom(n * q, 2, 0.3), n, q)
    colnames(G) <- paste0("gene", j, "_snp", seq_len(q))
    G_list[[j]] <- G
    u <- as.numeric(Z_re %*% rnorm(r_lowrank, 0, sigma_re))
    y <- 0.25 * X[, "cov1"] + 0.15 * X[, "cov2"] + u + rnorm(n, 0, sigma_e)
    if (is_causal[j]) {
      causal_snp[j] <- sample.int(q, 1)
      y <- y + beta_causal * G[, causal_snp[j]]
    }
    Y[, j] <- y
  }
  colnames(Y) <- paste0("gene", seq_len(n_genes))
  list(random = random, Y = Y, X = X, G_list = G_list, Z_re = Z_re,
       truth = is_causal, causal_snp = causal_snp)
}

scan_observed_for_sensitivity <- function(dat, subject_engine = "cpp_loop") {
  random <- dat$random
  if (random == "subject_ri") {
    obs <- scan_many_genes_lmm(dat$Y, dat$X, dat$G_list, dat$subject,
                               engine = subject_engine)
  } else if (random == "kinship") {
    obs <- scan_many_genes_lmm_kinship(dat$Y, dat$X, dat$G_list, dat$K, eig = dat$eig)
  } else {
    obs <- scan_many_genes_lmm_lowrank(dat$Y, dat$X, dat$G_list, dat$Z_re)
  }
  T_obs <- vapply(obs, function(z) z$T_gene, numeric(1))
  lambda <- vapply(obs, function(z) z$lambda, numeric(1))
  list(obs = obs, T_obs = T_obs, lambda = lambda)
}

permutation_background_for_sensitivity <- function(dat, lambda, B_ref = 100,
                                                   seed = 1,
                                                   subject_engine = "cpp_loop",
                                                   blocks = NULL) {
  random <- dat$random
  if (random == "subject_ri") {
    return(permutation_T_for_many_genes(
      Y = dat$Y, X = dat$X, G_list = dat$G_list, subject = dat$subject,
      B = B_ref, lambda = lambda, seed = seed, engine = subject_engine
    ))
  }
  if (random == "kinship") {
    return(permutation_T_for_many_genes_kinship(
      Y = dat$Y, X = dat$X, G_list = dat$G_list, K = dat$K,
      B = B_ref, lambda = lambda, eig = dat$eig, seed = seed, blocks = blocks
    ))
  }
  permutation_T_for_many_genes_lowrank(
    Y = dat$Y, X = dat$X, G_list = dat$G_list, Z_re = dat$Z_re,
    B = B_ref, lambda = lambda, seed = seed, blocks = blocks
  )
}

evaluate_permutation_grid <- function(T_obs, T_perm_ref, truth = NULL,
                                      B_grid = c(1, 2, 5, 10, 20, 50, 100),
                                      alpha = 0.05,
                                      n_repeats = 30,
                                      seed = 2,
                                      conservative = TRUE) {
  set.seed(seed)
  T_perm_ref <- as.matrix(T_perm_ref)
  B_ref <- ncol(T_perm_ref)
  B_grid <- sort(unique(B_grid[B_grid <= B_ref]))

  ref <- contrastive_fdr(T_obs, T_perm_ref, alpha = alpha, conservative = conservative)
  call_ref <- ref$significant

  rows <- list()
  for (B in B_grid) {
    for (rep_i in seq_len(n_repeats)) {
      cols <- if (B == B_ref) seq_len(B_ref) else sample.int(B_ref, B, replace = FALSE)
      fit <- contrastive_fdr(T_obs, T_perm_ref[, cols, drop = FALSE],
                             alpha = alpha, conservative = conservative)
      call <- fit$significant
      inter <- sum(call & call_ref)
      union <- sum(call | call_ref)
      jaccard <- if (union == 0) NA_real_ else inter / union
      ref_recall <- if (sum(call_ref) == 0) NA_real_ else inter / sum(call_ref)
      ref_precision <- if (sum(call) == 0) NA_real_ else inter / sum(call)

      if (!is.null(truth)) {
        truth <- as.logical(truth)
        tp <- sum(call & truth)
        fp <- sum(call & !truth)
        fn <- sum(!call & truth)
        fdp <- if ((tp + fp) == 0) 0 else fp / (tp + fp)
        power <- if ((tp + fn) == 0) NA_real_ else tp / (tp + fn)
      } else {
        fdp <- NA_real_
        power <- NA_real_
      }

      q_cor <- suppressWarnings(cor(ref$qvalue, fit$qvalue, method = "spearman",
                                    use = "pairwise.complete.obs"))

      rows[[length(rows) + 1L]] <- data.frame(
        B = B,
        iter = rep_i,
        n_discovery = sum(call),
        cutoff = fit$cutoff,
        jaccard_vs_ref = jaccard,
        recall_vs_ref = ref_recall,
        precision_vs_ref = ref_precision,
        q_spearman_vs_ref = q_cor,
        FDP = fdp,
        power = power
      )
    }
  }

  raw <- do.call(rbind, rows)
  metric_cols <- c("n_discovery", "jaccard_vs_ref", "recall_vs_ref",
                   "precision_vs_ref", "q_spearman_vs_ref", "FDP", "power")
  summary <- do.call(rbind, lapply(split(raw, raw$B), function(dd) {
    vals <- list(B = unique(dd$B))
    for (nm in metric_cols) {
      x <- dd[[nm]]
      vals[[paste0(nm, "_mean")]] <- mean(x, na.rm = TRUE)
      vals[[paste0(nm, "_sd")]] <- sd(x, na.rm = TRUE)
      vals[[paste0(nm, "_median")]] <- median(x, na.rm = TRUE)
    }
    as.data.frame(vals)
  }))
  rownames(summary) <- NULL

  list(
    reference = ref,
    reference_n_discovery = sum(call_ref),
    raw = raw,
    summary = summary
  )
}

run_permutation_sensitivity <- function(random = c("subject_ri", "kinship", "lowrank"),
                                        n_subjects = 160,
                                        cells_per_subject = 30,
                                        n_genes = 200,
                                        q = 200,
                                        causal_fraction = 0.10,
                                        beta_causal = 0.8,
                                        B_ref = 100,
                                        B_grid = c(1, 2, 5, 10, 20, 50, 100),
                                        n_repeats = 30,
                                        alpha = 0.05,
                                        seed = 20260612,
                                        subject_engine = "cpp_loop",
                                        conservative = FALSE) {
  random <- match.arg(random)
  message("Simulating data: ", random)
  dat <- simulate_lmm_egene_dataset(
    random = random,
    n_subjects = n_subjects,
    cells_per_subject = cells_per_subject,
    n_genes = n_genes,
    q = q,
    causal_fraction = causal_fraction,
    beta_causal = beta_causal,
    seed = seed
  )

  message("Scanning observed gene statistics")
  t_obs <- system.time({
    obs <- scan_observed_for_sensitivity(dat, subject_engine = subject_engine)
  })

  message("Generating reference permutation background: B_ref = ", B_ref)
  t_perm <- system.time({
    T_perm_ref <- permutation_background_for_sensitivity(
      dat, lambda = obs$lambda, B_ref = B_ref,
      seed = seed + 1, subject_engine = subject_engine
    )
  })

  message("Evaluating B grid")
  eval <- evaluate_permutation_grid(
    T_obs = obs$T_obs,
    T_perm_ref = T_perm_ref,
    truth = dat$truth,
    B_grid = B_grid,
    alpha = alpha,
    n_repeats = n_repeats,
    seed = seed + 2,
    conservative = conservative
  )

  list(
    data = dat,
    obs = obs,
    T_perm_ref = T_perm_ref,
    eval = eval,
    timing = list(observed = t_obs, permutation_ref = t_perm)
  )
}

run_permutation_sensitivity_demo <- function(random = c("subject_ri", "kinship", "lowrank")) {
  random <- match.arg(random)
  ans <- run_permutation_sensitivity(
    random = random,
    n_subjects = 80,
    cells_per_subject = 12,
    n_genes = 60,
    q = 80,
    causal_fraction = 0.20,
    beta_causal = 1.4,
    B_ref = 20,
    B_grid = c(1, 2, 5, 10, 20),
    n_repeats = 5,
    alpha = 0.05,
    subject_engine = "cpp_loop",
    conservative = FALSE
  )
  print(ans$eval$summary)
  invisible(ans)
}
