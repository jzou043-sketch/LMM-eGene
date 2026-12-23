args <- commandArgs(FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)][1L])
folder <- dirname(normalizePath(script))
source(file.path(folder, "replicate_helpers.R"))
source(file.path(folder, "lmm_egene_subject_ri_rcpp.R"))

for (task in 1:840) {
  m <- task_mapping(task, 1000L, 25L)
  stopifnot(length(m$repetitions) == 25L, m$combination %in% 1:21)
}
stopifnot(task_mapping(840L, 1000L, 25L)$combination == 21L,
          identical(task_mapping(840L, 1000L, 25L)$repetitions, 976:1000))
for (count in c(1L, 7L, 26L, 1000L)) {
  mapping <- lapply(seq_len(21L * ceiling(count / 25L)), task_mapping,
                    n_reps = count, reps_per_task = 25L)
  for (combo in 1:21) {
    reps <- unlist(lapply(Filter(function(m) m$combination == combo, mapping), `[[`, "repetitions"))
    stopifnot(identical(as.integer(reps), seq_len(count)))
  }
}
seeds <- unlist(lapply(1:21, function(combo) unlist(lapply(1:1000,
  function(rep) simulation_seeds(combo, rep, 20261008L)))))
stopifnot(!anyDuplicated(seeds))
z <- metric_summary(c(0, 0.1, 0.2))
stopifnot(abs(z$mean - 0.1) < 1e-12, abs(z$mcse - sd(c(0, 0.1, 0.2)) / sqrt(3)) < 1e-12)
A <- matrix(c(2, 1, 1, 2), 2)
b <- c(-1, 2)
vc <- nonnegative_moments(A, b)
stopifnot(max(abs(vc - c(0, 1))) < 1e-12)

cfg <- read_configuration()
cfg$cells_per_subject <- 5L
cfg$r_lowrank <- 4L
cfg$B <- 4L
cfg$causal_fraction <- 0.5
cfg$save_qq <- TRUE
setting <- parameter_grid()[1L, ]
setting$subjects <- 40L
setting$genes <- 12L
setting$snps_per_gene <- 30L
original <- list(kinship = estimate_lambda_rehe_kinship, lowrank = estimate_lambda_rehe_lowrank)
known_scan <- lapply(c(rep(0.9, 21L), rep(0, 5L)), function(z) list(T_gene = z, lambda = 0))
known_truth <- c(rep(TRUE, 20L), rep(FALSE, 6L))
known <- gene_metrics(known_scan, matrix(0, 26L, cfg$B), known_truth, cfg)
stopifnot(known$TP == 20L, known$FP == 1L, known$FN == 0L,
          abs(known$FDP - 1 / 21) < 1e-12, known$power == 1)
bad <- tryCatch({gene_metrics(known_scan, matrix(NA_real_, 26L, cfg$B), known_truth, cfg); FALSE},
                error = function(e) TRUE)
stopifnot(bad)
for (mode in c("legacy_he", "rehe")) {
  cfg$vc_estimator <- mode
  assign("estimate_lambda_rehe_kinship", original$kinship, envir = .GlobalEnv)
  assign("estimate_lambda_rehe_lowrank", original$lowrank, envir = .GlobalEnv)
  if (mode == "rehe") enable_rehe()
  for (i in 1:3) {
    scenario <- c("subject_ri", "kinship", "lowrank")[i]
    seeds <- simulation_seeds(i, 1L, cfg$seed_base)
    a <- run_one_repeat(scenario, setting, cfg, seeds, tempdir())
    a2 <- run_one_repeat(scenario, setting, cfg, seeds, tempdir())
    stopifnot(identical(a$type1, a2$type1), identical(a$gene, a2$gene),
              nrow(a$type1) == 4L, all(a$type1$n_tests + a$type1$n_invalid == 360L),
              a$gene$FDP >= 0, a$gene$FDP <= 1, a$gene$power >= 0, a$gene$power <= 1)
    cat("PASS:", mode, scenario, "FDP", a$gene$FDP, "Power", a$gene$power, "\n")
  }
}
cat("All mapping, seed, MCSE, constrained-estimation and simulation tests passed.\n")

test_root <- tempfile("lmm-egene-checkpoints-")
Sys.setenv(N_REPS = "2", REPS_PER_TASK = "2", TEST_SUBJECTS = "80", TEST_GENES = "12",
           TEST_SNPS = "30", CELLS_PER_SUBJECT = "5", R_LOWRANK = "4", B_PERM = "3",
           OUTDIR = test_root, VC_ESTIMATOR = "rehe")
runner <- file.path(folder, "run_independent_replicates.R")
for (id in 1:21) {
  Sys.setenv(SLURM_ARRAY_TASK_ID = as.character(id))
  source(runner)
}
checkpoints <- list.files(test_root, pattern = "^repeat_[0-9]+[.]rds$", recursive = TRUE,
                          full.names = TRUE)
stopifnot(length(checkpoints) == 42L)
before <- tools::md5sum(checkpoints)
Sys.setenv(SLURM_ARRAY_TASK_ID = "1")
source(runner)
stopifnot(identical(before, tools::md5sum(checkpoints)))
Sys.setenv(B_PERM = "4")
rejected <- tryCatch({ source(runner); FALSE }, error = function(e) {
  grepl("different code/configuration", conditionMessage(e), fixed = TRUE)
})
stopifnot(rejected)
Sys.setenv(B_PERM = "3", REQUIRE_COMPLETE = "true")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
summarizer <- file.path(folder, "summarize_independent_replicates.R")
exit <- system2(rscript, c("--vanilla", shQuote(summarizer), shQuote(test_root)))
stopifnot(exit == 0L)
completion <- read.csv(file.path(test_root, "summary", "completion.csv"))
stopifnot(nrow(completion) == 21L, all(completion$n_success == 2L), all(completion$complete))
fdr <- read.csv(file.path(test_root, "summary", "summary_FDR.csv"))
stopifnot(nrow(fdr) == 21L, all(fdr$n_repeats_used == 2L))
saved <- readRDS(checkpoints[1L])
failed <- saved
failed$status <- "failed"
failed$error <- "Synthetic failure for summary audit"
failed$metrics <- NULL
atomic_save(failed, checkpoints[1L])
exit <- system2(rscript, c("--vanilla", shQuote(summarizer), shQuote(test_root)))
stopifnot(exit != 0L)
completion <- read.csv(file.path(test_root, "summary", "completion.csv"))
stopifnot(sum(completion$n_failed) == 1L)
atomic_save(saved, checkpoints[1L])
cat("Checkpoint/resume/config mismatch/completion/failure handling tests passed.\n")
cat("Temporary integration outputs:", test_root, "\n")
