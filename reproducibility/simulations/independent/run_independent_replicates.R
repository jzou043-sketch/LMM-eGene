args <- commandArgs(FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)][1L])
package_dir <- dirname(normalizePath(script, mustWork = TRUE))
source(file.path(package_dir, "replicate_helpers.R"))

n_reps <- env_integer("N_REPS", 1000L)
if (n_reps > 99999L) stop("N_REPS exceeds the nonoverlapping seed stride")
reps_per_task <- env_integer("REPS_PER_TASK", 25L)
task_id <- env_integer("SLURM_ARRAY_TASK_ID", 1L)
mapping <- task_mapping(task_id, n_reps, reps_per_task)
cfg <- read_configuration()
setting <- setting_for_task(mapping, cfg)
outroot <- Sys.getenv("OUTDIR", file.path(package_dir, "results_independent_R1000"))
outdir <- file.path(outroot, setting$setting_id, mapping$scenario)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

source_files <- file.path(package_dir, c("lmm_egene_subject_ri_rcpp.R", "replicate_helpers.R",
                                       "run_independent_replicates.R"))
hashes <- tools::md5sum(source_files)
names(hashes) <- basename(source_files)
cfg$source_md5 <- hashes
cfg$R_version <- R.version.string
cfg$Rcpp_version <- as.character(packageVersion("Rcpp"))
cfg$blas_threads <- Sys.getenv("OPENBLAS_NUM_THREADS", "unset")
source(file.path(package_dir, "lmm_egene_subject_ri_rcpp.R"))
if (cfg$vc_estimator == "rehe") enable_rehe()

cat("Method: LMM_eGene only\nScenario:", mapping$scenario,
    "\nSetting:", setting$setting_id, "\nRepeats:", paste(range(mapping$repetitions), collapse = "-"),
    "\nTarget per combination:", n_reps, "\nB:", cfg$B,
    "\nVC estimator (kinship/lowrank):", cfg$vc_estimator, "\n")

failures <- 0L
for (repetition in mapping$repetitions) {
  path <- file.path(outdir, sprintf("repeat_%04d.rds", repetition))
  seeds <- simulation_seeds(mapping$combination, repetition, cfg$seed_base)
  meta <- list(method = "LMM_eGene", setting = setting, scenario = mapping$scenario,
               combination = mapping$combination, repetition = repetition, seeds = seeds,
               configuration = cfg)
  if (file.exists(path)) {
    previous <- tryCatch(readRDS(path), error = function(e) NULL)
    if (!is.null(previous) && !identical(previous$meta, meta)) {
      stop("Existing repeat uses different code/configuration. Choose a new OUTDIR: ", path)
    }
    if (!is.null(previous) && previous$status == "success") {
      cat(format(Sys.time()), "SKIP completed", repetition, "\n")
      next
    }
  }
  # A directory lock prevents duplicate submissions from overwriting the same repeat.
  lock <- paste0(path, ".lock")
  if (!dir.create(lock, showWarnings = FALSE)) stop("Repeat locked by another task: ", lock)
  result <- tryCatch({
    cat(format(Sys.time()), "START", repetition, "seeds", seeds, "\n")
    warnings_seen <- character()
    answer <- withCallingHandlers(
      run_one_repeat(mapping$scenario, setting, cfg, seeds, outdir),
      warning = function(w) {
        warnings_seen <<- c(warnings_seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    list(status = "success", meta = meta, metrics = answer,
         warnings = unique(warnings_seen), finish = format(Sys.time()))
  }, error = function(e) {
    list(status = "failed", meta = meta, error = conditionMessage(e), finish = format(Sys.time()))
  })
  tryCatch(atomic_save(result, path), finally = unlink(lock, recursive = TRUE))
  if (result$status == "failed") {
    failures <- failures + 1L
    cat(format(Sys.time()), "FAILED", repetition, result$error, "\n")
  } else {
    cat(format(Sys.time()), "DONE", repetition, "FDP", result$metrics$gene$FDP,
        "power", result$metrics$gene$power, "\n")
  }
  rm(result)
  gc(FALSE)
}
if (failures) stop(failures, " repeats failed; successful checkpoints retained")
cat("Chunk complete\n")
