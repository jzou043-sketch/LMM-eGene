#!/usr/bin/env Rscript

## Server runner for permutation-sensitivity experiments.
## No plots are produced. Outputs are CSV/RDS files.
##
## Required files in the same directory:
##   lmm_egene_subject_ri_rcpp.R
##   lmm_egene_permutation_sensitivity.R
##
## Example:
##   Rscript run_lmm_egene_perm_sbatch.R \
##     --scenario subject_ri \
##     --outdir results_perm \
##     --n-subjects 500 \
##     --cells-per-subject 50 \
##     --n-genes 1000 \
##     --q 1000 \
##     --b-ref 1000 \
##     --n-repeats 50

parse_args <- function(x) {
  out <- list()
  i <- 1
  while (i <= length(x)) {
    key <- x[[i]]
    if (!startsWith(key, "--")) {
      stop("Unexpected argument: ", key)
    }
    key <- sub("^--", "", key)
    if (i == length(x) || startsWith(x[[i + 1]], "--")) {
      out[[key]] <- TRUE
      i <- i + 1
    } else {
      out[[key]] <- x[[i + 1]]
      i <- i + 2
    }
  }
  out
}

get_arg <- function(args, name, default = NULL, type = c("character", "integer", "numeric", "logical")) {
  type <- match.arg(type)
  if (!name %in% names(args)) return(default)
  val <- args[[name]]
  if (type == "integer") return(as.integer(val))
  if (type == "numeric") return(as.numeric(val))
  if (type == "logical") {
    if (is.logical(val)) return(val)
    return(tolower(val) %in% c("true", "t", "1", "yes", "y"))
  }
  val
}

cmd <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", cmd, value = TRUE)
script_path <- if (length(file_arg)) sub("^--file=", "", file_arg[[1]]) else "run_lmm_egene_perm_sbatch.R"
script_dir <- dirname(normalizePath(script_path, mustWork = FALSE))
setwd(script_dir)

args <- parse_args(commandArgs(trailingOnly = TRUE))

scenario <- get_arg(args, "scenario", Sys.getenv("SCENARIO", "subject_ri"))
scenario <- match.arg(scenario, c("subject_ri", "kinship", "lowrank"))

outdir <- get_arg(args, "outdir", Sys.getenv("OUTDIR", "results_perm_sensitivity"))
n_subjects <- get_arg(args, "n-subjects", as.integer(Sys.getenv("N_SUBJECTS", "500")), "integer")
cells_per_subject <- get_arg(args, "cells-per-subject", as.integer(Sys.getenv("CELLS_PER_SUBJECT", "50")), "integer")
n_genes <- get_arg(args, "n-genes", as.integer(Sys.getenv("N_GENES", "1000")), "integer")
q <- get_arg(args, "q", as.integer(Sys.getenv("Q_SNPS", "1000")), "integer")
causal_fraction <- get_arg(args, "causal-fraction", as.numeric(Sys.getenv("CAUSAL_FRACTION", "0.10")), "numeric")
beta_causal <- get_arg(args, "beta-causal", as.numeric(Sys.getenv("BETA_CAUSAL", "0.8")), "numeric")
B_ref <- get_arg(args, "b-ref", as.integer(Sys.getenv("B_REF", "1000")), "integer")
B_grid_string <- get_arg(args, "b-grid", Sys.getenv("B_GRID", "1,2,5,10,20,50,100,200,500,1000"))
B_grid <- as.integer(strsplit(B_grid_string, ",")[[1]])
n_repeats <- get_arg(args, "n-repeats", as.integer(Sys.getenv("N_REPEATS", "50")), "integer")
alpha <- get_arg(args, "alpha", as.numeric(Sys.getenv("ALPHA", "0.05")), "numeric")
seed <- get_arg(args, "seed", as.integer(Sys.getenv("SEED", "20260612")), "integer")
subject_engine <- get_arg(args, "subject-engine", Sys.getenv("SUBJECT_ENGINE", "cpp_loop"))
conservative <- get_arg(args, "conservative", tolower(Sys.getenv("CONSERVATIVE", "false")) %in% c("true", "1", "yes"), "logical")

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(outdir, paste0("log_", scenario, ".txt"))
zz <- file(log_file, open = "wt")
sink(zz, split = TRUE)
sink(zz, type = "message")
on.exit({
  sink(type = "message")
  sink()
  close(zz)
}, add = TRUE)

cat("=== LMM-eGene permutation sensitivity ===\n")
cat("scenario:", scenario, "\n")
cat("start:", format(Sys.time()), "\n")
cat("working directory:", getwd(), "\n")
cat("R version:", R.version.string, "\n\n")

source(file.path(script_dir, "lmm_egene_permutation_sensitivity.R"))

param <- data.frame(
  scenario = scenario,
  n_subjects = n_subjects,
  cells_per_subject = cells_per_subject,
  n_genes = n_genes,
  q = q,
  causal_fraction = causal_fraction,
  beta_causal = beta_causal,
  B_ref = B_ref,
  B_grid = paste(B_grid, collapse = ","),
  n_repeats = n_repeats,
  alpha = alpha,
  seed = seed,
  subject_engine = subject_engine,
  conservative = conservative
)
print(param)
write.csv(param, file.path(outdir, paste0("parameters_", scenario, ".csv")), row.names = FALSE)

t_all <- system.time({
  ans <- run_permutation_sensitivity(
    random = scenario,
    n_subjects = n_subjects,
    cells_per_subject = cells_per_subject,
    n_genes = n_genes,
    q = q,
    causal_fraction = causal_fraction,
    beta_causal = beta_causal,
    B_ref = B_ref,
    B_grid = B_grid,
    n_repeats = n_repeats,
    alpha = alpha,
    seed = seed,
    subject_engine = subject_engine,
    conservative = conservative
  )
})

cat("\nTotal runtime:\n")
print(t_all)

prefix <- file.path(outdir, scenario)

write.csv(ans$eval$summary, paste0(prefix, "_B_sensitivity_summary.csv"), row.names = FALSE)
write.csv(ans$eval$raw, paste0(prefix, "_B_sensitivity_raw.csv"), row.names = FALSE)
write.csv(ans$eval$reference$table, paste0(prefix, "_reference_fdr_table.csv"), row.names = FALSE)
write.csv(data.frame(gene = names(ans$obs$T_obs), T_obs = ans$obs$T_obs),
          paste0(prefix, "_T_obs.csv"), row.names = FALSE)
write.csv(data.frame(gene = colnames(ans$data$Y), truth = ans$data$truth, causal_snp = ans$data$causal_snp),
          paste0(prefix, "_truth.csv"), row.names = FALSE)
write.csv(data.frame(
  scenario = scenario,
  observed_elapsed = unname(ans$timing$observed[["elapsed"]]),
  permutation_ref_elapsed = unname(ans$timing$permutation_ref[["elapsed"]]),
  total_elapsed = unname(t_all[["elapsed"]])
), paste0(prefix, "_timing.csv"), row.names = FALSE)

saveRDS(ans, paste0(prefix, "_full_result.rds"))
saveRDS(ans$T_perm_ref, paste0(prefix, "_T_perm_ref.rds"))

cat("\nReference discoveries:", ans$eval$reference_n_discovery, "\n")
cat("Output prefix:", prefix, "\n")
cat("finish:", format(Sys.time()), "\n")
