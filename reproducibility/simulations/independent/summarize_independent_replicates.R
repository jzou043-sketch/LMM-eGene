args <- commandArgs(trailingOnly = TRUE)
script_args <- commandArgs(FALSE)
script <- sub("^--file=", "", script_args[grepl("^--file=", script_args)][1L])
source(file.path(dirname(normalizePath(script)), "replicate_helpers.R"))
root <- if (length(args)) args[1L] else Sys.getenv("OUTDIR", "results_independent_R1000")
expected <- env_integer("N_REPS", 1000L)
if (!dir.exists(root)) stop("Missing result directory: ", root)
files <- list.files(root, pattern = "^repeat_[0-9]+[.]rds$", recursive = TRUE, full.names = TRUE)
if (!length(files)) stop("No repeat checkpoints found")

status_rows <- type_rows <- gene_rows <- gc_rows <- runtime_rows <- list()
common_cfg <- NULL
seen <- character()
for (path in files) {
  x <- tryCatch(readRDS(path), error = function(e) stop("Unreadable checkpoint: ", path))
  m <- x$meta
  if (is.null(m) || !identical(m$method, "LMM_eGene") ||
      !x$status %in% c("success", "failed") || !m$combination %in% 1:21 || m$repetition < 1L ||
      m$repetition > expected) stop("Checkpoint outside requested scope: ", path)
  expected_scenario <- c("subject_ri", "kinship", "lowrank")[(m$combination - 1L) %% 3L + 1L]
  if (!identical(m$scenario, expected_scenario)) stop("Unexpected scenario in ", path)
  key <- paste(m$combination, m$repetition, sep = ":")
  if (key %in% seen) stop("Duplicate combination/repetition: ", key)
  seen <- c(seen, key)
  if (is.null(common_cfg)) common_cfg <- m$configuration
  if (!identical(common_cfg, m$configuration)) stop("Mixed code/configuration in results: ", path)
  expected_seeds <- simulation_seeds(m$combination, m$repetition, common_cfg$seed_base)
  if (!identical(m$seeds, expected_seeds)) stop("Unexpected seeds in ", path)
  s <- m$setting
  meta <- data.frame(method = "LMM_eGene", combination = m$combination,
    setting_id = s$setting_id, scenario = m$scenario, repetition = m$repetition,
    subjects = s$subjects, genes = s$genes, snps_per_gene = s$snps_per_gene,
    vc_estimator = if (m$scenario == "subject_ri") "ANOVA" else common_cfg$vc_estimator,
    B = common_cfg$B, seed_null = unname(m$seeds["null"]),
    seed_causal = unname(m$seeds["causal"]), seed_permutation = unname(m$seeds["permutation"]))
  error <- if (x$status == "failed") x$error else ""
  status_rows[[length(status_rows) + 1L]] <- cbind(meta, status = x$status, error = error,
    warnings = paste(x$warnings, collapse = " | "))
  if (x$status != "success") next
  append_meta <- function(z) {
    if (is.null(z)) return(NULL)
    # B is already recorded in the common metadata.
    if ("B" %in% names(z)) z$B <- NULL
    cbind(meta[rep(1L, nrow(z)), , drop = FALSE], z, row.names = NULL)
  }
  type_rows[[length(type_rows) + 1L]] <- append_meta(x$metrics$type1)
  gene_rows[[length(gene_rows) + 1L]] <- append_meta(x$metrics$gene)
  gc_rows[[length(gc_rows) + 1L]] <- append_meta(x$metrics$lambda_gc)
  runtime_rows[[length(runtime_rows) + 1L]] <- append_meta(x$metrics$runtime)
}
status <- bind_tables(status_rows)
type1 <- bind_tables(type_rows)
gene <- bind_tables(gene_rows)
lambda_gc <- bind_tables(gc_rows)
runtime <- bind_tables(runtime_rows)

completion <- do.call(rbind, lapply(1:21, function(combo) {
  rows <- status[status$combination == combo, , drop = FALSE]
  grid <- parameter_grid()[(combo - 1L) %/% 3L + 1L, ]
  data.frame(combination = combo,
    setting_id = if (nrow(rows)) rows$setting_id[1L] else grid$setting_id,
    scenario = c("subject_ri", "kinship", "lowrank")[(combo - 1L) %% 3L + 1L],
    n_requested = expected, n_success = sum(rows$status == "success"),
    n_failed = sum(rows$status == "failed"), n_missing = expected - nrow(rows),
    complete = nrow(rows) == expected && all(rows$status == "success"))
}))
groups <- c("method", "combination", "setting_id", "scenario", "subjects", "genes",
            "snps_per_gene", "vc_estimator", "B")
summarize_metric <- function(data, value, label, extra = character()) {
  if (!nrow(data)) return(data.frame())
  cols <- c(groups, extra)
  split_key <- do.call(interaction, c(data[cols], list(drop = TRUE, lex.order = TRUE)))
  answer <- bind_tables(lapply(split(data, split_key), function(d) {
    z <- metric_summary(d[[value]])
    names(z)[-1L] <- paste0(label, "_", names(z)[-1L])
    cbind(d[1L, cols, drop = FALSE], z, row.names = NULL)
  }))
  answer <- merge(answer, completion[, c("combination", "n_requested", "n_success", "n_failed",
                                        "n_missing", "complete")], by = "combination", sort = FALSE)
  answer[order(answer$combination), , drop = FALSE]
}
fdr <- summarize_metric(gene, "FDP", "FDR", "alpha")
power <- summarize_metric(gene, "power", "power", "alpha")
type_summary <- summarize_metric(type1, "empirical_type1", "type1_error", "alpha")
gc_summary <- summarize_metric(lambda_gc, "lambda_gc", "lambda_gc")
runtime_summary <- summarize_metric(runtime, "elapsed_sec", "elapsed_sec", "stage")

out <- file.path(root, "summary")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
write_table <- function(data, name) {
  temp <- tempfile(".summary-", tmpdir = out)
  on.exit(unlink(temp), add = TRUE)
  write.csv(data, temp, row.names = FALSE, na = "NA")
  target <- file.path(out, name)
  if (file.exists(target)) file.remove(target)
  if (!file.rename(temp, target)) stop("Cannot save ", target)
}
write_table(completion, "completion.csv")
write_table(status, "repeat_status.csv")
write_table(type1, "per_repeat_type1_error.csv")
write_table(gene, "per_repeat_gene_FDP_power.csv")
write_table(lambda_gc, "per_repeat_lambda_gc.csv")
write_table(runtime, "per_repeat_runtime.csv")
write_table(type_summary, "summary_type1_error.csv")
write_table(fdr, "summary_FDR.csv")
write_table(power, "summary_power.csv")
write_table(gc_summary, "summary_lambda_gc.csv")
write_table(runtime_summary, "summary_runtime.csv")
saveRDS(common_cfg, file.path(out, "configuration.rds"))

print(completion, row.names = FALSE)
cat("\nSuccess:", sum(status$status == "success"), "of", expected * 21L,
    "\nSummary directory:", normalizePath(out), "\n")
if (nrow(type1) && any(type1$n_invalid > 0)) {
  warning("Some null p values are invalid; inspect n_invalid before interpreting calibration")
}
if (nrow(gene) && any(is.na(gene$power))) warning("Some repeats have no causal genes: Power undefined")
if (!all(completion$complete)) {
  warning("Incomplete runs: means use successful repeats only and are NOT final estimates")
  if (env_flag("REQUIRE_COMPLETE", FALSE)) stop("Incomplete experiment")
}
