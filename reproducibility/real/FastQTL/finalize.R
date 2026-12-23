args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
stage_start <- proc.time()[[3L]]
out <- args[1L]
cfg <- jsonlite::read_json(file.path(out, "plan.json"), simplifyVector = FALSE)
stopifnot(cfg$mode != "onek_cell_pilot", cfg$B == 1000L)
tasks <- file.path(out, sprintf("task%05d.csv", seq_along(cfg$jobs)))
if (any(!file.exists(tasks))) stop("Some task outputs missing; no partial global q values")
timing_files <- file.path(out, sprintf("time%05d.csv", seq_along(cfg$jobs)))
if (any(!file.exists(timing_files))) stop("Some task timings missing")
timing <- do.call(rbind, lapply(timing_files, read.csv, stringsAsFactors = FALSE))
stopifnot(identical(timing$task, seq_along(cfg$jobs)), all(timing$task_elapsed_seconds >= 0))
x <- do.call(rbind, lapply(tasks, read.csv, stringsAsFactors = FALSE, check.names = FALSE))
r <- read.csv(cfg$reference, stringsAsFactors = FALSE, check.names = FALSE)
i <- match(r$gene_id, x$gene_id)
stopifnot(!anyNA(i), !anyDuplicated(x$gene_id), length(i) == nrow(x),
          all(x$status %in% c("ok", "constant_expression")))
x <- x[i, ]
stopifnot(all(x$n_cis_expected == r$n_snps_tested))
x$lmm_gene_q <- r$qvalue_original
x$lmm_eGene <- r$significant_original
reference_field <- function(name, fallback) if (name %in% names(r)) r[[name]] else rep(fallback, nrow(r))
x$lmm_lead_snp <- reference_field("lead_snp", NA_character_)
x$lmm_lead_nominal_p <- reference_field("lead_p", NA_real_)
x$lmm_reported_gene_elapsed_seconds <- reference_field("elapsed_sec", NA_real_)
x$lead_snp_same <- ifelse(x$status == "ok" & !is.na(x$lmm_lead_snp), x$lead_snp == x$lmm_lead_snp, NA)
tested <- x$status == "ok"
stopifnot(any(tested), all(x$beta_p[tested] >= 0 & x$beta_p[tested] <= 1))
q_begin <- proc.time()[[3L]]
q <- qvalue::qvalue(x$beta_p[tested])
q_seconds <- proc.time()[[3L]] - q_begin
x$fastqtl_gene_q <- NA_real_
x$fastqtl_gene_q[tested] <- q$qvalues
x$fastqtl_eGene <- !is.na(x$fastqtl_gene_q) & x$fastqtl_gene_q <= .05
x$lmm_eGene_on_shared_genes <- tested & x$lmm_eGene
write.csv(x, file.path(out, "fastqtl_gene_results.csv"), row.names = FALSE)
both <- sum(x$fastqtl_eGene & x$lmm_eGene_on_shared_genes)
either <- sum(x$fastqtl_eGene | x$lmm_eGene_on_shared_genes)
z <- data.frame(mode = cfg$mode, n_samples = unique(x$n_samples), reference_genes = nrow(x),
    tested_genes = sum(tested), constant_expression = sum(!tested), cis_pairs = sum(x$n_cis[tested]),
    fastqtl_eGenes = sum(x$fastqtl_eGene), lmm_eGenes_in_reference = sum(x$lmm_eGene),
    lmm_eGenes_on_shared_genes = sum(x$lmm_eGene_on_shared_genes), shared_eGenes = both,
    fastqtl_only = sum(x$fastqtl_eGene & !x$lmm_eGene_on_shared_genes),
    lmm_only_on_shared_genes = sum(!x$fastqtl_eGene & x$lmm_eGene_on_shared_genes),
    Jaccard = if (either) both / either else NA_real_, permutations = cfg$B, pi0 = q$pi0,
    interpretation = if (cfg$mode == "onek_cell") "NAIVE_CELL_INDEPENDENCE_DIAGNOSTIC" else "NATIVE_FASTQTL")
write.csv(z, file.path(out, "summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "R_sessionInfo.txt"))
stopifnot(sum(timing$n_genes_tested) == sum(tested), sum(timing$n_cis_tested) == z$cis_pairs)
as_utc <- function(value) as.POSIXct(value, format="%Y-%m-%dT%H:%M:%OSZ", tz="UTC")
start <- min(as_utc(timing$started_utc))
end <- max(as_utc(timing$finished_utc))
stopifnot(!is.na(start), !is.na(end), end >= start)
write.csv(timing, file.path(out, "timing_tasks.csv"), row.names = FALSE)
measured <- data.frame(mode = cfg$mode, tasks = nrow(timing),
  total_task_elapsed_seconds = sum(timing$task_elapsed_seconds),
  max_task_elapsed_seconds = max(timing$task_elapsed_seconds),
  first_task_to_last_task_wall_seconds = as.numeric(difftime(end, start, units="secs")),
  first_task_to_summary_wall_seconds = as.numeric(difftime(Sys.time(), start, units="secs")),
  input_prepare_seconds_summed = sum(timing$input_prepare_seconds),
  fastqtl_permutation_wall_seconds_summed = sum(timing$permutation_seconds),
  optional_nominal_scan_wall_seconds_summed = sum(timing$nominal_scan_seconds),
  optional_nominal_compress_wall_seconds_summed = sum(timing$nominal_compress_seconds),
  global_qvalue_seconds = q_seconds, finalize_elapsed_seconds = proc.time()[[3L]] - stage_start)
write.csv(measured, file.path(out, "timing_summary.csv"), row.names = FALSE)
writeLines("Global qvalue completed over all tested genes in this run.", file.path(out, "SUCCESS"))
print(z)
