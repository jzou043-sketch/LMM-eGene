suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args)) args[1] else Sys.getenv("LMM_SUMMARY_ROOT", "")
if (!nzchar(root)) stop("Supply the summary directory as the first argument.")
root <- normalizePath(root, winslash = "/", mustWork = TRUE)
out <- file.path(root, "figures_simulation")
dir.create(out, showWarnings = FALSE)
read_table <- function(name) read.csv(file.path(root, name), check.names = FALSE)
source_names <- c("completion.csv", "summary_power.csv", "summary_FDR.csv",
                  "summary_lambda_gc.csv", "summary_type1_error.csv",
                  "summary_runtime.csv", "repeat_status.csv",
                  "per_repeat_lambda_gc.csv")
source_hash <- tools::md5sum(file.path(root, source_names))
cfg <- list(B=unique(read_table("summary_power.csv")$B))
stopifnot(cfg$B == 20L)
completion <- read_table("completion.csv")
power <- read_table("summary_power.csv")
fdr <- read_table("summary_FDR.csv")
gc <- read_table("summary_lambda_gc.csv")
type1 <- read_table("summary_type1_error.csv")
runtime <- read_table("summary_runtime.csv")
status <- read_table("repeat_status.csv")
gc_raw <- read_table("per_repeat_lambda_gc.csv")
stopifnot(nrow(completion) == 21L, nrow(power) == 21L, nrow(fdr) == 21L,
          nrow(gc) == 21L, all(power$alpha == .05), all(fdr$alpha == .05),
          !anyDuplicated(power$combination), !anyDuplicated(gc_raw[c("combination", "repetition")]))

scenarios <- c("subject_ri", "kinship", "lowrank")
scenario_titles <- c("Subject RI", "Kinship", "Low rank")
colors <- c("#222222", "#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")
shapes <- c(16, 15, 17, 18, 8, 3, 4)
setting_names <- c("1: (500, 1000, 1000)", "2: (200, 1000, 1000)",
                   "3: (1000, 1000, 1000)", "4: (500, 500, 1000)",
                   "5: (500, 2000, 1000)", "6: (500, 1000, 500)",
                   "7: (500, 1000, 2000)")
names(colors) <- names(shapes) <- setting_names
legend_title <- "Configuration: (subjects, genes, SNPs/gene)"
decorate <- function(d) {
  d$setting_index <- (d$combination - 1L) %/% 3L + 1L
  d$setting <- factor(setting_names[d$setting_index], levels = setting_names)
  d$scenario_label <- factor(d$scenario, levels = scenarios, labels = scenario_titles)
  d
}
common_scales <- function() list(
  scale_color_manual(values = colors, limits = setting_names, drop = FALSE, name = legend_title),
  scale_shape_manual(values = shapes, limits = setting_names, drop = FALSE, name = legend_title)
)
base_theme <- theme_classic(base_size = 12, base_family = "Arial") + theme(
  text = element_text(color = "black"),
  axis.title = element_text(face = "bold", size = 12),
  axis.text = element_text(color = "black", size = 10.5),
  axis.line = element_line(linewidth = .45),
  axis.ticks = element_line(linewidth = .4),
  panel.grid.major.y = element_line(color = "#E6E9ED", linewidth = .35),
  plot.title = element_text(face = "bold", size = 14, hjust = .5, margin = margin(b = 9)),
  plot.tag = element_text(face = "bold", size = 17),
  plot.tag.position = "topleft",
  plot.margin = margin(12, 12, 10, 14),
  legend.position = "bottom", legend.title.position = "top",
  legend.title = element_text(size = 11, face = "bold", hjust = .5),
  legend.text = element_text(size = 10), legend.key.width = grid::unit(16, "pt"),
  legend.key.height = grid::unit(14, "pt"),
  strip.background = element_blank(), strip.text = element_text(face = "bold", size = 12),
  panel.spacing = grid::unit(15, "pt"),
  plot.caption = element_text(size = 9, hjust = 0, color = "#333333", lineheight = 1.15)
)
legend_guides <- guides(color = guide_legend(nrow = 3, byrow = TRUE),
                        shape = guide_legend(nrow = 3, byrow = TRUE))
footnote <- paste0("Points are independent-repeat means; bars are approximate 95% Monte Carlo confidence intervals. B = ", cfg$B, ".\n",
                   "* Kinship configuration 2: 998/1000 successful repeats; numerical failures remain unresolved. Calibration uses valid SNP p values only.")

metrics <- list(Power = power, FDR = fdr, GC = gc)
prefixes <- c("power", "FDR", "lambda_gc")
metric_long <- do.call(rbind, lapply(seq_along(metrics), function(i) {
  d <- decorate(metrics[[i]])
  pref <- prefixes[i]
  d$metric <- names(metrics)[i]
  d$mean <- d[[paste0(pref, "_mean")]]
  d$lower <- d[[paste0(pref, "_ci95_lower")]]
  d$upper <- d[[paste0(pref, "_ci95_upper")]]
  d[c("combination", "setting_index", "setting", "scenario", "metric", "mean", "lower", "upper", "n_repeats_used", "complete")]
}))
write.csv(metric_long, file.path(out, "Figure_1_plot_data.csv"), row.names = FALSE)

panels <- list()
for (i in 1:3) for (j in 1:3) {
  d <- metric_long[metric_long$metric == names(metrics)[i] & metric_long$scenario == scenarios[j], ]
  yl <- list(c(.60, 1.025), c(.015, .055), c(.995, 1.010))[[i]]
  br <- list(seq(.6, 1, .1), seq(.02, .05, .01), c(.995, 1, 1.005, 1.010))[[i]]
  ref <- c(1, .05, 1)[i]
  labs_x <- as.character(1:7)
  if (j == 2) labs_x[2] <- "2*"
  ytitle <- list("Power", "Empirical FDR", expression(lambda[GC]))[[i]]
  p <- ggplot(d, aes(setting_index, mean, color = setting, shape = setting)) +
    geom_hline(yintercept = ref, color = if (i == 2) "#D64550" else "#8B929A",
               linetype = "dashed", linewidth = .5) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = .13, linewidth = .65, show.legend = FALSE) +
    geom_point(size = 2.7, stroke = .9, show.legend = TRUE) + common_scales() +
    scale_x_continuous(breaks = 1:7, labels = labs_x, limits = c(.65, 7.35)) +
    scale_y_continuous(breaks = br, labels = if (i == 3) function(x) sprintf("%.3f", x) else waiver()) +
    coord_cartesian(ylim = yl) +
    labs(x = if (i == 3) "Configuration" else NULL,
         y = if (j == 1) ytitle else NULL,
         title = if (i == 1) scenario_titles[j] else NULL,
         tag = if (i == 1) letters[j] else NULL) +
    base_theme + legend_guides
  panels[[length(panels) + 1L]] <- p
}
fig1 <- wrap_plots(panels, ncol = 3, guides = "collect") +
  plot_annotation(caption = footnote,
                  theme = base_theme + theme(plot.margin = margin(8, 15, 8, 10)))
fig1 <- fig1 & theme(legend.position = "bottom")

cal <- decorate(type1)
cal$ratio <- cal$type1_error_mean / cal$alpha
cal$lower <- cal$type1_error_ci95_lower / cal$alpha
cal$upper <- cal$type1_error_ci95_upper / cal$alpha
write.csv(cal, file.path(out, "Figure_2_plot_data.csv"), row.names = FALSE)
cal_panels <- lapply(seq_along(scenarios), function(j) {
  d <- cal[cal$scenario == scenarios[j], ]
  ggplot(d, aes(alpha, ratio, color = setting, shape = setting, group = setting)) +
    geom_hline(yintercept = 1, color = "#8B929A", linetype = "dashed", linewidth = .5) +
    geom_line(linewidth = .65) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = .4, alpha = .75, show.legend = FALSE) +
    geom_point(size = 2.4, stroke = .8) + common_scales() +
    scale_x_log10(breaks = c(.0001, .001, .01, .05),
                  labels = c("0.0001", "0.001", "0.01", "0.05"),
                  expand = expansion(mult = c(.07, .07))) +
    scale_y_continuous(breaks = seq(.7, 1.2, .1)) + coord_cartesian(ylim = c(.72, 1.18)) +
    labs(x = "Nominal SNP p-value threshold", y = if (j == 1) "Observed / nominal Type I error" else NULL,
         title = scenario_titles[j]) + base_theme + legend_guides
})
fig2 <- wrap_plots(cal_panels, ncol = 3, guides = "collect") +
  plot_annotation(tag_levels = "a", caption = footnote,
                  theme = base_theme + theme(plot.margin = margin(8, 15, 8, 10)))
fig2 <- fig2 & theme(legend.position = "bottom")

rt <- decorate(runtime[runtime$stage == "total_repeat", ])
stopifnot(nrow(rt) == 21L)
rt_long <- do.call(rbind, lapply(1:3, function(k) {
  ids <- list(c(2, 1, 3), c(4, 1, 5), c(6, 1, 7))[[k]]
  d <- rt[rt$setting_index %in% ids, ]
  d$sweep <- c("Subjects", "Genes", "cis SNPs per gene")[k]
  d$x <- d[[c("subjects", "genes", "snps_per_gene")[k]]]
  d
}))
rt_long$sweep <- factor(rt_long$sweep, levels = c("Subjects", "Genes", "cis SNPs per gene"))
write.csv(rt_long, file.path(out, "Figure_3_plot_data.csv"), row.names = FALSE)
runtime_panels <- list()
for (i in 1:3) for (j in 1:3) {
  d <- rt_long[rt_long$scenario == scenarios[i] & rt_long$sweep == levels(rt_long$sweep)[j], ]
  d <- d[order(d$x), ]
  xticks <- sort(unique(d$x))
  runtime_panels[[length(runtime_panels) + 1L]] <-
    ggplot(d, aes(x, elapsed_sec_mean)) +
    geom_line(aes(group = 1), color = "#818A93", linewidth = .65) +
    geom_errorbar(aes(ymin = elapsed_sec_ci95_lower, ymax = elapsed_sec_ci95_upper, color = setting),
                  width = 0, linewidth = .65, show.legend = FALSE) +
    geom_point(aes(color = setting, shape = setting), size = 2.8, stroke = .9, show.legend = TRUE) + common_scales() +
    scale_x_log10(breaks = xticks, labels = function(x) format(x, big.mark = ",", scientific = FALSE),
                  expand = expansion(mult = c(.12, .12))) +
    scale_y_log10(breaks = c(100, 200, 500, 1000, 2000),
                  labels = function(x) format(x, big.mark = ",", scientific = FALSE)) +
    coord_cartesian(ylim = c(90, 2300)) +
    labs(x = c("Subjects", "Genes", "cis SNPs per gene")[j],
         y = if (j == 1) paste0(scenario_titles[i], "\nSeconds per repeat") else NULL,
         tag = if (i == 1) letters[j] else NULL) +
    base_theme + legend_guides
}
rt_caption <- paste0("Means and approximate 95% Monte Carlo confidence intervals; both axes are logarithmic. B = ", cfg$B, ".\n",
                     "Subject sweep: 1000 genes, 1000 SNPs/gene; gene sweep: 500 subjects, 1000 SNPs/gene; SNP sweep: 500 subjects, 1000 genes.\n",
                     "Times include simulation, null/mixed scans and background permutations; not end-to-end parallel wall time. Kinship at 200 subjects uses 998 repeats.")
fig3 <- wrap_plots(runtime_panels, ncol = 3, guides = "collect") +
  plot_annotation(caption = rt_caption,
                  theme = base_theme + theme(plot.margin = margin(8, 15, 8, 10)))
fig3 <- fig3 & theme(legend.position = "bottom")

save_figure <- function(p, stem, width, height) {
  cat("Exporting ", stem, "\n", sep = "")
  ggsave(file.path(out, paste0(stem, "_preview.png")), p, device = ragg::agg_png,
         width = width, height = height, units = "in", dpi = 180, bg = "white")
  if (Sys.getenv("PRINT_TIFF") != "yes") return(invisible(NULL))
  ggsave(file.path(out, paste0(stem, ".png")), p, device = ragg::agg_png,
         width = width, height = height, units = "in", dpi = 300, bg = "white")
  ggsave(file.path(out, paste0(stem, ".pdf")), p, device = cairo_pdf,
         width = width, height = height, units = "in", bg = "white")
  ggsave(file.path(out, paste0(stem, "_1000dpi.tiff")), p, device = ragg::agg_tiff,
         width = width, height = height, units = "in", dpi = 1000,
         compression = "lzw", bg = "white")
  invisible(gc())
}
save_figure(fig1, "Figure_1_Power_FDR_calibration", 11.8, 10.0)
save_figure(fig2, "Figure_2_TypeI_tail_calibration", 11.8, 5.1)
save_figure(fig3, "Figure_3_Runtime_scaling", 11.8, 10.0)

bad <- gc_raw[gc_raw$n_invalid > 0, ]
failed <- status[status$status != "success", ]
audit <- c(
  sprintf("Successful repeats: %d / %d", sum(completion$n_success), sum(completion$n_requested)),
  sprintf("Failed repeats: %d; missing repeats: %d", sum(completion$n_failed), sum(completion$n_missing)),
  sprintf("Permutation count B: %d. No B-sensitivity/Jaccard/q-correlation data are available in these files.", cfg$B),
  sprintf("Successful null repeats with invalid SNP p values: %d", nrow(bad)),
  sprintf("Invalid null SNP p values: %.0f; valid null SNP p values: %.0f", sum(gc_raw$n_invalid), sum(gc_raw$n_tests)),
  "Confidence intervals are supplied approximate t intervals across independent repeats, not SNP-level binomial intervals.",
  "Raw confidence intervals are retained, including occasional bounds above 1 for near-ceiling Power.",
  "FDR means refer to mean realized FDP across independent repeats, not a nominal-p BH result.",
  "Configuration order is categorical in Figure 1; points are deliberately not connected across different designs.",
  "Zero-null p values are retained as valid; nonfinite/out-of-range p values were excluded by the original summarizer.",
  "Data and scientific settings were not modified; numerical anomalies remain unresolved.",
  capture.output(print(failed[c("combination", "scenario", "repetition", "error")], row.names = FALSE))
)
writeLines(audit, file.path(out, "Analysis_notes.txt"))
legends <- c(
  "Figure 1 | Independent-repeat performance of LMM eGene under three random-effect structures.",
  "Columns show subject random intercept, kinship and low-rank models. Rows show mean gene-level Power, empirical FDR (mean FDP), and mean genomic-control lambda from all-null SNP tests. Points denote seven configurations indexed in the shared legend. Error bars are approximate 95% Monte Carlo confidence intervals across independent repeats. Dashed lines mark Power=1, FDR=0.05 and lambda=1. All configurations use 1000 successful repeats except the 200-subject kinship setting, which uses 998. That setting also contains invalid null SNP p values; calibration uses valid values only. B=20 internal permutations for gene discovery. Power axes begin at 0.60 to expose between-setting differences; this is not a full 0-1 display.",
  "", "Figure 2 | Null SNP calibration over nominal significance thresholds.",
  "The observed Type I error is divided by the nominal threshold at 0.0001, 0.001, 0.01 and 0.05. Lines distinguish the seven configurations, with independent-repeat means and approximate 95% Monte Carlo confidence intervals. The dashed line denotes ratio=1. Values below/above 1 indicate conservative/inflated rejection rates. Nominal thresholds are on a log scale. Kinship configuration 2 uses 998 successful repeats and excludes invalid p values from calibration. These are not permutation-count sensitivity curves.",
  "", "Figure 3 | Recorded computational scaling of complete independent repeats.",
  "Rows show subject random intercept, kinship and low-rank models. Columns vary subjects (200,500,1000), genes (500,1000,2000), or cis SNPs per gene (500,1000,2000), with the other dimensions fixed at the baseline configuration. Points and bars show mean elapsed seconds and approximate 95% Monte Carlo confidence intervals; gray lines connect matched scaling settings. Both axes are logarithmic. Times include null/mixed data generation, observed scans and B=20 background permutations, not total cluster wall time or native comparator-software runtime. All means use 1000 successful repeats except kinship at 200 subjects (998). In subject RI there are 50 cells per subject. The nine runtime panels share the same vertical scale."
)
writeLines(legends, file.path(out, "Figure_legends_EN.txt"))
stopifnot(identical(source_hash, tools::md5sum(file.path(root, source_names))))
write.csv(data.frame(file = source_names, md5 = unname(source_hash)),
          file.path(out, "Source_file_integrity.csv"), row.names = FALSE)
cat("Complete. Output: ", out, "\n", sep = "")
