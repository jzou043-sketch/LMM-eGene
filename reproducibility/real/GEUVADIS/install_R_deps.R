if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
lib <- path.expand(Sys.getenv("R_LIBS_USER"))
if (nzchar(lib)) {
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  .libPaths(c(lib, .libPaths()))
}
packages <- c("Rcpp", "jsonlite")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
if (!all(vapply(packages, requireNamespace, logical(1), quietly = TRUE))) stop("Dependencies missing")
cat("R packages ready. Run self_test.R to verify the compiler and core interfaces.\n")
