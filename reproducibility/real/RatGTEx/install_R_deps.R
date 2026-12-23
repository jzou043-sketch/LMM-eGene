mirror <- Sys.getenv("CRAN_MIRROR", "https://mirrors.tuna.tsinghua.edu.cn/CRAN")
packages <- c("Rcpp", "jsonlite")
for (p in packages) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = mirror)
  if (!requireNamespace(p, quietly = TRUE)) stop("Could not install ", p)
}
stopifnot(identical(unname(tools::md5sum("lmm_egene_subject_ri_rcpp.R")),
                    "232a369f23dc5e1af0d0cd500ef8e3d2"))
