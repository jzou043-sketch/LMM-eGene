read_real_matrix <- function(directory, name, dims) {
  shape <- as.integer(unlist(dims[[name]]))
  if (length(shape) != 2L) return(NULL)
  path <- file.path(directory, paste0(name, ".bin"))
  stopifnot(file.info(path)$size == prod(as.double(shape)) * 8)
  con <- file(path, "rb"); on.exit(close(con))
  value <- readBin(con, "double", n = prod(as.double(shape)), size = 8L, endian = "little")
  stopifnot(length(value) == prod(as.double(shape)), all(is.finite(value)))
  matrix(value, shape[1], shape[2])
}

load_real_lmm_data <- function(directory, load_expression = FALSE) {
  if (!file.exists(file.path(directory, "CONVERSION_COMPLETE"))) stop("Conversion incomplete")
  meta <- jsonlite::fromJSON(file.path(directory, "manifest.json"), simplifyVector = FALSE)
  if (meta$schema != "lmm-real-v1" || meta$dtype != "float64") stop("Unexpected schema")
  dat <- list(scenario = meta$scenario, data_dir = normalizePath(directory, winslash = "/"),
              dims = meta$dims, notes = meta$notes, truth_available = FALSE)
  for (name in c("G", "X", "K", "U")) dat[[name]] <- read_real_matrix(directory, name, meta$dims)
  dat$genes <- read.delim(file.path(directory, "genes.tsv"), check.names = FALSE)
  dat$markers <- read.delim(file.path(directory, "markers.tsv"), check.names = FALSE)
  dat$samples <- read.delim(file.path(directory, "samples.tsv"), check.names = FALSE, colClasses = "character")
  dat$cis <- lapply(meta$cis, function(v) as.integer(unlist(v)) + 1L)
  dat$subject <- if (!is.null(meta$subject)) as.integer(unlist(meta$subject)) + 1L else NULL
  dat$counts <- if (!is.null(meta$counts)) as.integer(unlist(meta$counts)) else NULL
  colnames(dat$G) <- dat$markers$snp_id
  colnames(dat$X) <- make.names(unlist(meta$x_names), unique = TRUE)
  rownames(dat$X) <- dat$samples$sample_id
  # Existing fast_gene_scan uses dat$truth$gene_id only. No eGene or causal labels are invented.
  dat$truth <- data.frame(gene_id = dat$genes$gene_id)
  if (!is.null(dat$subject)) {
    dat$donors <- read.delim(file.path(directory, "donors.tsv"), colClasses = "character")
    rownames(dat$G) <- dat$donors$sampleid
    stopifnot(length(dat$subject) == nrow(dat$X),
              identical(as.integer(tabulate(dat$subject, nrow(dat$G))), dat$counts),
              identical(dat$donors$sampleid[dat$subject], dat$samples$donor_id))
  } else rownames(dat$G) <- dat$samples$sample_id
  stopifnot(nrow(dat$X) == nrow(dat$samples), qr(dat$X)$rank == ncol(dat$X),
            ncol(dat$G) == nrow(dat$markers), length(dat$cis) == nrow(dat$genes),
            !anyDuplicated(dat$markers$snp_id), !anyDuplicated(dat$genes$gene_id),
            !anyDuplicated(dat$samples$sample_id), all(dat$G >= 0 & dat$G <= 2))
  for (j in seq_along(dat$cis)) {
    k <- dat$cis[[j]]
    stopifnot(length(k) > 0, all(k >= 1L & k <= ncol(dat$G)),
              all(as.character(dat$markers$chr[k]) == as.character(dat$genes$chr[j])),
              all(abs(dat$markers$pos[k] - dat$genes$center[j]) <= 1e6))
  }
  if (!is.null(dat$K)) stopifnot(nrow(dat$K) == nrow(dat$X),
    max(abs(dat$K - t(dat$K))) < 1e-8, min(eigen(dat$K, symmetric=TRUE, only.values=TRUE)$values) > -1e-8)
  if (!is.null(dat$U)) stopifnot(nrow(dat$U) == nrow(dat$X),
    abs(sum(dat$U^2) / nrow(dat$X) - 1) < 1e-7)
  if (load_expression) {
    dat$Y <- read_real_matrix(directory, "Y", meta$dims)
    colnames(dat$Y) <- dat$genes$gene_id; rownames(dat$Y) <- dat$samples$sample_id
  }
  dat
}

read_real_gene <- function(dat, gene) {
  n <- nrow(dat$X)
  con <- file(file.path(dat$data_dir, "Y.bin"), "rb"); on.exit(close(con))
  seek(con, where = as.double(gene - 1L) * n * 8, origin = "start")
  y <- readBin(con, "double", n = n, size = 8L, endian = "little")
  stopifnot(length(y) == n, all(is.finite(y)), var(y) > 0)
  y
}

# For scan_many_genes_lmm / scan_many_genes_lmm_kinship / scan_many_genes_lmm_lowrank:
as_original_lmm_inputs <- function(dat, genes = seq_len(nrow(dat$genes))) {
  list(Y = vapply(genes, function(j) read_real_gene(dat, j), numeric(nrow(dat$X))),
       X = dat$X, G_list = lapply(genes, function(j) dat$G[, dat$cis[[j]], drop=FALSE]),
       subject = dat$subject, K = dat$K, Z_re = dat$U)
}
