write_binary_matrix <- function(x, path, integer = FALSE) {
  con <- file(path, "wb")
  on.exit(close(con))
  for (first in seq.int(1L, ncol(x), by = 64L)) {
    z <- x[, first:min(ncol(x), first + 63L), drop = FALSE]
    writeBin(if (integer) as.integer(z) else as.double(z), con,
             size = if (integer) 4L else 8L, endian = "little")
  }
}
read_binary_matrix <- function(path, nrow, ncol, integer = FALSE) {
  con <- file(path, "rb"); on.exit(close(con))
  x <- readBin(con, if (integer) "integer" else "double", n = as.double(nrow) * ncol,
    size = if (integer) 4L else 8L, endian = "little")
  if (length(x) != as.double(nrow) * ncol) stop("Truncated matrix: ", path)
  matrix(x, nrow, ncol)
}
read_gene_vector <- function(path, nrow, gene) {
  con <- file(path, "rb"); on.exit(close(con))
  seek(con, as.double(gene - 1L) * nrow * 8, origin = "start")
  x <- readBin(con, "double", n = nrow, size = 8L, endian = "little")
  if (length(x) != nrow) stop("Truncated expression")
  x
}
load_lmm_dataset <- function(outdir, load_expression = FALSE, load_genotype = TRUE) {
  dat <- readRDS(file.path(outdir, "metadata.rds"))
  dat$data_dir <- normalizePath(outdir, winslash = "/")
  for (name in c("G", "X", "K", "U")) if (!is.null(dat$dims[[name]]) && (name != "G" || load_genotype))
    dat[[name]] <- read_binary_matrix(file.path(outdir, paste0(name, ".bin")),
      dat$dims[[name]][1], dat$dims[[name]][2], name == "G")
  if (load_genotype) colnames(dat$G) <- dat$markers$snp_id
  colnames(dat$X) <- dat$x_names
  if (load_expression) for (name in "Y_mixed")
    dat[[name]] <- read_binary_matrix(file.path(outdir, paste0(name, ".bin")), dat$dims[[name]][1], dat$dims[[name]][2])
  dat
}

read_genotype_columns <- function(dat,index) {
  if(!length(index)||anyDuplicated(index)||any(index<1|index>dat$dims$G[2]))stop("Invalid genotype column request")
  n<-dat$dims$G[1];ans<-matrix(0L,n,length(index))
  con<-file(file.path(dat$data_dir,"G.bin"),"rb");on.exit(close(con))
  blocks<-split(seq_along(index),cumsum(c(TRUE,diff(index)!=1L)))
  for(b in blocks) {
    seek(con,as.double(index[b[1]]-1L)*n*4,origin="start")
    v<-readBin(con,"integer",n=as.double(n)*length(b),size=4,endian="little")
    if(length(v)!=as.double(n)*length(b))stop("Truncated genotype catalog")
    ans[,b]<-matrix(v,n,length(b))
  }
  colnames(ans)<-dat$markers$snp_id[index];ans
}
