# Run from the reproducibility directory. Only the three small synthetic examples are read.
options(digits=16)
source("R/LMM-eGene.R", encoding="UTF-8")
dir.create("output", showWarnings=FALSE)
invisible(lmm_egene_initialize(cache_dir=file.path(tempdir(),"egene-example")))
run_example <- function(model) {
  folder <- file.path("examples",model)
  load_csv <- function(name,...) read.csv(file.path(folder,paste0(name,".csv")),
    check.names=FALSE,stringsAsFactors=FALSE,...)
  matrix_csv <- function(name) as.matrix(load_csv(name,row.names=1))
  Y <- matrix_csv("expression")
  G <- matrix_csv("genotypes")
  X <- cbind(Intercept=1,matrix_csv("covariates"))
  Z <- matrix_csv("structure")
  stopifnot(identical(rownames(Y),rownames(X)),identical(rownames(Y),rownames(Z)))
  if(model=="subject_ri") stopifnot(identical(unique(Z[,1]),rownames(G)))
  else stopifnot(identical(rownames(Y),rownames(G)))
  if(model=="kinship") stopifnot(identical(colnames(Z),rownames(Z)))
  design <- switch(model,subject_ri=list(subject=Z[,1]),kinship=list(K=Z),lowrank=list(U=Z))
  map <- load_csv("cis")
  cis <- split(map$snp_id,factor(map$gene_id,levels=colnames(Y)))
  B <- 20L
  # Replay the exact web permutation indices, not simply the same random seed.
  O <- as.matrix(load_csv("orders",header=FALSE))
  stopifnot(nrow(O)==ncol(Y)*B,ncol(O)==nrow(G))
  orders <- lapply(seq_len(ncol(Y)),function(j)t(O[(j-1L)*B+seq_len(B),,drop=FALSE]))
  result <- do.call(lmm_egene,c(list(random=model,Y=Y,X=X,G=G,cis=cis,
    B=B,alpha=0.05,seed=42L,permutation_orders=orders),design))
  genes <- result$genes
  ref <- load_csv("web")
  stopifnot(identical(ref$gene_id,genes$gene_id),all(genes$lead_snp==ref$lead_snp),
    all(genes$eGene==as.logical(ref$eGene)),max(abs(genes$gene_q-ref$gene_q_raw))<1e-8,
    max(abs(genes$lead_p-ref$lead_p))<1e-6,
    max(abs(genes$lambda-ref$lambda)/pmax(1,abs(genes$lambda)))<1e-6)
  write.csv(genes,file.path("output",paste0(model,"_genes.csv")),row.names=FALSE)
  cat(model,":",sum(genes$eGene),"eGenes out of",nrow(genes),"genes; web calls match.\n")
}
invisible(lapply(c("subject_ri","kinship","lowrank"),run_example))
