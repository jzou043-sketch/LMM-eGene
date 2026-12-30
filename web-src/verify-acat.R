# Reference runs on CSV inputs written from the browser examples.
args <- commandArgs(trailingOnly=TRUE)
source(if(file.exists("site/LMM_eGene.R")) "site/LMM_eGene.R" else "../LMM_eGene.R")
options(digits=17)
for (model in c("subject_ri","kinship","lowrank")) {
  root <- file.path(args[1],model)
  read <- function(k) read.csv(file.path(root,paste0(k,".csv")),check.names=FALSE)
  matrix_input <- function(k) {
    a <- read(k)
    b <- as.matrix(a[,-1,drop=FALSE])
    rownames(b) <- a[[1]]
    b
  }
  Y <- matrix_input("expression")
  G <- matrix_input("genotypes")
  X <- cbind(1,matrix_input("covariates"))
  map <- read("cis")
  cis <- split(map$snp_id,map$gene_id)
  structure <- matrix_input("structure")
  fit <- lmm_egene_acat(Y,G,cis,X,random=model,
    subject=if(model=="subject_ri") structure[,1],
    K=if(model=="kinship") structure,
    U=if(model=="lowrank") structure,alpha=0.05)
  write.csv(fit$genes,file.path(root,"reference.csv"),row.names=FALSE)
}
