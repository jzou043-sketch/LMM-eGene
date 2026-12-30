source("data_io.R")
source("lmm_egene_cached_kinfix.R")
lmm_egene_initialize(cache_dir=Sys.getenv("CPP_CACHE",file.path(tempdir(),"validation")))
print(lmm_egene_info())
check_case <- function(K,X,y,G,lambda,seed,label){
  n<-nrow(X);p<-ncol(X)
  set.seed(seed)
  orders<-replicate(20L,sample.int(n))
  fit<-lmm_egene(matrix(y,n,1L),X,G_list=list(G),random="kinship",K=K,
    lambda=lambda,B=20L,permutation_seeds=seed,return_scans=TRUE)
  v<-fit$genes$lambda[1L]
  # Independent bordered GLS solve with the same covariance up to scale.
  H<-if(v>1)K+diag(1/v,n) else diag(n)+v*K
  Q<-qr.Q(qr(X))
  P<-solve(rbind(cbind(H,Q),cbind(t(Q),matrix(0,p,p))))[1:n,1:n]
  py<-as.numeric(P%*%y)
  direct<-function(Z)as.numeric(crossprod(Z,py))/sqrt(colSums(Z*(P%*%Z))*sum(y*py))
  r<-direct(G)
  perm<-apply(orders,2L,function(i)max(abs(direct(G[i,,drop=FALSE]))))
  obs<-lmm_egene_scan(y,X,G,random="kinship",K=K,lambda=v)
  err<-max(abs(c(obs$r-r,fit$observed[[1]]$r-r,fit$genes$T_obs-max(abs(r)),fit$T_perm[1,]-perm)))
  cat(label,"lambda",v,"max abs error",err,"tie fallback",obs$observed_tie_fallback,"\n")
  stopifnot(is.finite(err),err<1e-9)
  invisible(v)
}
set.seed(982L)
n<-60L
A<-scale(matrix(rnorm(n*140),n))
K<-tcrossprod(A)/ncol(A)
X<-cbind(1,rnorm(n),rnorm(n))
y<-rnorm(n)
G<-matrix(as.double(rbinom(n*17,2,.35)),n)
for(v in c(0,1,1e6,5e15))check_case(K,X,y,cbind(G,G),v,621L,"duplicate SNPs")
root<-commandArgs(TRUE)
if(length(root)){
  for(id in 7:8){
    j<-if(id==7)752L else 393L
    d<-file.path(list.files(root[1],pattern=sprintf("^%02d_",id),full.names=TRUE),"data")
    a<-load_lmm_dataset(d,load_genotype=FALSE)
    y<-read_gene_vector(file.path(d,"Y_mixed.bin"),nrow(a$X),j)
    G<-read_genotype_columns(a,a$cis[[j]][1:64])
    ratio<-check_case(a$K,a$X,y,G,NULL,a$seed+200000L+j,paste0("gene",j))
    stopifnot(ratio>=1e6)
  }
}
