source("config.R")
source("data_io.R")
source("fastqtl.R")
source("lmm_egene_cached_kinfix.R")
data.table::setDTthreads(1L)

run_block <- function(i) {
  prefix<-file.path(folder,sprintf("batch_%04d",i))
  saved<-paste0(prefix,".rds")
  if(file.exists(saved))return(readRDS(saved))
  ids<-jobs[[i]]
  t<-clock_seconds()
  if(method=="LMM-eGene"){
    Y<-vapply(ids,function(j)read_gene_vector(file.path(dat$data_dir,"Y_mixed.bin"),
      nrow(dat$X),j),numeric(nrow(dat$X)))
    colnames(Y)<-dat$genes$gene_id[ids]
    ix<-sort(unique(unlist(dat$cis[ids],use.names=FALSE)))
    G<-read_genotype_columns(dat,ix)
    fit<-lmm_egene(Y,X=dat$X,G=G,cis=lapply(dat$cis[ids],match,table=ix),
      random=dat$scenario,subject=if(dat$scenario=="subject_ri")dat$subject,
      K=dat$K,U=dat$U,eig=dat$eig,B=20L,alpha=.05,return_scans=FALSE,
      permutation_seeds=as.integer(dat$seed+200000L+ids),block_size=env_int("BLOCK_SIZE",4L))
    stopifnot(all(fit$genes$n_cis==lengths(dat$cis[ids])))
    # Never use within-block calls. Recompute q once across all genes.
    z<-list(genes=fit$genes[setdiff(names(fit$genes),c("gene_q","eGene"))],T_perm=fit$T_perm)
  }else if(method=="FastQTL_cell"){
    z<-raw_tile(dat,ids,"mixed",1000L,covfile,prefix,dat$seed+300000L+i)
  }else z<-fast_chr(dat,ids,1000L,prefix,input,dat$seed+300000L+i)
  stopifnot(identical(as.character(z$genes$gene_id),as.character(dat$genes$gene_id[ids])))
  z$elapsed<-clock_seconds()-t
  atomic_rds(z,saved)
  z
}
