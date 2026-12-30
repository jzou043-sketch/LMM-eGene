source("config.R")
audit<-function(i){
  d<-setting_directory(get_row(i))
  if(!file.exists(file.path(d,"SUCCESS")))return(NULL)
  m<-read.csv(file.path(d,"metrics.csv"))
  do.call(rbind,lapply(m$method,function(method) {
    g<-read.csv(file.path(d,method,"genes.csv"))
    a<-m[m$method==method,]
    stopifnot(nrow(g)==a$genes,!anyDuplicated(g$gene_id),all(g$eGene==(g$gene_q<=.05)),
      sum(g$eGene & g$truth)==a$TP,sum(g$eGene & !g$truth)==a$FP)
    pi0<-null_p05<-NA_real_
    if(method!="LMM-eGene"){
      q<-qvalue::qvalue(g$beta_p,lfdr.out=FALSE)
      stopifnot(max(abs(g$gene_q-q$qvalues))<1e-8)
      pi0<-q$pi0
      null_p05<-mean(g$beta_p[!g$truth]<=.05)
    }else{
      bg<-readRDS(file.path(d,method,"global_fdr.rds"))
      stopifnot(nrow(bg$T_perm)==a$genes,all(g$eGene==bg$fdr$significant))
    }
    data.frame(scenario=a$scenario,setting=i,method=method,min_gene_q=min(g$gene_q),
      FastQTL_estimated_pi0=pi0,FastQTL_null_beta_p_le_005=null_p05,true_null_fraction=mean(!g$truth))
  }))
}
ids<-if(Sys.getenv("PROFILE","main")=="test")1:3 else 1:18
z<-do.call(rbind,lapply(ids,audit))
write.csv(z,file.path(Sys.getenv("OUTDIR"),"summary","audit.csv"),row.names=FALSE)
print(z)
