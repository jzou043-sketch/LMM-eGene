source("generate_data.R")
source("worker.R")
library(parallel)
cpu_snapshot <- function(cl) {
  # All PSOCK workers remain alive. Each also reports CPU of children it waited for.
  workers <- clusterCall(cl, base::proc.time)
  x <- t(vapply(c(list(proc.time()),workers),function(p)as.numeric(p[c(1,2,4,5)]),numeric(4)))
  dimnames(x)<-list(c("controller",paste0("worker",seq_along(cl))),
                    c("user_sec","sys_sec","child_user_sec","child_sys_sec"))
  if(any(!is.finite(x)))stop("Linux process and child CPU counters required")
  x
}
run_method<-function(method,meta,cl,root,row) {
  folder<-file.path(root,method)
  dir.create(folder,showWarnings=FALSE)
  done<-file.path(folder,"metrics.rds")
  if(file.exists(done))return(readRDS(done))
  message(format(Sys.time())," ",method)
  resumed<-file.exists(file.path(folder,"START"))
  writeLines(format(Sys.time()),file.path(folder,"START"))
  gc(FALSE)
  cpu_start<-cpu_snapshot(cl)
  t0<-clock_seconds()
  dat<-meta
  ids<-seq_len(nrow(dat$genes))
  input<-covfile<-NULL
  if(method=="LMM-eGene"){
    if(dat$scenario=="kinship")dat$eig<-eigen(dat$K,symmetric=TRUE)
    jobs<-split(ids,ceiling(ids/env_int("GENE_BATCH_SIZE",50)))
  }else{
    dat$K<-dat$U<-NULL
    chrs<-unique(dat$genes$chr)
    if(method=="FastQTL_cell"){
      jobs<-do.call(c,lapply(chrs,function(h)raw_tiles(dat,h)))
      covfile<-file.path(folder,"cell_covariates.tsv")
      z<-data.frame(id=colnames(dat$X)[-1],t(dat$X[,-1,drop=FALSE]),check.names=FALSE)
      names(z)<-c("id",paste0("C",seq_len(nrow(dat$X))))
      write.table(z,covfile,sep="\t",row.names=FALSE,quote=FALSE)
    }else{
      input<-fast_inputs(dat,folder)
      jobs<-lapply(chrs,function(h)which(dat$genes$chr==h))
    }
  }
  stopifnot(identical(as.integer(unlist(jobs)),ids))
  clusterExport(cl,c("folder","dat","method","jobs","input","covfile"),envir=environment())
  t1<-clock_seconds()
  parts<-parLapplyLB(cl,seq_along(jobs),run_block,chunk.size=1L)
  t2<-clock_seconds()
  g<-do.call(rbind,lapply(parts,"[[","genes"))
  stopifnot(identical(g$gene_id,dat$truth$gene_id),!anyDuplicated(g$gene_id))
  if(method=="LMM-eGene"){
    bg<-do.call(rbind,lapply(parts,"[[","T_perm"))
    stopifnot(identical(rownames(bg),g$gene_id),ncol(bg)==20L)
    res<-lmm_egene_fdr(g$T_obs,bg,.05)
    g$gene_q<-res$qvalue
  }else{
    res<-qvalue::qvalue(g$beta_p,lfdr.out=FALSE)
    g$gene_q<-res$qvalues
  }
  stopifnot(length(g$gene_q)==length(ids),all(is.finite(g$gene_q)),all(g$gene_q>=0))
  sel<-g$eGene<-g$gene_q<=.05
  t3<-clock_seconds()
  cpu<-cpu_snapshot(cl)-cpu_start
  if(any(cpu<0)||sum(cpu)<=0)stop("Invalid CPU counter delta")
  if(!resumed && method!="LMM-eGene" && sum(cpu[-1,3:4])<=0)
    stop("FastQTL child process CPU counter missing")
  if(resumed)cpu[,]<-NA_real_
  write.csv(data.frame(process=rownames(cpu),cpu),file.path(folder,"process_cpu.csv"),row.names=FALSE)
  if(method=="LMM-eGene")atomic_rds(list(T_perm=bg,fdr=res),file.path(folder,"global_fdr.rds"))
  g$truth<-dat$truth$egene
  g$group<-dat$truth$signal_group
  write.csv(g,file.path(folder,"genes.csv"),row.names=FALSE)
  TP<-sum(sel & g$truth);FP<-sum(sel & !g$truth)
  wall<-function(x)if(resumed)NA_real_ else x
  m<-data.frame(setting=row$setting,scenario=row$scenario,N=row$n_subjects,observations=row$n_observations,
    genes=length(ids),true_genes=sum(g$truth),pairs=sum(lengths(dat$cis)),method=method,
    workers=length(cl),B=if(method=="LMM-eGene")20 else 1000,
    discoveries=sum(sel),TP=TP,FP=FP,Power=TP/sum(g$truth),FDP=FP/max(1,sum(sel)),
    weak_power=mean(sel[g$group=="weak"]),medium_power=mean(sel[g$group=="medium"]),strong_power=mean(sel[g$group=="strong"]),
    resumed=resumed,prep_sec=wall(t1-t0),batch_wall_sec=wall(t2-t1),correction_sec=wall(t3-t2),wall_sec=wall(t3-t0),
    sum_batch_sec=sum(vapply(parts,"[[",numeric(1),"elapsed")),seed=row$seed,
    user_cpu_sec=sum(cpu[,c(1,3)]),sys_cpu_sec=sum(cpu[,c(2,4)]),
    child_cpu_sec=sum(cpu[,3:4]),cpu_sec=sum(cpu),
    host=as.character(Sys.info()[["nodename"]]),job_id=Sys.getenv("SLURM_JOB_ID","local"))
  print(m)
  atomic_rds(m,done)
  m
}
main<-function(id) {
  check_core()
  row<-get_row(id);root<-setting_directory(row)
  dir.create(root,showWarnings=FALSE,recursive=TRUE)
  lock<-file.path(root,".running")
  if(!dir.create(lock,showWarnings=FALSE))stop("Setting is locked; verify job status before restarting")
  on.exit(unlink(lock,recursive=TRUE),add=TRUE)
  workers<-env_int("WORKERS",6L)
  raw<-Sys.getenv("INCLUDE_RAW","0")=="1" && row$scenario=="subject_ri"
  signature<-list(row=row,source=source_fingerprint(),workers=workers,raw=raw,
    opts=Sys.getenv(c("BLOCK_SIZE","GENE_BATCH_SIZE","CELL_MAX_VARIANTS","CELL_GENES_PER_TILE","KIN_BLAS")),
    executables=tools::md5sum(vapply(c("fastQTL","bgzip","tabix"),native_bin,character(1))),
    qvalue=as.character(packageVersion("qvalue")))
  cfg<-file.path(root,"run_config.rds")
  if(file.exists(cfg)&&!identical(signature,readRDS(cfg)))stop("Run settings changed; use a fresh OUTDIR")
  atomic_rds(signature,cfg)
  generate_dataset(row,file.path(root,"data"))
  meta<-load_lmm_dataset(file.path(root,"data"),load_genotype=FALSE)
  cache<-Sys.getenv("CPP_CACHE",file.path(root,"cpp_cache"))
  lmm_egene_initialize(cache_dir=cache)
  cl<-makeCluster(workers,outfile=file.path(root,"workers.log"))
  on.exit(stopCluster(cl),add=TRUE)
  for(i in seq_along(cl))clusterCall(cl[i],function(path){
    source("worker.R");lmm_egene_initialize(cache_dir=path);TRUE
  },cache)
  methods<-c("LMM-eGene",if(row$scenario=="subject_ri")"FastQTL_pseudobulk" else "FastQTL")
  if(id%%2L==0L)methods<-rev(methods)
  if(raw)methods<-c(methods,"FastQTL_cell")
  out<-NULL
  for(method in methods) {
    out<-rbind(out,run_method(method,meta,cl,root,row))
    write.csv(out,file.path(root,"metrics.csv"),row.names=FALSE)
  }
  writeLines(capture.output(sessionInfo()),file.path(root,"sessionInfo.txt"))
  writeLines(format(Sys.time()),file.path(root,"SUCCESS"))
}
main(as.integer(commandArgs(TRUE)[1]))
