env_int <- function(name, default, minimum=1L) {
  x <- suppressWarnings(as.numeric(Sys.getenv(name,as.character(default))))
  if(length(x)!=1L || !is.finite(x) || x!=floor(x) || x<minimum || x>.Machine$integer.max) stop("Invalid ",name)
  as.integer(x)
}
atomic_rds <- function(value,path) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile(".checkpoint-",dirname(path));on.exit(unlink(tmp),add=TRUE)
  saveRDS(value,tmp)
  if(file.exists(path) && !file.remove(path))stop("Cannot replace checkpoint: ",path)
  if(!file.rename(tmp,path))stop("Cannot publish checkpoint: ",path)
}
clock_seconds <- function() unname(proc.time()[3])
checked_system <- function(exe,args,stdout="",stderr="",timeout=0) {
  status<-system2(exe,vapply(as.character(args),shQuote,character(1)),stdout=stdout,stderr=stderr,timeout=timeout)
  if(length(status) && status!=0L)stop("Command failed: ",exe,"; status ",status)
}
make_grid <- function() {
  row<-function(s,n,m,pz,r=50L) data.frame(scenario=s,n_observations=n,n_subjects=m,
    p_random=pz,rank=r,n_genes=6000L,target_snps_per_gene=1000L,h2_background=switch(s,subject_ri=.08,kinship=.45,lowrank=.6),
    weak=switch(s,subject_ri=.003,kinship=.018,lowrank=.0008),
    medium=switch(s,subject_ri=.008,kinship=.04,lowrank=.0025),
    strong=if(s=="lowrank").01 else .025,true_fraction=.10,sweep="main")
  k<-seq(400L,900L,100L)
  l<-seq(1000L,6000L,1000L)
  z<-rbind(row("subject_ri",seq(10000L,60000L,10000L),500L,500L),
    row("kinship",k,k,50000L),row("lowrank",l,l,50L))
  kin<-z$scenario=="kinship"
  z$target_snps_per_gene[kin]<-3500L
  z$strong[kin]<-.075
  z$setting<-seq_len(nrow(z));z$seed<-32141214L+10000L*z$setting
  z$setting_id<-sprintf("%02d_%s_n%d_G%d_cis%d",z$setting,z$scenario,z$n_observations,z$n_genes,z$target_snps_per_gene)
  z
}
get_row <- function(id,profile=Sys.getenv("PROFILE","main")) {
  if(profile!="main")stop("This run is full-scale only")
  z<-make_grid()
  z<-z[z$setting==as.integer(id),,drop=FALSE]
  if(nrow(z)!=1L)stop("Unknown setting: ",id)
  z
}
source_fingerprint <- function() {
  f<-sort(c(list.files(pattern="[.](R|py|sh|sbatch)$"),"vendor/FastQTL-4d03819.tar.gz",
    "vendor/qvalue_2.40.0.tar.gz"))
  if(any(!file.exists(f)))stop("Run from the extracted code directory; a bundled source is missing")
  tools::md5sum(f)
}
setting_directory <- function(row) {
  root<-Sys.getenv("OUTDIR");if(!nzchar(root))stop("Set OUTDIR to a dedicated project/scratch directory")
  file.path(root,row$setting_id)
}
check_core <- function() {
  if(unname(tools::md5sum("user_original_core.R"))!="232a369f23dc5e1af0d0cd500ef8e3d2")stop("Original core changed")
  if(unname(tools::md5sum("lmm_egene_cached_v3.R"))!="ac6651364a182004cd1c85dda5d26c37")stop("Optimized main code changed")
  invisible(TRUE)
}
if(sys.nframe()==0L)write.csv(make_grid(),"simulation_grid.csv",row.names=FALSE)
