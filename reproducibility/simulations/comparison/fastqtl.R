native_bin <- function(name) {
  root<-Sys.getenv("FASTQTL_BIN_DIR",file.path(getwd(),"bin"))
  file<-file.path(root,paste0(name,if(.Platform$OS.type=="windows")".exe"else""))
  if(!file.exists(file))stop("Missing official executable: ",file)
  normalizePath(file,winslash="/")
}
independent_columns <- function(X) {
  keep<-1L
  for(k in seq.int(2L,ncol(X)))if(qr(X[,c(keep,k),drop=FALSE])$rank>length(keep))keep<-c(keep,k)
  list(X=X[,keep,drop=FALSE],dropped=setdiff(colnames(X),colnames(X)[keep]))
}
fast_inputs <- function(dat,out) {
  input<-file.path(out,"native_input");dir.create(input,showWarnings=FALSE)
  ready<-file.path(input,"INPUT_SUCCESS.rds")
  if(file.exists(ready))return(readRDS(ready))
  started<-clock_seconds();samples<-paste0("S",seq_len(dat$dims$G[1]))
  vcf<-file.path(input,"genotypes.vcf")
  checked_system(Sys.getenv("PYTHON_BIN","python3"),c("export_vcf.py","--data",dat$data_dir,
    "--out",vcf,"--subjects",dat$dims$G[1]),stdout=file.path(input,"vcf_export.log"),stderr=file.path(input,"vcf_export.err"))
  checked_system(native_bin("bgzip"),c("-c",vcf),stdout=paste0(vcf,".gz"))
  checked_system(native_bin("tabix"),c("-f","-p","vcf",paste0(vcf,".gz")))
  # Keep the original exported VCF for provenance; no automatic file deletion.
  XX<-if(dat$scenario=="subject_ri")rowsum(dat$X,dat$subject,reorder=FALSE)/dat$counts else dat$X
  independent<-independent_columns(XX);XX<-independent$X
  writeLines(independent$dropped,file.path(input,"dropped_redundant_aggregated_covariates.txt"))
  cov<-file.path(input,"covariates.txt")
  z<-data.frame(id=colnames(XX)[-1],t(XX[,-1,drop=FALSE]),check.names=FALSE)
  names(z)<-c("id",samples);write.table(z,cov,sep="\t",quote=FALSE,row.names=FALSE)
  for(mode in "mixed") {
    bed<-file.path(input,paste0(mode,".bed"));con<-file(bed,"wt");open<-TRUE
    on.exit(if(open)close(con),add=TRUE)
    writeLines(paste(c("#chr","start","end","gene_id",samples),collapse="\t"),con)
    for(j in seq_len(nrow(dat$genes))) {
      y<-read_gene_vector(file.path(dat$data_dir,paste0("Y_",mode,".bin")),nrow(dat$X),j)
      if(dat$scenario=="subject_ri")y<-as.numeric(rowsum(y,dat$subject,reorder=FALSE))/dat$counts
      writeLines(paste(c(dat$genes$chr[j],dat$genes$tss[j]-1L,dat$genes$tss[j],dat$genes$gene_id[j],
        format(y,digits=17,scientific=TRUE,trim=TRUE)),collapse="\t"),con)
    }
    close(con);open<-FALSE
    checked_system(native_bin("bgzip"),c("-c",bed),stdout=paste0(bed,".gz"))
    checked_system(native_bin("tabix"),c("-f","-p","bed",paste0(bed,".gz")))
  }
  result<-list(input=normalizePath(input,winslash="/"),n_samples=nrow(XX),n_covariates_including_intercept=ncol(XX),
    df=nrow(XX)-qr(XX)$rank-1L,input_prepare_seconds=clock_seconds()-started,
    interpretation=if(dat$scenario=="subject_ri")"mean normalized expression and mean covariates per donor; no cell-level independent-sample expansion"else"individual-level ordinary linear model; no K/U adjustment")
  atomic_rds(result,ready);result
}
raw_tiles<-function(dat,chr) {
  ids<-which(dat$genes$chr==chr)
  limit<-env_int("CELL_MAX_VARIANTS",12000L);max_genes<-env_int("CELL_GENES_PER_TILE",12L)
  plan<-list();batch<-index<-integer()
  for(j in ids) {
    candidate<-union(index,dat$cis[[j]])
    if(length(batch)&&(length(candidate)>limit||length(batch)>=max_genes)) {
      plan[[length(plan)+1L]]<-batch;batch<-index<-integer()
    }
    batch<-c(batch,j);index<-union(index,dat$cis[[j]])
  }
  if(length(batch))plan[[length(plan)+1L]]<-batch
  plan
}

raw_tile<-function(dat,ids,mode,B,cov,prefix,seed) {
  scratch<-Sys.getenv("FASTQTL_TMPDIR",Sys.getenv("SLURM_TMPDIR",tempdir()))
  dir.create(scratch,recursive=TRUE,showWarnings=FALSE)
  tmp<-tempfile("lmm-raw-cell-",tmpdir=scratch);stopifnot(dir.create(tmp))
  on.exit(unlink(tmp,recursive=TRUE),add=TRUE)
  sel<-sort(unique(unlist(dat$cis[ids],use.names=FALSE)))
  t<-clock_seconds()
  write.table(data.frame(column=sel,dat$markers[sel,c("chr","pos","snp_id")]),file.path(tmp,"markers.tsv"),
    sep="\t",row.names=FALSE,quote=FALSE)
  write.table(data.frame(column=ids,dat$genes[ids,c("gene_id","chr","tss")]),file.path(tmp,"genes.tsv"),
    sep="\t",row.names=FALSE,quote=FALSE)
  plan<-list(data=dat$data_dir,out=normalizePath(tmp,winslash="/"),mode=mode,subject=as.integer(dat$subject),
    n_obs=nrow(dat$X),n_donors=dat$dims$G[1L],n_snps=dat$dims$G[2L],n_genes=nrow(dat$genes))
  jsonlite::write_json(plan,file.path(tmp,"plan.json"),auto_unbox=TRUE)
  checked_system(Sys.getenv("PYTHON_BIN","python3"),c("export_cell_tile.py",file.path(tmp,"plan.json"),
    native_bin("bgzip"),native_bin("tabix")),stdout=paste0(prefix,".prep.log"),stderr=paste0(prefix,".prep.err"))
  prepare<-clock_seconds()-t
  common<-c("--vcf",file.path(tmp,"genotypes.vcf.gz"),"--bed",file.path(tmp,"expression.bed.gz"),
    "--cov",cov,"--window",1000000,"--region",dat$genes$chr[ids[1L]],"--seed",seed)
  perm<-file.path(tmp,"permutation.txt");t<-clock_seconds()
  checked_system(native_bin("fastQTL"),c(common,"--permute",B,"--out",perm,"--log",paste0(prefix,".native.log")),
    stdout=paste0(prefix,".stdout"),stderr=paste0(prefix,".stderr"))
  permsec<-clock_seconds()-t;t<-clock_seconds()
  z<-data.table::fread(perm,header=FALSE,data.table=FALSE)
  if(ncol(z)!=11L||nrow(z)!=length(ids)||anyDuplicated(z[[1L]]))stop("Unexpected raw-cell FastQTL output schema")
  names(z)<-c("gene_id","n_snps","beta_shape1","beta_shape2","effective_df","lead_snp","distance","lead_p","slope","empirical_p","beta_p")
  z<-z[match(dat$genes$gene_id[ids],z$gene_id),,drop=FALSE]
  if(anyNA(z$gene_id)||any(z$n_snps!=lengths(dat$cis)[ids])||any(!is.finite(z$beta_p)|z$beta_p<0|z$beta_p>1))
    stop("Raw-cell FastQTL disagrees with the shared cis catalog")
  parse<-clock_seconds()-t
  list(genes=z,prep=prepare)
}
fast_chr<-function(dat,ids,B,prefix,input,seed) {
  chr<-dat$genes$chr[ids[1]]
  common<-c("--vcf",file.path(input$input,"genotypes.vcf.gz"),"--bed",file.path(input$input,"mixed.bed.gz"),
     "--cov",file.path(input$input,"covariates.txt"),"--window",1000000,"--region",chr,"--seed",seed)
  perm<-paste0(prefix,".permutations.txt")
  checked_system(native_bin("fastQTL"),c(common,"--permute",B,"--out",perm,"--log",paste0(prefix,".perm.log")),
    stdout=paste0(prefix,".stdout"),stderr=paste0(prefix,".stderr"))
  z<-data.table::fread(perm,header=FALSE,data.table=FALSE)
  if(ncol(z)!=11L||nrow(z)!=length(ids)||anyDuplicated(z[[1L]]))stop("Unexpected FastQTL schema")
  names(z)<-c("gene_id","n_snps","beta_shape1","beta_shape2","effective_df","lead_snp","distance","lead_p","slope","empirical_p","beta_p")
  z<-z[match(dat$genes$gene_id[ids],z$gene_id),,drop=FALSE]
  if(anyNA(z$gene_id)||any(z$n_snps!=lengths(dat$cis)[ids])||any(!is.finite(z$beta_p)|z$beta_p<0|z$beta_p>1))stop("FastQTL coverage mismatch")
  list(genes=z,prep=0)
}
