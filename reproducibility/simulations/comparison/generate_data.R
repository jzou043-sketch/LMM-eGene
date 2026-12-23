source("config.R");source("data_io.R")
generate_dataset <- function(row,directory) {
  stopifnot(0<row$weak,row$weak<row$medium,row$medium<row$strong,row$strong+row$h2_background<1)
  dir.create(directory,recursive=TRUE,showWarnings=FALSE)
  signature<-list(row=row,code=tools::md5sum(c("config.R","data_io.R","generate_data.R","genetics_msprime.py")))
  cfg<-file.path(directory,"generation_config.rds")
  if(file.exists(cfg)&&!identical(readRDS(cfg),signature))stop("Generation configuration changed; use a new OUTDIR")
  if(file.exists(file.path(directory,"SUCCESS")))return(invisible(directory))
  if(!dir.create(file.path(directory,".lock"),showWarnings=FALSE))stop("Generation directory locked")
  on.exit(unlink(file.path(directory,".lock"),recursive=TRUE),add=TRUE)
  atomic_rds(signature,cfg)
  t0<-clock_seconds();genetic_dir<-file.path(directory,"genetics")
  bg_count<-if(row$scenario=="kinship")row$p_random else 1024L
  checked_system(Sys.getenv("PYTHON_BIN","python3"),c("genetics_msprime.py","--scenario",row$scenario,
    "--subjects",row$n_subjects,"--genes",row$n_genes,"--target-snps",row$target_snps_per_gene,
    "--background",bg_count,"--seed",row$seed,"--out",genetic_dir))
  tgen<-clock_seconds();meta<-jsonlite::read_json(file.path(genetic_dir,"genetics.json"),simplifyVector=TRUE)
  m<-row$n_subjects;no<-row$n_observations;ng<-row$n_genes
  # The largest panel exceeds 2^31 genotypes. Read causal columns only.
  stopifnot(meta$mendelian_errors==0,file.size(file.path(genetic_dir,"G.bin"))==4*as.double(m)*meta$n_snps)
  dimsG<-as.integer(c(m,meta$n_snps))
  bg<-read_binary_matrix(file.path(genetic_dir,"background.bin"),m,bg_count,TRUE)
  markers<-read.delim(file.path(genetic_dir,"markers.tsv"));genes<-read.delim(file.path(genetic_dir,"genes.tsv"))
  ranges<-read.delim(file.path(genetic_dir,"cis_ranges.tsv"),header=FALSE)
  stopifnot(nrow(ranges)==ng,nrow(genes)==ng,nrow(markers)==meta$n_snps)
  cis<-Map(seq.int,ranges[[1]],ranges[[2]])
  for(ch in unique(genes$chr)){
    ids<-which(genes$chr==ch);ix<-which(markers$chr==ch)
    pos<-markers$pos[ix];center<-genes$tss[ids]
    stopifnot(!is.unsorted(pos),all(diff(ix)==1L),
      all(ranges[ids,1]==ix[1]+findInterval(center-1000001L,pos)),
      all(ranges[ids,2]==ix[1]-1L+findInterval(center+1000000L,pos)))
  }
  names(cis)<-genes$gene_id
  set.seed(row$seed+1L);M<-scale(bg)
  if(any(!is.finite(M)))stop("Monomorphic background variant; no silent replacement")
  pc<-svd(M[,seq_len(min(512L,ncol(M))),drop=FALSE],nu=5L,nv=0L)$u[,1:5,drop=FALSE]
  ped<-read.delim(file.path(genetic_dir,"pedigree.tsv"));sex<-rbinom(m,1,.5);age<-runif(m,20,75)
  child<-which(ped$father>0);if(length(child)) {
    sex[unique(ped$father[child])]<-1;sex[unique(ped$mother[child])]<-0
    parents<-unique(c(ped$father[child],ped$mother[child]))
    age[parents]<-runif(length(parents),44,49)
    gp<-unique(c(ped$father[intersect(parents,child)],ped$mother[intersect(parents,child)]))
    age[gp]<-runif(length(gp),70,78)
    age[setdiff(child,parents)]<-runif(length(setdiff(child,parents)),18,23)
  }
  Xd<-cbind(Intercept=1,age=as.numeric(scale(age)),sex=sex,batch=rbinom(m,1,.5),scale(pc))
  colnames(Xd)<-c("Intercept","age","sex","batch",paste0("PC",1:5))
  counts<-rep(1L,m);coverage_group<-rep("individual",m)
  if(row$scenario=="subject_ri"){
    coverage_group<-sample(rep(c("low","medium","high"),c(200,200,100)))
    for(level in c("low","medium","high")){
      h<-which(coverage_group==level)
      total<-as.integer(no*c(low=.02,medium=.28,high=.70)[level])
      counts[h]<-if(total==length(h))1L else 1L+as.vector(rmultinom(1,total-length(h),rep(1,length(h))))
    }
  }
  stopifnot(sum(counts)==no)
  subject<-rep(seq_len(m),counts);X<-Xd[subject,,drop=FALSE]
  if(row$scenario=="subject_ri")X<-cbind(X,tech1=rnorm(no),tech2=rnorm(no),tech3=rnorm(no),tech4=rnorm(no))
  if(qr(X)$rank!=ncol(X))stop("Rank-deficient fixed effects")
  K<-U<-eig<-L<-NULL;covtime<-0
  if(row$scenario=="kinship") {
    tk<-clock_seconds();K<-tcrossprod(M)/ncol(M);K<-K/mean(diag(K));K<-(K+t(K))/2
    eig<-eigen(K,symmetric=TRUE);L<-sweep(eig$vectors,2,sqrt(pmax(eig$values,0)),"*")
    write_binary_matrix(K,file.path(directory,"K.bin"))
    covtime<-clock_seconds()-tk
  }else if(row$scenario=="lowrank") {
    U<-scale(matrix(rnorm(no*row$rank),no,row$rank))/sqrt(row$rank)
    U<-U/sqrt(mean(rowSums(U^2)));write_binary_matrix(U,file.path(directory,"U.bin"))
  }
  rm(bg,M,pc);gc(FALSE)
  write_binary_matrix(X,file.path(directory,"X.bin"))
  if(!file.exists(file.path(directory,"G.bin")) && !file.link(file.path(genetic_dir,"G.bin"),file.path(directory,"G.bin")) &&
     !file.copy(file.path(genetic_dir,"G.bin"),file.path(directory,"G.bin"),overwrite=TRUE))stop("Cannot stage G")
  stopifnot(file.size(file.path(directory,"G.bin"))==4*as.double(m)*meta$n_snps)
  genotype<-list(data_dir=directory,dims=list(G=dimsG),markers=markers)
  causal<-matrix(0L,m,ng)
  pz<-switch(row$scenario,subject_ri=m,kinship=bg_count,lowrank=row$rank)
  truth<-data.frame(gene_id=genes$gene_id,egene=FALSE,signal_group="null",causal_global=0L,causal_local=NA_integer_,
    beta=0,genotype_mean=0,h2_cis=0,signal_variance_after_X=0,
    sigma_re2_mixed=row$h2_background,sigma_e2_mixed=1-row$h2_background)
  true_ids<-sample.int(ng,round(row$true_fraction*ng));qrx<-qr(X)
  group_index<-rep(1:3,length.out=length(true_ids))
  for(k in seq_along(true_ids)) {
    j<-true_ids[k];local<-sample.int(length(cis[[j]]),1L);global<-cis[[j]][local]
    causal[,j]<-read_genotype_columns(genotype,global)[,1L]
    z<-causal[subject,j];mean_g<-mean(z);v<-var(qr.resid(qrx,z))
    if(!is.finite(v)||v<=1e-12)stop("Unidentifiable causal SNP; no seed or SNP reselection")
    hc<-c(row$weak,row$medium,row$strong)[group_index[k]]
    truth[j,c("egene","signal_group","causal_global","causal_local","beta","genotype_mean","h2_cis","signal_variance_after_X","sigma_e2_mixed")]<-
      list(TRUE,c("weak","medium","strong")[group_index[k]],global,local,sample(c(-1,1),1L)*sqrt(hc/v),mean_g,hc,hc,1-row$h2_background-hc)
  }
  cm<-file(file.path(directory,"Y_mixed.bin"),"wb")
  on.exit({try(close(cm),silent=TRUE)},add=TRUE)
  realized<-vector("list",ng);fixed_coefficients<-matrix(NA_real_,ncol(X),ng,
    dimnames=list(colnames(X),genes$gene_id))
  for(j in seq_len(ng)) {
    fixed_b<-runif(ncol(X),.1,.3)*sample(c(-1,1),ncol(X),TRUE);fixed_coefficients[,j]<-fixed_b
    fixed<-as.numeric(X%*%fixed_b)
    u<-switch(row$scenario,subject_ri=rnorm(m)[subject],kinship=as.numeric(L%*%rnorm(m)),lowrank=as.numeric(U%*%rnorm(ncol(U))))
    e<-rnorm(no);hb<-row$h2_background;hc<-truth$h2_cis[j]
    signal<-if(truth$egene[j])truth$beta[j]*(causal[subject,j]-truth$genotype_mean[j])else rep(0,no)
    writeBin(fixed+signal+sqrt(hb)*u+sqrt(1-hb-hc)*e,cm,size=8L,endian="little")
    realized[[j]]<-data.frame(gene_id=genes$gene_id[j],signal_var=var(qr.resid(qrx,signal)),
      random_var=var(qr.resid(qrx,sqrt(hb)*u)),residual_var=var(qr.resid(qrx,sqrt(1-hb-hc)*e)))
    if(j%%100L==0L)cat(format(Sys.time()),"Generated gene",j,"/",ng,"\n")
  }
  close(cm)
  diagtab<-data.frame(scenario=row$scenario,n_observations=no,n_genotype_samples=m,p_random=pz,
    numerical_rank=if(row$scenario=="kinship")sum(eig$values>max(eig$values)*1e-10)else pz,
    actual_cis_min=min(lengths(cis)),actual_cis_median=median(lengths(cis)),actual_cis_max=max(lengths(cis)),
    cis_p10=unname(quantile(lengths(cis),.10)),cis_p90=unname(quantile(lengths(cis),.90)),
    tested_snp_catalog=meta$n_snps,snp_gene_pairs=sum(lengths(cis)))
  dat<-list(scenario=row$scenario,seed=row$seed,counts=counts,subject=subject,cis=cis,genes=genes,markers=markers,
    truth=truth,x_names=colnames(X),dims=list(G=dimsG,X=dim(X),K=dim(K),U=dim(U),Y_mixed=c(no,ng)),
    settings=as.list(row),fixed_coefficients=fixed_coefficients,
    sample_metadata=data.frame(ped,age_years=age,sex=sex,cells=counts,coverage_group=coverage_group),
    design_diagnostics=diagtab,original_core_md5=unname(tools::md5sum("user_original_core.R")))
  atomic_rds(dat,file.path(directory,"metadata.rds"))
  for(name in c("truth","genes","markers","sample_metadata"))write.table(dat[[name]],file.path(directory,paste0(name,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
  write.csv(diagtab,file.path(directory,"random_design_diagnostics.csv"),row.names=FALSE)
  write.csv(do.call(rbind,realized),file.path(directory,"realized_variances.csv"),row.names=FALSE)
  write.csv(data.frame(stage=c("genetics","expression_covariance_io","covariance_setup_nested","total_generation"),
    elapsed_sec=c(tgen-t0,clock_seconds()-tgen,covtime,clock_seconds()-t0)),file.path(directory,"generation_runtime.csv"),row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(directory,"generation_sessionInfo.txt"))
  writeLines("One independent dataset; mixed only; no power screening or seed reselection",file.path(directory,"SUCCESS"))
  invisible(directory)
}
if(sys.nframe()==0L) {
  args<-commandArgs(TRUE);if(length(args)!=1L)stop("Usage: Rscript generate_data.R setting_id")
  row<-get_row(args[1]);generate_dataset(row,file.path(setting_directory(row),"data"))
}
