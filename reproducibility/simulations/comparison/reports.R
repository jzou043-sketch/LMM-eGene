source("config.R")
save_csv<-function(d,path)write.csv(d,path,row.names=FALSE,na="")
curve_data<-function(truth,score){
  stopifnot(is.logical(truth),all(is.finite(score)),!anyNA(truth),length(truth)==length(score))
  n1<-sum(truth);n0<-sum(!truth)
  stopifnot(n1>0,n0>0)
  ord<-order(score,decreasing=TRUE)
  s<-score[ord]
  last<-which(!duplicated(s,fromLast=TRUE))
  tp<-c(0,cumsum(truth[ord])[last]);fp<-c(0,last)-tp
  x<-fp/n0;y<-tp/n1
  area<-sum(diff(x)*(head(y,-1)+tail(y,-1))/2)
  auc_rank<-(sum(rank(score,ties.method="average")[truth])-n1*(n1+1)/2)/(n1*n0)
  stopifnot(abs(area-auc_rank)<1e-10)
  list(roc=data.frame(TP=tp,FP=fp,FPR=x,TPR=y),auc=area)
}
draw_curve<-function(m,curves,row){
  cols<-c("#08778A","#C5530C")
  label<-c(subject_ri="Subject RI",kinship="Kinship",lowrank="Low rank")[[row$scenario]]
  heading<-sprintf("%s: %s %s",label,format(row$n_observations,big.mark=","),
                   if(row$scenario=="subject_ri")"cells" else "individuals")
  par(mfrow=c(1,2),mar=c(4,4,2,1),oma=c(.5,0,3,0),mgp=c(2.45,.7,0),las=1,bty="l",family="sans")
  for(xmax in c(1,.02)){
    plot(0,0,type="n",xlim=c(0,xmax),ylim=c(0,1),xaxs="i",yaxs="i",
      xlab="False positive rate",ylab="True positive rate",main=if(xmax==1)"Full ROC" else "FPR up to 2%")
    grid(col="#E2E9EC",lty=1);abline(a=0,b=1,col="gray55",lty=2)
    for(i in seq_len(nrow(m))){
      v<-curves[[m$method[i]]]
      lines(v$FPR,v$TPR,lwd=2,col=cols[i])
      points(m$FP[i]/(row$n_genes-m$true_genes[i]),m$Power[i],pch=21,bg=cols[i],col="white",cex=1.15)
    }
    if(xmax==1)legend("bottomright",legend=sprintf("%s  AUC %.4f",gsub("_"," + ",m$method),m$AUC),
      col=cols,lwd=2,cex=.81,bty="n")
  }
  mtext(heading,side=3,outer=TRUE,line=1,font=2,cex=1.15)
}
report_setting<-function(row,cell=FALSE){
  d<-setting_directory(row)
  stopifnot(file.exists(file.path(d,"SUCCESS")))
  if(cell)stopifnot(row$scenario=="subject_ri")
  out<-file.path(d,if(cell)"report_cell" else "report")
  dir.create(out,showWarnings=FALSE)
  read_gene<-function(method)read.csv(file.path(d,method,"genes.csv"),stringsAsFactors=FALSE)
  m<-read.csv(file.path(d,"metrics.csv"))
  control<-if(row$scenario=="subject_ri")"FastQTL_pseudobulk" else "FastQTL"
  if(cell)control<-"FastQTL_cell"
  stopifnot(all(c("LMM-eGene",control)%in%m$method))
  m<-m[match(c("LMM-eGene",control),m$method),]
  l<-read_gene(m$method[1]);f<-read_gene(control)
  truth<-read.delim(file.path(d,"data","truth.tsv"))
  coords<-read.delim(file.path(d,"data","genes.tsv"))
  obj<-readRDS(file.path(d,"LMM-eGene","global_fdr.rds"))
  y<-truth$egene
  stopifnot(identical(l$gene_id,f$gene_id),identical(l$gene_id,truth$gene_id),
      identical(l$gene_id,coords$gene_id),!anyDuplicated(l$gene_id),all(l$n_cis==f$n_snps),
      nrow(l)==row$n_genes,sum(y)==row$n_genes*.1,all(m$pairs==sum(l$n_cis)),
      identical(l$truth,y),identical(f$truth,y),identical(l$eGene,obj$fdr$significant),
      identical(rownames(obj$T_perm),l$gene_id),ncol(obj$T_perm)==20L,
      all(l$eGene==(l$gene_q<=.05)),all(f$eGene==(f$gene_q<=.05)))
  for(p in list(l$lead_p,f$lead_p,f$beta_p,f$empirical_p))stopifnot(all(is.finite(p)&p>=0&p<=1))
  # Supplementary per-gene statistic only. The original LMM selection uses pooled backgrounds.
  exact<-do.call(rbind,lapply(list.files(file.path(d,"LMM-eGene"),pattern="^batch_[0-9]+[.]rds$",full.names=TRUE),
    function(path)readRDS(path)$genes))
  stopifnot(identical(exact$gene_id,l$gene_id),max(abs(exact$T_obs-l$T_obs))<1e-12)
  l$T_obs<-exact$T_obs
  emp<-(1+rowSums(obj$T_perm>=l$T_obs))/(1+ncol(obj$T_perm))
  gene<-data.frame(setting=row$setting,scenario=row$scenario,coords,n_cis=l$n_cis,truth=y,
    signal_group=l$group,causal_snp=ifelse(y,paste0("snp",truth$causal_global),NA_character_),
    lmm_lead_snp=l$lead_snp,lmm_lead_nominal_p=l$lead_p,lmm_T_obs=l$T_obs,
    lmm_lambda=l$lambda,kinship_boundary=(row$scenario=="kinship" & l$lambda>=1e6),
    lmm_gene_perm_p_diagnostic=emp,lmm_gene_q=l$gene_q,lmm_selected=l$eGene,
    comparator=control,fastqtl_lead_snp=f$lead_snp,fastqtl_lead_nominal_p=f$lead_p,
    fastqtl_gene_perm_p=f$empirical_p,fastqtl_gene_beta_p=f$beta_p,fastqtl_gene_q=f$gene_q,fastqtl_selected=f$eGene)
  stopifnot(all(is.finite(emp)),all(emp>=1/21 & emp<=1))
  save_csv(gene,file.path(out,"paired_genes.csv"))
  curves<-list();fixed<-NULL
  for(i in 1:2){
    g<-if(i==1)l else f
    stopifnot(m$TP[i]==sum(y & g$eGene),m$FP[i]==sum(!y & g$eGene))
    r<-curve_data(y,if(i==1)l$T_obs else -f$beta_p)
    v<-r$roc
    curves[[m$method[i]]]<-v
    m$AUC[i]<-r$auc
    for(k in c(0,1,5,10,20,50,54,100)){
      pt<-v[max(which(v$FP<=k)),]
      fixed<-rbind(fixed,data.frame(setting=row$setting,scenario=row$scenario,N=row$n_observations,
        method=m$method[i],FP_budget=k,actual_FP=pt$FP,TP=pt$TP,Power=pt$TPR,FPR=pt$FPR))
      if(k==5){m$TP_at_5FP[i]<-pt$TP;m$actual_FP_at_5[i]<-pt$FP;m$Power_at_5FP[i]<-pt$TPR}
    }
  }
  save_csv(m,file.path(out,"metrics.csv"))
  save_csv(fixed,file.path(out,"matched_FP.csv"))
  save_csv(do.call(rbind,lapply(names(curves),function(nm)data.frame(method=nm,curves[[nm]]))),
    file.path(out,"ROC_points.csv"))
  pdf(file.path(out,"ROC.pdf"),width=10,height=5,useDingbats=FALSE)
  draw_curve(m,curves,row);dev.off()
  if(capabilities("cairo") && capabilities("png")){
    png(file.path(out,"ROC.png"),width=2800,height=1400,res=280,type="cairo")
    draw_curve(m,curves,row);dev.off()
  }
  for(path in c("data/truth.tsv","data/random_design_diagnostics.csv","data/realized_variances.csv",
    "data/sample_metadata.tsv","LMM-eGene/global_fdr.rds","sessionInfo.txt"))
    stopifnot(file.copy(file.path(d,path),out,overwrite=TRUE))
  writeLines("Validated",file.path(out,"REPORT_OK"))
}
if(sys.nframe()==0L){
  row<-get_row(as.integer(commandArgs(TRUE)[1]))
  report_setting(row)
  if(row$scenario=="subject_ri" && Sys.getenv("INCLUDE_RAW")=="1")report_setting(row,TRUE)
}
