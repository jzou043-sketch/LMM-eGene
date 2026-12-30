# Summary reanalysis, not the original manuscript layout.
root <- "../results/real"
datasets <- c("OneK1K_CD4_NC","RatGTEx_liver","GEUVADIS")
labels <- c("OneK1K","RatGTEx","GEUVADIS")
enr <- read.csv(file.path(root,"enrichment_comparison.csv"))
cols <- c("#007687","#D75B1D")
pdf("real_data_panels.pdf",width=12,height=8)
summaries <- list()
for (i in seq_along(datasets)) {
  id <- datasets[i]
  a <- read.csv(file.path(root,"LMM-eGene",paste0(id,"_gene_results.csv")))
  b <- read.csv(file.path(root,"FastQTL",paste0(id,"_FastQTL_gene_results.csv")))
  stopifnot(!anyDuplicated(a$gene_id),!anyDuplicated(b$gene_id),setequal(a$gene_id,b$gene_id))
  b <- b[match(a$gene_id,b$gene_id),]
  x <- a$significant_original
  y <- b$fastqtl_eGene
  stopifnot(!anyNA(x),!anyNA(y),all(x==(a$qvalue_original<=.05)),all(y==(b$fastqtl_gene_q<=.05)))
  summaries[[i]] <- data.frame(dataset=labels[i],tested=nrow(a),LMM=sum(x),FastQTL=sum(y),
    LMM_only=sum(x & !y),both=sum(x & y),FastQTL_only=sum(y & !x),neither=sum(!x & !y))
  par(mfrow=c(2,2),mar=c(4.3,4.5,2.2,1),oma=c(1,1,2,1),las=1,bty="l")
  chr <- factor(a$chromosome,levels=sort(unique(a$chromosome)))
  bars <- table(factor(x,levels=c(FALSE,TRUE)),chr)
  barplot(bars,col=c("#CCD7DE",cols[1]),border=NA,xlab="Chromosome",ylab="Genes",main="LMM-eGene discoveries")
  ord <- order(chr)
  plot(-log10(pmax(a$lead_p[ord],.Machine$double.xmin)),pch=16,cex=.32,
       col=c("#135F96","#4A9DC4")[1+as.integer(chr[ord])%%2],
       xlab="Genes grouped by chromosome",ylab=expression(-log[10](italic(P)[lead])),main="Nominal lead SNPs")
  comp <- if(i==1) "FastQTL (donor means)" else "FastQTL"
  plot(-log10(pmax(b$fastqtl_gene_q,1e-8)),-log10(pmax(a$qvalue_original,1e-8)),
       col=c("#CDD1D5",cols,"#405A73")[1+x+2*y],pch=16,cex=.35,
       xlab=paste(comp,"-log10(q)"),ylab="LMM-eGene -log10(q)",main="Gene q values (display floor: 1e-8)")
  abline(h=-log10(.05),v=-log10(.05),lty=2)
  barplot(as.numeric(summaries[[i]][1,c("LMM_only","both","FastQTL_only")]),col=c(cols[1],"#405A73",cols[2]),
          names.arg=c("LMM only","Both","FastQTL only"),border=NA,ylab="Genes",main="Discovery overlap")
  mtext(labels[i],outer=TRUE,font=2)
}
dev.off()
out <- do.call(rbind,summaries)
write.csv(out,"real_gene_counts.csv",row.names=FALSE)
print(out)
