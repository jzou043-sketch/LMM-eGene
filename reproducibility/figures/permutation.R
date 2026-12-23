d <- read.csv("../results/permutation/summary.csv")
model <- c("subject_ri","kinship","lowrank")
titles <- c("Subject RI","Kinship","Low rank")
metrics <- c("jaccard_vs_ref_mean","q_spearman_vs_ref_mean","FDP_mean")
labs <- c("Jaccard vs B = 1,000","Spearman vs B = 1,000","FDP")
d$key <- with(d,paste(n_subjects,n_genes,q,sep=", "))
configs <- unique(d$key)
stopifnot(length(configs)==7,nrow(d)==210,all(table(d$scenario,d$key,d$B)==1))
colors <- c("#222222","#0072B2","#D55E00","#009E73","#CC79A7","#E69F00","#56B4E9")
pdf("permutation.pdf",width=11,height=9)
par(mfrow=c(3,3),mar=c(3.4,4.5,1.7,.8),oma=c(5,0,0,0),bty="l",mgp=c(2.3,.7,0))
for (j in 1:3) for (i in 1:3) {
  b <- sort(unique(d$B))
  v <- d[[metrics[j]]]
  plot(range(b),range(v,if(j==3) 0 else 1),type="n",log="x",xaxt="n",las=1,
       xlab=if(j==3)"Permutations" else "",ylab=if(i==1)labs[j] else "",main=if(j==1)titles[i] else "")
  axis(1,b,labels=b,cex.axis=.69)
  abline(h=if(j==3).05 else 1,lty=2,col=if(j==3)"red" else "grey60")
  for (k in 1:7) {
    sub <- d$scenario==model[i] & d$key==configs[k]
    lines(d$B[sub],v[sub],type="o",col=colors[k],pch=k,cex=.55,lwd=1.2)
  }
}
par(fig=c(0,1,0,.105),mar=rep(0,4),oma=rep(0,4),new=TRUE)
plot.new()
legend("center",configs,col=colors,pch=1:7,lty=1,ncol=4,title="Subjects, genes, SNPs per gene",bty="n",cex=.9)
dev.off()
