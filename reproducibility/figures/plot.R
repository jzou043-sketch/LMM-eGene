# Run in this directory with Rscript plot.R; the source directory can be passed as argument 1.
library(ragg)
args <- commandArgs(TRUE)
base <- if(length(args)) args[1] else "../results/comparison"
d <- read.csv(file.path(base,"summary","paired_genes.csv"))
m <- read.csv(file.path(base,"timing","all_times.csv"))
sc <- c("subject_ri","kinship","lowrank")
headings <- c("Subject RI","Kinship","Low rank")
stopifnot(nrow(d)==108000,all(table(d$setting)==6000),!anyDuplicated(d[c("setting","gene_id")]),
          nrow(m)==36,all(m$workers==4),!any(m$resumed),all(is.finite(m$wall_sec)),
          all(abs(m$prep_sec+m$batch_wall_sec+m$correction_sec-m$wall_sec)<.001))
m <- m[order(m$setting,m$method!="LMM-eGene"),]
stopifnot(all(m$B==rep(c(20,1000),18)))
m$minutes <- m$wall_sec/60
stopifnot(all(abs(m$minutes-m$wall_min)<1e-8), !anyDuplicated(m[c("setting","method")]),
          all(m$observations==rep(c((1:6)*10000,seq(400,900,100),(1:6)*1000),each=2)))
write.csv(m[c("setting","scenario","observations","method","wall_sec","minutes")],"Panel_b_wall.csv",row.names=FALSE)
groups <- c("weak","medium","strong")
counts <- matrix(0,36,3,dimnames=list(NULL,groups))
curves <- vector("list",36)
for(i in 1:36){
  a <- m[i,]
  g <- d[d$setting==a$setting,]
  lmm <- a$method=="LMM-eGene"
  h <- g$truth
  stopifnot(sum(h)==600,all(g$scenario==a$scenario),lmm || all(g$comparator==a$method))
  score <- if(lmm)g$lmm_T_obs else -g$fastqtl_gene_beta_p
  ord <- order(score,decreasing=TRUE)
  ends <- which(!duplicated(score[ord],fromLast=TRUE))
  tp <- c(0,cumsum(h[ord])[ends])
  fp <- c(0,ends)-tp
  x <- fp/5400
  y <- tp/600
  area <- sum(diff(x)*(head(y,-1)+tail(y,-1))/2)
  stopifnot(abs(area-a$AUC)<1e-10)
  # Only panel a uses the matched false-positive operating point.
  sel <- score > sort(score[!h],decreasing=TRUE)[6]
  counts[i,] <- vapply(groups,function(gp)sum(sel & g$signal_group==gp),numeric(1))
  stopifnot(all(table(factor(g$signal_group,levels=groups))==200),
            sum(sel & !h)==5, sum(counts[i,])==a$TP_at_5FP)
  curves[[i]] <- data.frame(fpr=x,tpr=y)
  # Use each method's own lead SNP, not a subset matched across the two methods.
  p <- if(lmm)g$lmm_lead_nominal_p else g$fastqtl_lead_nominal_p
  snp <- if(lmm)g$lmm_lead_snp else g$fastqtl_lead_snp
  stopifnot(length(p)==6000,all(is.finite(p) & p>0 & p<=1),
            !anyNA(snp),all(nzchar(snp)),sum(!h)==5400)
}
# Pair the two nominal lead results by gene and setting, without sorting by p.
paired <- lapply(c(6,12,18), function(k) {
  g <- d[d$setting==k,c("setting","scenario","gene_id","comparator","fastqtl_lead_snp",
    "lmm_lead_snp","fastqtl_lead_nominal_p","lmm_lead_nominal_p")]
  g$x <- -log10(g$fastqtl_lead_nominal_p)
  g$y <- -log10(g$lmm_lead_nominal_p)
  stopifnot(nrow(g)==6000,!anyDuplicated(g$gene_id))
  g
})
fits <- lapply(paired,function(g)lm(y~x,data=g))
rho <- sapply(paired,function(g)cor(g$x,g$y,method="pearson"))
stats <- data.frame(scenario=sc,n=6000,pearson_r=rho,intercept=sapply(fits,function(f)coef(f)[1]),
                    slope=sapply(fits,function(f)coef(f)[2]))
print(stats)
write.csv(stats,"Panel_d_correlations.csv",row.names=FALSE)
write.csv(cbind(m[c("setting","scenario","method","AUC","actual_FP_at_5")],counts),"Panel_a_counts.csv",row.names=FALSE)
write.csv(do.call(rbind,lapply(seq_along(curves),function(i)data.frame(setting=m$setting[i],method=m$method[i],curves[[i]]))),"ROC_coordinates.csv",row.names=FALSE)

# Typography from draw_geuvadis_lowrank_pnas.R, on the same 7.2-inch canvas.
pt <- function(n)n/8
ink <- "#18212A"
colors <- c("#007687","#D75B1D")
labelcolor <- c("#005967","#AC400D")
grid <- "#D7DFE4"
guide <- "#8B9AA2"
W <- 1360
H <- 1808
width <- 7.2
height <- width*H/W
panel_d <- function(j,mid){
  g <- paired[[j]]
  left <- mid-162
  right <- mid+162
  bot <- 86
  top <- 359
  text(mid,386,headings[j],font=2,cex=pt(8))
  xr <- range(g$x)
  yr <- range(g$y,fitted(fits[[j]]))
  xlim <- c(-.5,xr[2]*1.055)
  ylim <- c(-.025,1.16)*yr[2]
  X <- function(z)left+(right-left)*(z-xlim[1])/diff(xlim)
  Y <- function(z)bot+(top-bot)*(z-ylim[1])/diff(ylim)
  xt <- seq(0,xr[2],5)
  yt <- seq(0,yr[2],if(j==3)10 else 5)
  segments(left,Y(yt),right,Y(yt),col=grid,lwd=.7)
  segments(X(xt),bot,X(xt),top,col=grid,lwd=.7)
  rect(left,bot,right,top,border=guide,lwd=.69)
  segments(left-5,Y(yt),left,Y(yt),lwd=.8)
  segments(X(xt),bot,X(xt),bot-5,lwd=.8)
  text(left-10,Y(yt),yt,cex=pt(6.4),adj=c(1,.5))
  text(X(xt),bot-21,xt,cex=pt(6.4))
  text(left-53,(bot+top)/2,expression("LMM-eGene"~~-log[10](italic(P)[plain(lead)])),srt=90,cex=pt(7.5))
  # Subject RI uses the same FastQTL donor means as in panels a-c.
  label <- "FastQTL"
  text(mid,bot-56,bquote(.(label)~~-log[10](italic(P)[plain(lead)])),cex=pt(8))
  points(X(g$x),Y(g$y),pch=16,col=adjustcolor(colors[1],alpha.f=.62),cex=.36)
  lines(X(xr),Y(predict(fits[[j]],newdata=data.frame(x=xr))),col=colors[2],lwd=1.35)
  text(right-10,top-17,bquote(italic(r)==.(sprintf("%.3f",rho[j]))),adj=c(1,.5),cex=pt(7.3))
}
draw <- function(only_d=FALSE){
  par(family="Arial",mar=rep(0,4),fg=ink,col=ink,xaxs="i",yaxs="i",lend=1)
  plot.new()
  plot.window(c(0,W),c(0,H))
  if(only_d){
    plot.window(c(0,W),c(0,424))
    text(23,390,"d",cex=pt(13),font=2)
    for(j in 1:3)panel_d(j,279+425*(j-1))
    return(invisible(NULL))
  }
  for(i in 1:2){
    x <- c(541,750)[i]
    segments(x-24,1784,x+24,1784,col=colors[i],lwd=1.65)
    points(x,1784,col=colors[i],pch=c(16,15)[i],cex=1.05)
    text(x+38,1784,c("LMM-eGene","FastQTL")[i],adj=c(0,.5),cex=pt(6.8))
  }
  text(23,H-c(85,496,922,1390),letters[1:4],cex=pt(13),font=2)
  for(j in 1:3){
    ids <- which(m$scenario==sc[j])
    two <- tail(ids,2)
    a <- m[two,]
    mid <- 279+425*(j-1)
    text(mid,H-85,headings[j],font=2,cex=pt(8))
    text(mid,H-922,paste(format(a$observations[1],big.mark=","),if(j==1)"cells" else "individuals"),font=2,cex=pt(8))
    # All scales first, then largest-scale ROC and gene-paired scatter.
    panel_d(j,mid)
    for(row in 1:3){
      t <- c(1,4,2,3)[row]
      bot <- H-c(401,794,1280,1722)[row]
      top <- H-c(121,503,958,1400)[row]
      left <- mid-if(t %in% 2:3)161 else 176
      right <- 2*mid-left
      lim <- c(35,30,50)[j]
      ymax <- c(222,1,lim,c(16.8,126,189)[j])[t]
      breaks <- list(seq(0,200,50),seq(0,1,.2),seq(0,lim,if(j==3)10 else 5),
                     seq(0,c(16,120,180)[j],length.out=5))[[t]]
      xmin <- c(.5,0,0,.75)[t]
      xmax <- c(3.5,1,lim,6.25)[t]
      X <- function(z)left+(z-xmin)/(xmax-xmin)*(right-left)
      Y <- function(z)bot+z/ymax*(top-bot)
      xt <- list(1:3,breaks,breaks,1:6)[[t]]
      by <- if(t==2)sprintf("%.1f",breaks) else breaks
      bx <- list(c("Weak","Moderate","Strong"),by,by,
                 if(j==1)paste0(1:6*10,"k") else format(m$observations[ids[seq(1,12,2)]],big.mark=","))[[t]]
      if(t %in% c(1,4))segments(left,Y(breaks),right,Y(breaks),col=grid,lwd=.62)
      else segments(left,bot,right,top,col=guide,lty=2,lwd=.94)
      lines(c(left,left,right),c(top,bot,bot),lwd=1)
      segments(left-6,Y(breaks),left,Y(breaks),lwd=.9)
      segments(X(xt),bot,X(xt),bot-6,lwd=.9)
      text(left-11,Y(breaks),by,adj=c(1,.5),cex=pt(6.4))
      text(X(xt),bot-23,bx,cex=pt(if(t==1)6.7 else 6.4))
      if(j==1){
        yl <- list("Mean true eGenes detected\n(of 200)","True positive rate",
            expression("LMM-eGene"~~-log[10](italic(P)[plain(lead)])),"Elapsed time (min)")[[t]]
        text(c(34,54,54,40)[t],(top+bot)/2,yl,srt=90,cex=pt(8),font=if(t==3)1 else 2)
      }
      if(t!=1){
        xl <- list(NULL,"False positive rate",expression("FastQTL"~~-log[10](italic(P)[plain(lead)])),
             if(j==1)"Cells (500 donors)" else "Individuals")[[t]]
        text(mid,bot-55,xl,cex=pt(8),font=if(t==3)1 else 2)
      }
      for(i in 2:1){
        linecol <- colors[i]
        if(t==1){
          vals <- colMeans(counts[ids[seq(i,12,2)],])
          xx <- X(1:3)+c(-24,24)[i]
          rect(xx-21,bot,xx+21,Y(vals),border=NA,col=linecol)
          text(xx,Y(vals)+12,sprintf("%.1f",vals),col=labelcolor[i],cex=pt(2.10*72.27/25.4),font=2)
        }else if(t==2){
          v <- curves[[two[i]]]
          lines(X(v$fpr),Y(v$tpr),col=linecol,lwd=1.45)
          text(right-11,bot+c(58,25)[i],sprintf("AUC = %.3f",a$AUC[i]),adj=c(1,.5),
               col=labelcolor[i],font=2,cex=pt(7.6))
        }else{
          vals <- m$minutes[ids[seq(i,12,2)]]
          stopifnot(max(vals)<ymax)
          lines(X(1:6),Y(vals),lwd=1.58,col=linecol)
          points(X(1:6),Y(vals),pch=c(21,22)[i],col="white",bg=linecol,cex=.96,lwd=.85)
        }
      }
    }
  }
}
for(single in FALSE){
name <- if(single)"Panel_d" else "Simulation_wall_20261217"
height <- if(single) width*424/W else width*H/W
cairo_pdf(paste0(name,".pdf"),width=width,height=height,pointsize=8,family="Arial")
draw(single)
dev.off()
for(dpi in if(Sys.getenv("PRINT_TIFF")=="yes") c(200,450,1000) else 200){
  ext <- switch(as.character(dpi),"200"="_preview.png","450"="_HD.png","1000"="_1000dpi.tiff")
  tmp <- tempfile(fileext=ext)
  if(dpi==1000)agg_tiff(tmp,width=width,height=height,res=dpi,units="in",compression="lzw",pointsize=8)
  else agg_png(tmp,width=width,height=height,res=dpi,units="in",pointsize=8)
  draw(single)
  dev.off()
  stopifnot(file.copy(tmp,paste0(name,ext),overwrite=TRUE))
}
}
