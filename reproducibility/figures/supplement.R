# Run in this directory with Rscript plot.R; the source directory can be passed as argument 1.
library(ragg)
here <- dirname(sub("^--file=", "", grep("^--file=",commandArgs(),value=TRUE)[1]))
setwd(here)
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
# Typography from draw_geuvadis_lowrank_pnas.R, on the same 7.2-inch canvas.
pt <- function(n)n/8
ink <- "#18212A"
colors <- c("#007687","#D75B1D")
labelcolor <- c("#005967","#AC400D")
grid <- "#D7DFE4"
guide <- "#8B9AA2"
W <- 1360
H <- 1386
width <- 7.2
height <- width*H/W
panel_scatter <- function(j,mid,g){
  fit <- lm(y~x,data=g)
  rho <- cor(g$x,g$y)
  left <- mid-162
  right <- mid+162
  bot <- 86
  top <- 359
  text(mid,386,headings[j],font=2,cex=pt(8))
  xr <- range(g$x)
  yr <- range(g$y,fitted(fit))
  xlim <- c(-.5,xr[2]*1.055)
  ylim <- c(-.025,1.16)*yr[2]
  X <- function(z)left+(right-left)*(z-xlim[1])/diff(xlim)
  Y <- function(z)bot+(top-bot)*(z-ylim[1])/diff(ylim)
  xt <- seq(0,xr[2],if(xr[2]>37)10 else if(xr[2]<10)2 else 5)
  yt <- seq(0,yr[2],if(yr[2]>37)10 else if(yr[2]<10)2 else 5)
  segments(left,Y(yt),right,Y(yt),col=grid,lwd=.7)
  segments(X(xt),bot,X(xt),top,col=grid,lwd=.7)
  rect(left,bot,right,top,border=guide,lwd=.69)
  segments(left-5,Y(yt),left,Y(yt),lwd=.8)
  segments(X(xt),bot,X(xt),bot-5,lwd=.8)
  text(left-10,Y(yt),yt,cex=pt(6.4),adj=c(1,.5))
  text(X(xt),bot-21,xt,cex=pt(6.4))
  text(left-53,(bot+top)/2,expression("LMM-eGene"~~-log[10](italic(P)[plain(lead)])),srt=90,cex=pt(7.5))
  # Subject RI uses the same FastQTL donor means as in panels a-b.
  label <- "FastQTL"
  text(mid,bot-56,bquote(.(label)~~-log[10](italic(P)[plain(lead)])),cex=pt(8))
  points(X(g$x),Y(g$y),pch=16,col=adjustcolor(colors[1],alpha.f=.62),cex=.36)
  lines(X(xr),Y(predict(fit,newdata=data.frame(x=xr))),col=colors[2],lwd=1.35)
  text(right-10,top-17,bquote(italic(r)==.(sprintf("%.3f",rho))),adj=c(1,.5),cex=pt(7.3))
}

pairs <- function(k) {
  g <- d[d$setting==k,]
  data.frame(x=-log10(g$fastqtl_lead_nominal_p), y=-log10(g$lmm_lead_nominal_p))
}
draw <- function(scale){
  par(family="Arial",mar=rep(0,4),fg=ink,col=ink,xaxs="i",yaxs="i",lend=1)
  plot.new()
  plot.window(c(0,W),c(0,H))
  for(i in 1:2){
    x <- c(541,750)[i]
    segments(x-24,H-24,x+24,H-24,col=colors[i],lwd=1.65)
    points(x,H-24,pch=c(16,15)[i],col=colors[i],cex=1.05)
    text(x+38,H-24,c("LMM-eGene","FastQTL")[i],adj=c(0,.5),cex=pt(6.8))
  }
  text(23,H-c(85,501,968),letters[1:3],cex=pt(13),font=2)
  for(j in 1:3){
    k <- scale+6*(j-1)
    two <- which(m$setting==k)
    a <- m[two,]
    stopifnot(length(two)==2,a$scenario[1]==sc[j],a$method[1]=="LMM-eGene")
    mid <- 279+425*(j-1)
    text(mid,H-85,headings[j],font=2,cex=pt(8))
    subtitle <- paste(format(a$observations[1],big.mark=","),if(j==1)"cells" else "individuals")
    text(mid,H-122,subtitle,cex=pt(7.4))
    text(mid,H-502,subtitle,font=2,cex=pt(8))
    panel_scatter(j,mid,pairs(k))
    for(row in 1:2){
      bot <- H-c(430,858)[row]
      top <- H-c(150,536)[row]
      left <- mid-if(row==2)161 else 176
      right <- 2*mid-left
      ymax <- c(222,1)[row]
      breaks <- if(row==1)seq(0,200,50) else seq(0,1,.2)
      xmin <- c(.5,0)[row]
      xmax <- c(3.5,1)[row]
      X <- function(z)left+(z-xmin)/(xmax-xmin)*(right-left)
      Y <- function(z)bot+z/ymax*(top-bot)
      xt <- if(row==1)1:3 else breaks
      by <- if(row==2)sprintf("%.1f",breaks) else breaks
      bx <- if(row==1)c("Weak","Moderate","Strong") else by
      if(row==1)segments(left,Y(breaks),right,Y(breaks),col=grid,lwd=.62)
      else segments(left,bot,right,top,col=guide,lty=2,lwd=.94)
      lines(c(left,left,right),c(top,bot,bot),lwd=1)
      segments(left-6,Y(breaks),left,Y(breaks),lwd=.9)
      segments(X(xt),bot,X(xt),bot-6,lwd=.9)
      text(left-11,Y(breaks),by,adj=c(1,.5),cex=pt(6.4))
      text(X(xt),bot-23,bx,cex=pt(if(row==1)6.7 else 6.4))
      if(j==1){
        yl <- c("True eGenes detected\n(of 200)","True positive rate")[row]
        text(c(34,54)[row],(top+bot)/2,yl,srt=90,cex=pt(8),font=2)
      }
      if(row==2)text(mid,bot-55,"False positive rate",cex=pt(8),font=2)
      for(i in 2:1){
        if(row==1){
          vals <- counts[two[i],]
          xx <- X(1:3)+c(-24,24)[i]
          rect(xx-21,bot,xx+21,Y(vals),border=NA,col=colors[i])
          text(xx,Y(vals)+13,vals,col=labelcolor[i],cex=pt(6.4),font=2)
        }else{
          v <- curves[[two[i]]]
          lines(X(v$fpr),Y(v$tpr),col=colors[i],lwd=1.45)
          text(right-11,bot+c(58,25)[i],sprintf("AUC = %.3f",a$AUC[i]),adj=c(1,.5),
               col=labelcolor[i],font=2,cex=pt(7.6))
        }
      }
    }
  }
}
whichpage <- (m$setting-1)%%6+1
metrics <- data.frame(page=whichpage,m[c("setting","scenario","observations","method","TP_at_5FP","AUC")],
                      counts, Pearson_r=sapply(m$setting,function(k){g <- pairs(k);cor(g$x,g$y)}))
write.csv(subset(metrics[order(whichpage),],page<=5),"Source_data.csv",row.names=FALSE)
cairo_pdf("Supplementary_simulations.pdf",width=width,height=height,pointsize=8,family="Arial",onefile=TRUE)
for(i in 1:5)draw(i)
dev.off()
for(i in 1:5){
  name <- sprintf("Scale_%d_%dk_%d_%d",i,i*10,300+i*100,i*1000)
  tmp <- tempfile(fileext=".png")
  agg_png(tmp,width=width,height=height,res=200,units="in",pointsize=8)
  draw(i)
  dev.off()
  stopifnot(file.copy(tmp,paste0(name,".png"),overwrite=TRUE))
  cairo_pdf(paste0(name,".pdf"),width=width,height=height,pointsize=8,family="Arial")
  draw(i)
  dev.off()
  if (Sys.getenv("PRINT_TIFF")!="yes") next
  tmp <- tempfile(fileext=".tiff")
  agg_tiff(tmp,width=width,height=height,res=1000,units="in",compression="lzw",pointsize=8)
  draw(i)
  dev.off()
  stopifnot(file.copy(tmp,paste0(name,"_1000dpi.tiff"),overwrite=TRUE))
  cat("Finished",name,"\n")
}

