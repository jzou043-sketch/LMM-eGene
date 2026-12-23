root <- Sys.getenv("OUTDIR")
stopifnot(nzchar(root))
dest <- file.path(root,"timing")
dir.create(dest,showWarnings=FALSE)
read_metrics <- function(folder) read.csv(file.path(root,folder,"metrics.csv"),stringsAsFactors=FALSE)
main <- read_metrics("summary")
raw <- Sys.getenv("INCLUDE_RAW","0")=="1"
d <- main
stopifnot(nrow(main)==36,all(table(main$setting)==2))
if(raw){
  cell_metrics <- read_metrics("summary_cell")
  extra <- subset(cell_metrics,method=="FastQTL_cell")
  stopifnot(nrow(extra)==6,all(extra$scenario=="subject_ri"))
  d <- rbind(d,extra)
}
stopifnot(!anyDuplicated(d[c("setting","method")]),all(d$workers==4),
          all(d$B==ifelse(d$method=="LMM-eGene",20,1000)))
valid <- !d$resumed
stopifnot(all(is.finite(d$cpu_sec[valid]) & d$cpu_sec[valid]>0),
          all(is.finite(d$wall_sec[valid]) & d$wall_sec[valid]>0),
          all(abs(d$cpu_sec[valid]-d$user_cpu_sec[valid]-d$sys_cpu_sec[valid])<.01),
          all(abs(d$wall_sec[valid]-d$batch_wall_sec[valid]-d$prep_sec[valid]-d$correction_sec[valid])<.01),
          all(d$child_cpu_sec[valid & d$method!="LMM-eGene"]>0))
d$cpu_min <- d$cpu_sec/60
d$wall_min <- d$wall_sec/60
d <- d[order(d$setting,d$method),]
write.csv(d,file.path(dest,"all_times.csv"),row.names=FALSE)
changes <- list()
for(v in split(d,list(d$scenario,d$method),drop=TRUE)){
  stopifnot(nrow(v)==6)
  for(key in c("wall_min","cpu_min")){
    times <- v[[key]]
    changes[[length(changes)+1L]] <- data.frame(scenario=v$scenario[1],method=v$method[1],metric=key,
      from=head(v$observations,-1),to=tail(v$observations,-1),from_min=head(times,-1),to_min=tail(times,-1),
      change_min=diff(times),increased=diff(times)>0)
  }
}
delta <- do.call(rbind,changes)
write.csv(delta,file.path(dest,"adjacent_changes.csv"),row.names=FALSE)
print(delta[is.na(delta$increased)|!delta$increased,])
if(any(!valid))warning("Incomplete timing after resume: missing points are not imputed.")
draw <- function(key){
  par(mfrow=c(1,if(cell)1 else 3),mar=c(3.25,3.5,2.7,.75),oma=c(0,1,0,0),mgp=c(1.85,.5,0),tcl=-.24,
      family="sans",fg="#192834",col.axis="#192834",col.lab="#192834",col.main="#192834",
      xaxs="i",yaxs="i",las=1)
  cols <- c("#007687","#D75B1D")
  for(j in seq_len(if(cell)1 else 3)){
    v <- agg[agg$scenario==c("subject_ri","kinship","lowrank")[j],]
    xs <- sort(unique(v$observations))
    ys <- pretty(c(0,v[[key]]/60),n=4)
    plot(0,type="n",xlim=range(xs)+c(-1,1)*diff(range(xs))*.05,ylim=c(0,max(ys)*1.03),axes=FALSE,
         xlab=if(j==1)"Cells (500 donors)" else "Individuals",ylab="",font.lab=2)
    abline(h=ys,col="#D7DFE4",lwd=.65)
    axis(1,at=xs,labels=if(j==1)paste0(xs/1000,"k") else format(xs,big.mark=","),cex.axis=.89)
    axis(2,at=ys,cex.axis=.9)
    if(j==1)mtext(if(key=="wall_sec")"Elapsed time (min)" else "CPU time (min)",side=2,las=0,line=2.6,font=2,cex=.87)
    title(c("Subject RI","Kinship","Low rank")[j],line=1.48,cex.main=1.13)
    if(j==1)mtext("b",side=3,adj=-.18,line=1.4,cex=1.3,font=2)
    legend("top",inset=c(0,-.08),xpd=NA,bty="n",horiz=TRUE,cex=.82,col=cols,lwd=1.5,pch=c(16,15),
           legend=c("LMM-eGene",if(cell)"FastQTL (cell-level)" else if(j==1)"FastQTL + pseudobulk" else "FastQTL"))
    for(idx in 1:2){
      z <- v[(v$method=="LMM-eGene")== (idx==1),]
      lines(z$observations,z[[key]]/60,type="o",col=cols[idx],lwd=1.55,pch=c(21,22)[idx],bg=cols[idx],cex=.88)
    }
  }
}

for(cell in c(FALSE,TRUE)){
  if(cell && !raw)next
  agg <- if(cell)cell_metrics else main
  agg <- agg[order(agg$setting),]
  width <- if(cell)3.8 else 9.5
  for(key in c("wall_sec","cpu_sec")){
    stem <- file.path(dest,paste0(if(cell)"cell_only_" else "panel_b_",key))
    pdf(paste0(stem,".pdf"),width=width,height=2.85,pointsize=10)
    draw(key)
    dev.off()
    if(capabilities("cairo") && capabilities("tiff")){
      tiff(paste0(stem,"_1000dpi.tiff"),width=width,height=2.85,units="in",res=1000,
           compression="lzw",type="cairo",pointsize=10)
      draw(key)
      dev.off()
    }
  }
}
