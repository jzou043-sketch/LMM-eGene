source("reports.R")
root<-Sys.getenv("OUTDIR")
stopifnot(nzchar(root))
cell<-identical(commandArgs(TRUE),"cell")
out<-file.path(root,if(cell)"summary_cell" else "summary")
dir.create(out,showWarnings=FALSE)
grid<-make_grid()
if(cell)grid<-subset(grid,scenario=="subject_ri")
dirs<-file.path(root,grid$setting_id,if(cell)"report_cell" else "report")
grid$complete<-file.exists(file.path(dirs,"REPORT_OK"))
save_csv(grid,file.path(out,"completion.csv"))
if(!any(grid$complete))quit(status=0L)
valid<-dirs[grid$complete]
collect<-function(f)do.call(rbind,lapply(file.path(valid,f),read.csv))
m<-collect("metrics.csv")
fixed<-collect("matched_FP.csv")
genes<-collect("paired_genes.csv")
a<-subset(m,method=="LMM-eGene");b<-subset(m,method!="LMM-eGene")
stopifnot(identical(a$setting,b$setting),all(a$pairs==b$pairs),all(a$genes==6000),all(a$true_genes==600),
  identical(a$seed,b$seed),nrow(genes)==6000*length(valid),!anyDuplicated(genes[c("setting","gene_id")]))
cmp<-data.frame(setting=a$setting,scenario=a$scenario,N=a$observations,control=b$method,
  TP_delta=a$TP-b$TP,FP_delta=a$FP-b$FP,Power_delta=a$Power-b$Power,FDP_delta=a$FDP-b$FDP,
  speedup=b$wall_sec/a$wall_sec,AUC_delta=a$AUC-b$AUC,Power_at_5FP_delta=a$Power_at_5FP-b$Power_at_5FP,
  default_all_four_better=a$Power>b$Power & a$FP<b$FP & a$FDP<b$FDP & a$wall_sec<b$wall_sec)
save_csv(m,file.path(out,"metrics.csv"))
save_csv(cmp,file.path(out,"paired_comparison.csv"))
save_csv(genes,file.path(out,"paired_genes.csv"))
save_csv(fixed,file.path(out,"matched_FP.csv"))
pdf(file.path(out,"ROC_all.pdf"),width=10,height=5,useDingbats=FALSE)
for(i in which(grid$complete)){
  curves<-read.csv(file.path(dirs[i],"ROC_points.csv"))
  draw_curve(m[m$setting==i,],split(curves,curves$method),grid[i,])
}
dev.off()
cat(sum(grid$complete),"of",nrow(grid),"scenarios complete\n")
