args <- commandArgs(trailingOnly=TRUE)
cfg <- read.csv("settings.csv",colClasses="character")
if(length(args)!=1L || !args[1] %in% as.character(seq_len(nrow(cfg)))) stop("Specify one row number (1-21).")
i <- as.integer(args[1])
r <- cfg[i,]
out <- sprintf("output/setting_%02d",i)
if(dir.exists(out))stop("Output already exists: ",out)
names(r) <- gsub("_","-",tolower(names(r)))
params <- as.vector(rbind(paste0("--",names(r)),unlist(r,use.names=FALSE)))
status <- system2(file.path(R.home("bin"),"Rscript"),
                  c("--vanilla","run_lmm_egene_perm_sbatch.R","--outdir",out,params))
quit(status=status)
