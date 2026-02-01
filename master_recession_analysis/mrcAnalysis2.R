# Monte Carlo simulation for recession model
# Double exponential (Maillet) recession model

# clear environment, set working dir, import modules
rm(list = ls())
wd <- "D:/Project_2"
setwd(wd)
source("./Recession analysis/Recession model/Master recessions/fileMRC.R")
library(hydroGOF)
library(parallel)
library(foreach)
library(doParallel)

# number of logical processors
no.cores <- detectCores()

# define recession parameters sample 
# n <- 10000
n <- 25000 # for seed 2
parset<-as.data.frame(matrix(data = NA,nrow = n,ncol = 3))
colnames(parset)<-c("No","alp_b","alp_c")
parset[,1]<-seq(1,n)
set.seed(1)
set.seed(2)
parset[,2]<-runif(n, 0.00001,	0.1)
parset[,3]<-runif(n, 0.01,	1)
frac <- seq(0,1,0.05)  # matrix fraction
# write.csv(parset,paste0(wd,"/MC_simulations/parset/Parset.csv"), sep=",", row.names = FALSE)
write.csv(parset,paste0(wd,"/MC_simulations/parset/Parset-seed2.csv"), sep=",", row.names = FALSE)

# import extracted recession segments
resDF_proj3 <- readRDS(paste0(wd,"/Recession analysis/Recession model/resDF_proj3.rds"))
lapply(resDF_proj3, function(x) length(x))
tdays <- list()
for(i in 1:length(resDF_proj3)){
  dt <- resDF_proj3[[i]]
  
  # trim recession events
  # if no of events < 26, select event with 10days above
  if(length(dt)<26){
    tdays[[i]] <- sapply(dt, function(x) nrow(x)>=10)
    
    # if no of events > 26, select event with 14days above
  }else{
    tdays[[i]] <- sapply(dt, function(x) nrow(x)>=14)
  }
}

# select only recession segments with 10 or 14days
resDF_proj31 <- mapply(function(x,y){
  x[y]
}, x=resDF_proj3, y=tdays)
lapply(resDF_proj31, function(x) length(x))
rm(resDF_proj3)

# STEP 1: Run Monte Carlo for recession segments
# For pair of recession parameter, run with possible ranges of initial matrix fraction (frac)

# function to run parallel recession model 'resMod'
parfRes2 <- function(data,frac,parset,n,COR=F,OUT=T,W=NULL){
  # W = output file dir
  if(is.null(W)){
    mclapply(data, function(x){
      fRes2(data=x, frac=frac, parset=parset, n=n, COR=COR, OUT=OUT)
    })
  }else{
    con <- file(W, "wb")
    saveRDS(mclapply(data, function(x){
      fRes2(data=x, frac=frac, parset=parset, n=n, COR=COR, OUT=OUT)
    }), 
    file=con)
    close(con)
  }
 
}

#----------------------------------------------------------------
# STEP 1
# Optimized initial matrix fraction and recession parameters
# create cluster units for parallel run
# data = resDF_proj31[[2]]
cl <- makeCluster(no.cores)
clusterExport(cl, varlist = c('parfRes2','fRes2','n','parset','resMod','setMin',
                              'intcep','parSapply','mclapply','%dopar%','foreach'))
registerDoParallel(cl)

# objects and variables
sp_names <- names(resDF_proj31)
assign(sp_names,resDF_proj31)
# dir_f <- paste0(wd,"/MC_simulations/Matrix_fraction/",sp_names,".rds")
dir_f2 <- paste0(wd,"/MC_simulations/Matrix_fraction/",sp_names,"seed2.rds") # remove seed2

# initial matrix fraction of recession segments
# Sys.time()
# mcmapply(parfRes2, data=resDF_proj31, W=dir_f,
#        MoreArgs=list(frac=frac, parset=parset, n=n, COR=T, OUT=F))
# Sys.time()
# stopCluster(cl)

sTime1 <- Sys.time()
clusterMap(cl, parfRes2, data=resDF_proj31, W=dir_f2,
           MoreArgs=list(frac=frac, parset=parset, n=n, COR=T, OUT=F))
eTime1 <- Sys.time()


# simulations of recession events
dir_sims <- paste0(wd,"/MC_simulations/BatchSim/",sp_names,"seed2.rds") # remove seed 2
sTime2 <- Sys.time()
Sys.time()
clusterMap(cl, parfRes2, data=resDF_proj31, W=dir_sims,
           MoreArgs=list(frac=frac, parset=parset, n=n, COR=F, OUT=T))
eTime2 <- Sys.time()
stopCluster(cl)
# X <- readRDS(dir_f2[[6]])

#--------------------------------------------------------------
# STEP 2: Merge simulations and f of all recession segments
# write on disk to save memory
sim_segs <-  paste0(wd,"/MC_simulations/BatchSim/SimAllSeg_Proj3_2-seed2.rds")# remove seed 2
con <- file(sim_segs, "wb")
saveRDS(lapply(dir_sims, function(x) {
  do.call("cbind",readRDS(x))
}), file=con)
close(con)

# merge initial matrix fractions
f_segs <- paste0(wd,"/MC_simulations/Matrix_fraction/m_fraction_2-seed2.rds")# remove seed 2
con <- file(f_segs, "wb")
saveRDS(lapply(dir_f2, function(x) {
  X <- do.call("cbind",readRDS(x))
  X <- X[,which(colnames(X)=="f")]
}), file=con)
close(con)

# f_segs <- readRDS(paste0(wd,"/MC_simulations/Matrix_fraction/m_fraction_2.rds"))
# rm(X,f_segs)

#----------------------------------------------------------------
# STEP 3: Evaluate performance of simulations 
parset <- read.csv(paste0(wd,"/MC_simulations/parset/Parset-seed2.csv"), sep=",", header = T)# remove seed 2
sTime3 <- Sys.time()
peval <- paste0(wd,"/MC_simulations/BatchRun/peval_proj3_2-seed2.rds")# remove seed 2
con <- file(peval, "wb")
saveRDS(mclapply(readRDS(sim_segs), function(x) {
  perfEval(x, PAR=parset, n=n, skip=3)
  }), file=con)
close(con)
eTime3 <- Sys.time()

peval <- readRDS(paste0(wd,"/MC_simulations/BatchRun/peval_proj3_2.rds"))

#----------------------------------------------------------
# test results
peval[order(peval['KGE'],decreasing = T),]
f_segs[order(peval['KGE'],decreasing = T),]

Ftest2 <- readRDS(paste0(wd,"/MC_simulations/Matrix_fraction/Ftest2.rds"))
Qtest2 <- readRDS(paste0(wd,"/MC_simulations/BatchSim/Qtest2.rds"))
rm(X)

