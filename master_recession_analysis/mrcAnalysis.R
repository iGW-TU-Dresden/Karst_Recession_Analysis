# Monte Carlo simulation for recession model
# Double exponential (Maillet) recession model

# clear environment, set working dir, import modules
rm(list = ls())
getwd()
wd <- paste0(unlist(strsplit(getwd(),"2"))[1],"2")
setwd(wd)
source("./Recession analysis/Recession model/Master recessions/fileMRC.R")
library(hydroGOF)
library(parallel)
no.cores <- detectCores()
cl <- makeCluster(no.cores)

# define recession parameters sample 
n <- 10000
parset<-as.data.frame(matrix(data = NA,nrow = n,ncol = 3))
colnames(parset)<-c("No","alp_b","alp_c")
parset[,1]<-seq(1,n)
set.seed(1)
parset[,2]<-runif(n, 0.00001,	0.02)
parset[,3]<-runif(n, 0.01,	1)
frac <- seq(0,1,0.05)  # matrix fraction
write.csv(parset,paste0(wd,"/MC_simulations/parset/Parset.csv"), sep=",", row.names = FALSE)
# write.csv(parset,paste0(wd,"/MC_simulations/parset/Parset-30k.csv"), sep=",", row.names = FALSE)

# Example run
# resDF_list <- readRDS(paste0(wd,"/Recession analysis/Recession model/resDF_list.rds"))
# resDF_names <- names(resDF_list)
# hydrogr <- resDF_list[[grep("AT-0049@Vogel", resDF_names)]]
# Tdays <- sapply(hydrogr, function(x) nrow(x)>=14)
# hydrogr <- hydrogr[Tdays]
# hydrogr <- lapply(hydrogr, function(x) x[nrow(x)>=14])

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


# STEP 1: Run Monte Carlo for individual segment 
# Output at this step will give best matrix fraction (f) for each segment
# data=hydrogr[[41]]
# df_test <- hydrogr[1:5]
#-----------
# start_time1 <- Sys.time()
# simIRS <- sapply(hydrogr, function(x){
#   sapply(frac, function(y){
#     fRes(data=x, frac=y, parset=parset, n=n, COR=T, OUT=F)
#   })
# })
# end_time1 <- Sys.time() 
#------------
# function to run parallel recession model 'resMod'
parfRes <- function(data,frac,parset,n,COR=F,OUT=T){
  sapply(frac, function(y){
    fRes(data=data, frac=y, parset=parset, n=n, COR=COR, OUT=OUT)
  })
}   
# x <- hydrogr[[41]]
# create variables for child clusters
cl <- makeCluster(no.cores)
clusterExport(cl, varlist = c('parfRes','frac','fRes','n','parset','resMod',
                              'setMin','intcep','parSapply'))
#------
# simIRS <- parSapply(cl, hydrogr, function(x){
#   parfRes(data=x, frac=frac, parset=parset, n=n, COR=T, OUT=F)
# })
# stopCluster(cl)
# end_time1 <- Sys.time() 
#-----------

# run all recession segments in parallel
start_time1 <- Sys.time()
simLS <- mclapply(resDF_proj31, function(y){
  # The output of this function can be saved to disk to free memory
  parSapply(cl, y, function(x){
    parfRes(data=x, frac=frac, parset=parset, n=n, COR=T, OUT=F)
  })
})
stopCluster(cl)
end_time1 <- Sys.time()
saveRDS(simLS, paste0(wd,"/MC_simulations/BatchSim/simLS_proj3.rds"))
# saveRDS(simLS, paste0(wd,"/MC_simulations/BatchSim/simLS_proj3-30k.rds"))

# get index of f and init matrix fraction for segments
m <- lapply(simLS, function(x) apply(x,2,min, na.rm=T))
f=list(); for(i in 1:length(simLS)){
  f[[i]] <- minIndex(simLS[[i]], m[[i]])*0.05
}
names(f) <- names(simLS)
saveRDS(f, paste0(wd,"/MC_simulations/Matrix_fraction/m_fraction.rds"))
# f <- readRDS(paste0(wd,"/MC_simulations/Matrix_fraction/m_fraction.rds"))


# STEP 2: Merge all IRS and run Monte Carlo simulation
# For this step, best f determined for each segment is used
# merge all segments
Q0_IRS <- lapply(resDF_proj31, function(x) lapply(x, function(y) y[1,2]))  # to get Q0 for each segment
segNr <- lapply(resDF_proj31, function(x) lapply(x, function(y) nrow(y)))  # get number of IRS rows
segs <- lapply(resDF_proj31, function(x) Reduce(function(...) merge(..., all=T), x))   # merge all segments

# add f and Q0 to merged recession segments
#segs$f <- rep(f,segNr)
for(i in 1:length(segs)){
  segs[[i]]$f <- rep(f[[i]],segNr[[i]])
}

#segs$Q0 <- rep(as.numeric(Q0_IRS),segNr)
for(i in 1:length(segs)){
  segs[[i]]$Q0 <- rep(as.numeric(Q0_IRS[[i]]),segNr[[i]])
}

#segs$t <- segs$Index-1
for(i in 1:length(segs)){
  segs[[i]]$t <- segs[[i]]$Index-1
}


# run monte carlo for all merged recession segments
cl <- makeCluster(no.cores)
clusterExport(cl, varlist = c('fRes','n','parset','resMod',
                              'setMin','intcep','parSapply'))
start2 <- Sys.time()
sim_segs <- parLapply(cl, segs, function(x) fRes(data=x, frac=NULL, parset=parset, n=n, COR=F, OUT=T)) 
saveRDS(sim_segs, paste0(wd,"/MC_simulations/BatchSim/SimAllSeg_Proj3.rds"))
# saveRDS(sim_segs, paste0(wd,"/MC_simulations/BatchSim/SimAllSeg_Proj3-30k.rds"))
stopCluster(cl)
end2 <- Sys.time()


# STEP 3: Evaluate performance of simulations 
start3 <- Sys.time()
parset <- read.csv(paste0(wd,"/MC_simulations/parset/Parset.csv"), sep=",", header = T)
# parset <- read.csv(paste0(wd,"/MC_simulations/parset/Parset-30k.csv"), sep=",", header = T)
peval <- mclapply(sim_segs, function(x) perfEval(x,PAR=parset,n=n,skip=4))
saveRDS(peval, paste0(wd,"/MC_simulations/BatchRun/peval_proj3.rds"))
# saveRDS(peval, paste0(wd,"/MC_simulations/BatchRun/peval_proj3-30k.rds"))
end3 <- Sys.time()
#peval[order(peval['KGE'],decreasing = T),]

# batch_dir <- paste0(wd,"/MC_simulations/BatchQsim/")
# batchQ <- paste0(batch_dir, list.files(batch_dir))
# start_time2 <- Sys.time()
# lapply(batchQ, function(x){
#   fRun(x, p.batch = batchRun, n=n)
# })
# end_time2 <- Sys.time()

#d <- hydrogr[[17]]
#sim <- f(d, frac = 0.3, parset = parset, n=n)
#write.csv(sim,paste0(wd,"/MC_simulations/test.csv"), sep=";", row.names = FALSE)

#sim_l <- lapply(hydrogr, function(x){
#  f(x, frac = 0.3, parset = parset, n=n)
#})
#lapply(sim_l, function(x, ind = c(1:17)){
#  write.csv(x,paste0(wd,"/MC_simulations/test",x[1,1], ".csv"), sep=";", row.names = FALSE)
#})


# start_time1 <- Sys.time()
# sim_r <- lapply(frac, function(y){
#   lapply(hydrogr, function(x){
#     write.csv(fRes(x, frac = y, parset = parset, n=n), paste0(wd,"/MC_simulations/BatchQsim/test",x[1,1],"-",y, ".csv"),sep=";", row.names = TRUE)
#   })
# })
# end_time1 <- Sys.time()

##-------------------------

# starting <- Sys.time()
# # run recession model
# for(j in 4:nrow(Qsim)){
#   a1 <- parset[j-3,2] #baseflow coefficient
#   a2 <- parset[j-3,3] #fastflow coefficient
#   Qj <- resMod(data=data, frac=frac, a1=a1, a2=a2)
#   if(COR==T){
#     cr <- abs(intcep(Qobs,as.numeric(Qj)))
#     if(cr<r){
#       r <- cr
#     }
#   }
#   if(OUT==T){
#     Qsim[j,] <- Qj
#   }
# }
# if(OUT==T){  # default out value is TRUE
#   return(Qsim)
# }else{
#   return(r)
# }
