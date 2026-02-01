# Function to run MC simulations for recession model
fRes2 <- function(data, frac, parset, n, COR=F, OUT=T){
  # frac = numeric values of initial matrix fraction between 0 and 1
  # parset = dataframe of priori parameters distribution
  # if OUT == T, simulated Q values are returned
  
  # data=data.frame(resDF_proj31[[2]][7])
  # frac=frac
  # parset=parset[1:500, ]
  # n=500; COR=T; OUT=T
  
  Qobs <- data[,2]
  NR <- nrow(data)
  r <- 1
  
  # dataframe to store simulation results 
  Qsim <- as.data.frame(matrix(data = NA,nrow = n+3,ncol = NR))
  Qsim_row <- rep("Qsim_", n); row_i <- seq(1,n,1)
  row_names <- paste0(Qsim_row, row_i)
  row.names(Qsim) <- c("Date","Qobs","t",row_names)
  Qsim[1,] <- format(data[,1], format = "%d/%m/%Y")
  Qsim[2,] <- data[,2]
  
  #Qsim[3,] <- seq(0,(NR-1),1)
  Qsim[3,] <- data[,6]-1
  
  # create df to save best f for each recession pairs
  f <- data.frame(matrix(data=NA, nrow=n, ncol=2))
  colnames(f) <- c("No","f")
  f[,1] <- seq(1,n)
  
  
  # run parallel monte carlo sim
  # create cluster units for parallel run
  cl <- makeCluster(no.cores)
  registerDoParallel(cl)
  
  # initial matrix fraction
  if(COR==T){
    
    f[,2] <- foreach(i=1:nrow(parset), .combine=rbind, .export=c("resMod","setMin","intcep")) %dopar% {
      # i=1
      a1 <- parset[i,2]
      a2 <- parset[i,3]
      Qj <- mapply(resMod, frac=frac, MoreArgs=list(data=data, a1=a1, a2=a2))
      cor <- apply(Qj,2,intcep,x=Qobs)
      r <- which(cor==min(cor, na.rm=T))
      f[i,2] <- (r-1)*0.05 
    }
  }
  
  # recession discharge simulations
  if(OUT==T){
    
    Qsim[4:(n+3),] <- foreach(i=1:nrow(parset), .combine=rbind, .export=c("resMod","setMin","intcep")) %dopar% {
      # i=1
      a1 <- parset[i,2]
      a2 <- parset[i,3]
      Qj <- mapply(resMod, frac=frac, MoreArgs=list(data=data, a1=a1, a2=a2))
      cor <- apply(Qj,2,intcep,x=Qobs)
      r <- which(cor==min(cor, na.rm=T))
      Qsim[i+3,] <- Qj[,r]
    }
  }
  # stop cluster
  stopCluster(cl)
  
  if(COR==T){
    return(f)
  }
  if(OUT==T){
    return(Qsim)
  }
  
  rm(Qj)
}

#---------------
 
# test function
data=data.frame(resDF_proj31[[2]][7])
frac=frac
parset <- read.csv(paste0(wd,"/MC_simulations/parset/Parset.csv"), sep=",", header = T)
n=10000

Sys.time()
con <- file(paste0(wd,"/MC_simulations/Matrix_fraction/Ftest.rds"), "wb")
saveRDS(fRes2(data=data, frac=frac,parset=parset, n=n, COR=T, OUT=F), file=con)
# Qtest <- fRes2(data=data, frac=frac,parset=parset, n=n, COR=T, OUT=T)
Sys.time()
close(con)
#-----------
Sys.time()
con <- file(paste0(wd,"/MC_simulations/BatchSim/Qtest.rds"), "wb")
saveRDS(fRes2(data=data, frac=frac,parset=parset, n=n, COR=F, OUT=T), file=con)
# Qtest <- fRes2(data=data, frac=frac,parset=parset, n=n, COR=T, OUT=T)
Sys.time()
close(con)


Qtest <- readRDS(paste0(wd,"/MC_simulations/BatchSim/Qtest.rds"))
rm(Qtest)
