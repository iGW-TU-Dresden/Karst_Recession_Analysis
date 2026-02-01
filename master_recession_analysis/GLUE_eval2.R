### GLUE ANALYSIS 2018 ###
# wd directory
# getwd()
rm(list = ls())
wd <- "D:/Project_2"
setwd(wd)

cutEvent <- function(data, cut.index, use="ncol"){
  # data = recession events dataframe to split
  # cut.index = index number for IRS, start of new event
  
  new_ev_list <- list()
  for(i in 1:length(cut.index)){
    s <- cut.index[i]
    e <- cut.index[i+1]-1
    if(i==length(cut.index)){
      e <- do.call(use, list(x=data))
    }
    if(use=="ncol"){
      new_ev_list[[i]] <- data[,s:e] 
    }
    if(use=="nrow"){
      new_ev_list[[i]] <- data[s:e,] 
    }
    if(use=="length"){
      new_ev_list[[i]] <- data[s:e]
    }
    
  }
  return(new_ev_list)
}

# objects and variables
resDF_proj3 <- readRDS(paste0(wd,"/Recession analysis/Recession model/resDF_proj3.rds"))
sp_names <- names(resDF_proj3)
rm(resDF_proj3)
peval <- readRDS(paste0(wd,"/MC_simulations/BatchRun/peval_proj3_2.rds"))
names(peval) <- sp_names
sim_segs <- readRDS(paste0(wd,"/MC_simulations/BatchSim/SimAllSeg_Proj3_2.rds"))
names(sim_segs) <- sp_names
f_segs <- readRDS(paste0(wd,"/MC_simulations/Matrix_fraction/m_fraction_2.rds"))

obs <- lapply(sim_segs, function(x) x[2,])
new_ev <- lapply(sim_segs, function(x) which(x[3,]==0))
sim_segs <- lapply(sim_segs, function(x) x[-(1:3),])
# obs <-  sim_segs[2,]
# new_ev <- which(sim_segs[3,]==0)
# sim_segs <- sim_segs[-(1:3),]

##=====================================================================================
# preparation for GLUE Analysis: Batch run in HBV
#======================================================================================
n <- 10000
ObjFun <- "KGE" 
perf_ord <- lapply(peval, function(x) x[with(x, order(x[ObjFun], decreasing = T)),])
perf_best <- lapply(perf_ord, function(x) x[1:(0.20*n),])
rm(perf_ord)


# perf_ord <- peval[with(peval, order(peval[ObjFun], decreasing = T)),]
# perf_best <- perf_ord[1:(0.20*n),]
# rm(perf_ord)

#------

f_segs <- mapply(function(x,y) x[order(y['KGE'],decreasing = T),], x=f_segs, y=peval)
f_segs <- lapply(f_segs, function(x) x[1:(0.20*n),])

sim_MC = list() 
for(i in 1:length(sim_segs)){
 sim_MC[[i]] <- sim_segs[[i]][with(peval[[i]], order(peval[[i]]['KGE'], decreasing=T)),]
}
sim_MC <- mclapply(sim_MC, function(x) x[1:(0.20*n),])

# sim_MC <- sim_segs[with(peval, order(peval['KGE'], decreasing = T)),]  # order simulations based on performance
# sim_MC <- sim_MC[1:(0.20*n),]
rm(sim_segs)

## output of Batch run (Batchrun.txt and BatchQsim.txt) will be used in the rest of the script
# objective function (bzw. likelihood measure) (Name wie im Batch.txt/Multi.txt-header)
#lik <- "Reff"  ## same as ObjFun above
lik <- ObjFun

#Confidence interval for the uncertainty bands (one-sided)
conf <- 0.025
lik.all <- lapply(perf_best, function(x) x[,4:6])
# lik.all <- perf_best[,4:6]


#extrahieren
lik.calc <- lapply(lik.all, function(x) x[,lik])
# lik.calc <- lik.all[,lik]
# plot(ecdf(lik.calc))

# Gewichte Normalisieren
w <- lapply(lik.calc, function(x) (x) / sum(x))
# w <- (lik.calc) / sum(lik.calc)


# ----- prediction quantiles  -----
#Define prediction function of empirical cumulative distribution function
ecdf.pred <- function(perc,x,w){
  #perc = percentile
  #x = values
  #w = weights - sum to 1
  #------
  # perc = c(conf,1-conf,0.5)
  # x = sim_MC[,4]
  # w = w
  #---------
  # trim x to only have vaules with positive weights
  #x <- x[,which(w>0)]
  #x <- x[w>0]
  #w <- w[w>0]
  
  # form the empricial cdf
  sort.x <- sort(x,index=TRUE)
  ecdf <- cumsum(w[sort.x$ix])
  
  # calculate the percentiles
  out <- rep(NA,length(perc))
  for(ii in 1:length(perc)){
    jj <- which.min(abs(ecdf-perc[ii]))
    flag <- TRUE
    while(flag == TRUE){
      if(perc[ii] <= 0.5){
        if(ecdf[jj] > perc[ii]){
          jj <- jj-1
        }else{
          flag <- FALSE
        }
      }else{
        if(ecdf[jj] < perc[ii]){
          jj <- jj+1
        }else{
          flag <- FALSE
        }
      }
    }
    out[ii] <- sort.x$x[jj]
  }
  return(out)
}

#calculate prediction quantiles
ptileLS <- list()
medianLS <- list()
for(i in 1:length(sim_MC)){
  # x = sim_MC
  # y = w
  
  x = sim_MC[[i]]
  y = w[[i]]
  
  sim_MC.ptile <- matrix(NA,ncol(x),2)
  sim_MC.median <- rep(NA,ncol(x))
  for(ii in 1:ncol(x)){
    #ii = 1
    out <- ecdf.pred(c(conf,1-conf,0.5),x[,ii],y)
    #out <- ecdf.pred(c(conf,1-conf,0.5),Qsim2[ii,perf_best$No+6],w) #select simulations with best performance evaluation
    sim_MC.ptile[ii,] <- out[1:2]
    sim_MC.median[ii] <- out[3]
  }
  ptileLS[[i]] <- sim_MC.ptile
  medianLS[[i]] <- sim_MC.median
 }


#=====================================================================================
# ----- plot  -----
#====================================================================================
Name <- names(peval)
# Define minimum and maximum t for x-axis (t in days)
for(i in 1:length(ptileLS)){
  
  # i=1
  # i=4
  
  f = f_segs[[i]]
  sim_MC.ptile = ptileLS[[i]]
  sim_MC.median = medianLS[[i]]
  obs_i = obs[[i]]
  cut_ev = new_ev[[i]]
  sim_ = sim_MC[[i]]
  
  #--------------------------
  sim_MC.ptile <- cbind(sim_MC.ptile, seq(1,nrow(sim_MC.ptile),1))
  sim_MC.median <- cbind(sim_MC.median, seq(1,length(sim_MC.median),1))
  obs_i[2,] <- seq(1,ncol(obs_i),1)
  
  ev_sim_MC.ptile <- cutEvent(sim_MC.ptile,cut_ev,"nrow")
  ev_sim_MC.median <- cutEvent(sim_MC.median,cut_ev,"nrow")
  ev_obs_i <- cutEvent(obs_i,cut_ev,"ncol")
  ev_sim_ <- cutEvent(sim_,cut_ev,"ncol")
  
  #--------------------------
  
  pltName = unlist(strsplit(Name[[i]], "@"))[1]
  pltName = paste0(pltName,"_2")
  
  minT <- 1 
  maxT <- nrow(sim_MC.ptile)
  
  # maxQ f?r ausreichend y-axis im plot()
  maxQ <- max(as.numeric(sim_MC.ptile[(minT:maxT),2]), na.rm=T)*1.05
  
  pltTitle <- sprintf("%s_GLUE.pdf", pltName)
  path.plot <- paste0(wd,"/Results/Eval/",pltTitle)
  arg1 <- paste(pltTitle ,"Median and 95% GLUE prediction limits with best 20% MC based on",ObjFun)
  
  pdf(path.plot, height = 2.0, width = 4.5)
  layout(t(1:2),widths=c(4,0.5))
  par(mar=c(5,4.3,4,0), xaxs="i",cex=0.5,cex.axis=0.7)
  #Oberes Ende des Unsicherheitsbands
  plot(minT:maxT,sim_MC.ptile[minT:maxT,2], type="l", lty=2, lwd=1, ylim=c(0, maxQ),
       col="white", main=arg1, las = 1, xaxt="n", yaxs="i",xaxs="i", cex.main=0.8,
       xlab="Time [days]", ylab="Q_SIM, Q_OBS & 95% CI [m3/s]")
       #xlab="time", ylab="Q_SIM, Q_OBS & 95% CI [mm/d]")
  ####
  ####-----------------------------------------------------------
  for(j in 1:length(ev_obs_i)){
    par(new=T)
    nr <- nrow(ev_sim_MC.median[[j]])
    obs_i <- ev_obs_i[[j]]
    sim_MC.ptile <- ev_sim_MC.ptile[[j]]
    sim_MC.median <- ev_sim_MC.median[[j]]
    sim_ <- ev_sim_[[j]]
    minT <- sim_MC.median[1,2]
    maxT <- sim_MC.median[nr,2]
  ####-----------------------------------------------------------  
     axis(1, at=maxT, labels=nr)
    
    # activate these lines for AT and ES springs -------
    # axis(1, at=maxT, labels=NA)
    # xaxs_line <- -0.5
    # if(j%%2==0){
    #   xaxs_line <- 0.5
    # }
    # axis(1, at=maxT, labels=nr, line=xaxs_line, tick=F)
    #---------------------------------------------------
    
    # if(j%%2==0){
    #   rect(minT,0,maxT,maxQ, col="gray85", border=NA)
    # }
    
    if(mean(f[,j]) <= 0.2){
      rect_col <- "white"
    }
    if(mean(f[,j])>0.2 &&  mean(f[,j])<=0.4){
      rect_col <- "gray90"
    }
    if(mean(f[,j])>0.4 && mean(f[,j])<=0.6){
      rect_col <- "gray80"
    }
    if(mean(f[,j])>0.6 && mean(f[,j])<=0.8){
      rect_col <- "gray70"
    }
    if(mean(f[,j])>0.8 && mean(f[,j])<=1.0){
      rect_col <- "gray60"
    }
    rect(minT,0,maxT,maxQ, col=rect_col, border=NA)
    
    polygon(c((minT:maxT),rev(minT:maxT)),c(sim_MC.ptile[1:nr,1], rev(sim_MC.ptile[1:nr,2])), col = "#82EEFD", border = NA)
    #Unteres Ende des Unsicherheitsbands
    # points(minT:maxT,sim_MC.ptile[1:nr,1],type="l",lty=2, lwd=1, col=c("gray")) #black
    # points(minT:maxT,sim_MC.ptile[1:nr,2],type="l",lty=2, lwd=1, col=c("gray")) #black
    
    #Median des Bands
    lines(minT:maxT,sim_MC.median[1:nr], col="darkgreen", lwd=2)
    #Observierte Werte
    lines(minT:maxT,obs_i[1,1:nr], col = "blue")
    
    #add best recession simulation, master recession
    lines(minT:maxT,sim_[1,1:nr], col = "orange")
    #GAP-Lauf
    #lines(minT:maxT,sim_GAP_val$Qsim[minT:maxT], col = "orange")
    
    #legend(x="topleft",legend="1990",bty="n",cex=1.5)  ### change this to the year(s) you are showing, or alternatively change the xaxis, based on minT and maxT also
    
  }
  legend(x="topright",legend=c("Qobs","Qmed","Qbest","Uncertainty bands"),col=c("blue","darkgreen","orange","#82EEFD"),lwd=c(2,2,2,6),bty="n",cex=0.8)
  box()
  
  par(mar=c(5,1,5,3.0), cex.main=0.8, xaxs="i")
  f_mean <- apply(f,2,mean)
  boxplot(f_mean, ylim=c(0,1), boxwex=0.5, outcex=0.5, yaxt="n")
  rect(0,0.2,2,0.4,col="gray90",border=NA)
  rect(0,0.4,2,0.6,col="gray80",border=NA)
  rect(0,0.6,2,0.8,col="gray70",border=NA)
  rect(0,0.8,2,1.1,col="gray60",border=NA)
  par(new=T)
  boxplot(f_mean, ylim=c(0,1), boxwex=0.5, outcex=0.5, yaxt="n")
  axis(4, las=1)
  title("Initial\nmatrix\nfraction", line = 0.3)
  box(col="gray")
  
  dev.off()
}

#--------------------------------------------

# Optima, mean and SD of parameters
peval_names <- names(peval)
am_optima <- lapply(perf_best, function(x){
  x[1,2]
})
ac_optima <- lapply(perf_best, function(x){
  x[1,3]
})
a_optima <- data.frame(matrix(c(unlist(am_optima),unlist(ac_optima)), nrow = length(peval), ncol = 2))
colnames(a_optima) <- c("a_base", "a_con")
row.names(a_optima) <- peval_names

# mean
am_mean <- lapply(perf_best, function(x){
  mean(x[,2])
})
ac_mean <- lapply(perf_best, function(x){
  mean(x[,3])
})
a_optima$am_mean <- unlist(am_mean)
a_optima$ac_mean <- unlist(ac_mean)

# standard deviation
am_sd <- lapply(perf_best, function(x){
  sd(x[,2])
})
ac_sd <- lapply(perf_best, function(x){
  sd(x[,3])
})
a_optima$am_sd <- unlist(am_sd)
a_optima$ac_sd <- unlist(ac_sd)

# save as csv
con <- file(paste0(wd,"/Results/Eval/Best_Parameters_Summary.csv"), "w")
write.csv(a_optima, file=con, row.names=T)
close(con)
