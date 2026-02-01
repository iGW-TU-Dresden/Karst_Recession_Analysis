#===================================================================================================
# Erstellt Simultan Dotty Plots aus Monte-Carlo-Laeufen und HSY-Plots
# Ben?tigt eine "Multi.txt" als Input (die vom Monte-Carlo im HBV erstellt wird)
#===================================================================================================
#rm(list = ls())

# set work dir
getwd()
wd <- paste0(unlist(strsplit(getwd(),"2"))[1],"2")
setwd(wd)

# path
peval <- readRDS(paste0(wd,"/MC_simulations/BatchRun/peval_proj3.rds"))
# peval <- readRDS(paste0(wd,"/MC_simulations/BatchRun/peval_proj3-30k.rds"))
#bi <- grep("0.csv", batchRun)[1]
#path.plot <- paste0(wd,"/Results/MC_dottyHSY/","dottyHSY_", format(Sys.time(), "%H%M"), ".pdf")

#Guetmass waehlen (nur 1) (Muss exakt so geschrieben sein wie im Header der Multi.txt)
ObjFun <- "KGE"

#Anzahl der HSY-behavioral-runs definieren, um HSY-threshold zu berechnen
anz.behav <-n*0.20

# Threshold/Miniumum fuer Efficiency auf der y-Acse definieren
threshold.y <- 0.5


# -----------------------------------------------------------------------------
#Daten laden
#data <- read.table(batchRun, header = T, sep = ",", dec = ".")
Name <- names(peval)
NR <- length(peval)

plot.name <- "Allsprings-dottyHSY_parameter_distri"
# plot.name <- paste0(plot.name,"-30k-", "dottyHSY_parameter_distri")
path.plot <- paste0(wd,"/Results/Eval/",plot.name, ".pdf")

#pdf Erzeugung starten
pdf(path.plot, height = 2.3, width = 5)
par(mfrow = c(2,NR), cex.axis = 0.5, cex.lab = 0.5, las = 1)

 for(i in 1:length(peval)){
  # i=1
  data <- peval[[i]]
 
  #sortieren
  data <- data[with(data, order(data[ObjFun], decreasing = T)),]
  
  # what parameters are in file?
  data$PCALT<-0
  n.paras <- 2:(grep("KGE", names(data))[1]-1)
  #Farbgebung fuer Plot
  cr	<- c("#82EEFD","#4A3728")
  
  # par(mfrow = c(1, 2), mar = c(5, 5, 4, 2), cex.axis = 1.1, cex.lab = 1.2, las = 1)
  # for(i in n.paras){
    
    # Dotty plot: parameter 1 - matrix
  par(mar=c(2.5,0.8,0.1,0.2), yaxt="s")
    plot(data[1:anz.behav,n.paras[1]], data[[ObjFun]][1:anz.behav], 
         xlab = "a_base", ylab = ObjFun, axes=F,
         xlim=c(0,0.02), ylim = c(threshold.y, 1),
         pch = 21, cex = 0.5, las=1, col=cr[1], bg="white", lwd=0.25)
    
    points(data[1,n.paras[1]], data[[ObjFun]][1],
           pch=22,cex=1.3, lwd=1.8, col="orange")
    # mtext(paste(sprintf("Best Para. Value = %s & Eff. = %s",round(data[1,n.paras[1]],3),round(data[[ObjFun]][1],3))),
    #       side=3, line=0.2, cex=0.9)
   
     points(data[anz.behav:length(data[,n.paras[1]]),n.paras[1]], data[[ObjFun]][anz.behav:length(data[,n.paras[1]])],
           pch=21, cex=0.5, col=cr[2], bg="white", lwd=0.25)
     
     axis(1, at=seq(0,0.02,0.01), labels=F, cex.axis=0.5, tck=0.05)
     axis(1, at=seq(0,0.02,0.01), labels=T, cex.axis=0.5, line=-1, tick=F)
     
     if(i==1){
       axis(2, at=seq(threshold.y,1,0.1), labels=F, tck=0.05)
       axis(2, at=seq(threshold.y,1,0.1), labels=T, line=-0.9, tick=F, tck=0.05)
     }
    
     abline(h=data[[ObjFun]][anz.behav], 
           col="black", lty="solid", lwd=1)
     if(i==NR){
       mtext(paste("MCs=",nrow(data),", behav=",anz.behav, sep=""),
             side=4, las=3, line=0.2,cex=0.5)
     }
    
    box(lwd=1.0)
}

for(i in 1:length(peval)){
  # i=1
  data <- peval[[i]]
  
  #sortieren
  data <- data[with(data, order(data[ObjFun], decreasing = T)),]
  
  # what parameters are in file?
  data$PCALT<-0
  n.paras <- 2:(grep("KGE", names(data))[1]-1)
  #Farbgebung fuer Plot
  cr	<- c("#82EEFD","#4A3728")
  
  # par(mfrow = c(1, 2), mar = c(5, 5, 4, 2), cex.axis = 1.1, cex.lab = 1.2, las = 1)
  # for(i in n.paras){
    
    # Dotty plot: parameter 2 - conduit
    par(yaxt="s")
    plot(data[1:anz.behav,n.paras[2]], data[[ObjFun]][1:anz.behav], 
         xlab = "a_cond", axes=F,
         xlim=c(0,1), ylim = c(threshold.y, 1),
         pch = 20, cex = 0.5, las=1, col=cr[1], bg="white", lwd=0.25)
    
    points(data[1,n.paras[2]], data[[ObjFun]][1],
           pch=22,cex=1.3, lwd=1.8, col="orange")
    # mtext(paste(sprintf("Best Para. Value = %s & Eff. = %s",round(data[1,n.paras[2]],3),round(data[[ObjFun]][1],3))),
    #       side=3, line=0.2, cex=0.9)
    
    points(data[anz.behav:length(data[,n.paras[2]]),n.paras[2]], data[[ObjFun]][anz.behav:length(data[,n.paras[2]])],
           pch=21, cex=0.5, col=cr[2], bg="white", lwd=0.25)
    
    axis(1, at=seq(0,1,0.2), labels=F, cex.axis=0.5, tck=0.05)
    axis(1, at=seq(0,1,0.2), labels=T, cex.axis=0.5, line=-1, tick=F)
    if(i==1){
      axis(2, at=seq(threshold.y,1,0.1), labels=F, tck=0.05)
      axis(2, at=seq(threshold.y,1,0.1), labels=T, line=-0.9, tick=F, tck=0.05)
    }
    
    abline(h=data[[ObjFun]][anz.behav], 
           col="black", lty="solid", lwd=1)
    # mtext(paste("MCs=",nrow(data),", behav=",anz.behav, sep=""), 
    #       side=4, las=3, line=0.2, cex=0.4)
    box(lwd=1.0)
  #}
 #dev.off() 
}
dev.off()


##------------------------------------------------------------------------------------
#data <- read.table(batchRun, header = T, sep = ",", dec = ".")
Name <- names(peval)
NR <- length(peval)

plot.name <- "Allsprings2-dottyHSY_parameter_distri"
# plot.name <- paste0(plot.name,"-30k-", "dottyHSY_parameter_distri")
path.plot <- paste0(wd,"/Results/Eval/",plot.name, ".pdf")

#pdf Erzeugung starten
pdf(path.plot, height = 1.5, width = 5)
par(mfrow = c(2,NR), cex.axis = 0.5, cex.lab = 0.5, las = 1,yaxs="i",xaxs="i")

for(i in 1:length(peval)){
  # i=1
  data <- peval[[i]]
  
  #sortieren
  data <- data[with(data, order(data[ObjFun], decreasing = T)),]
  
  # what parameters are in file?
  data$PCALT<-0
  n.paras <- 2:(grep("KGE", names(data))[1]-1)
  #Farbgebung fuer Plot
  cr	<- c("#82EEFD","#4A3728")
  
  # par(mfrow = c(1, 2), mar = c(5, 5, 4, 2), cex.axis = 1.1, cex.lab = 1.2, las = 1)
  # for(i in n.paras){
  
  # Dotty plot: parameter 1 - matrix
  par(mar=c(0,0,0,0), yaxt="s")
  
  plot(data[[ObjFun]][1:anz.behav], data[1:anz.behav,n.paras[1]], 
       ylab = "a_base", xlab = ObjFun, axes=F,
       ylim=c(0,0.02), xlim = c(threshold.y, 1),
       pch = 21, cex = 0.5, las=1, col=cr[1], bg="white", lwd=0.25)
  
  points(data[[ObjFun]][1], data[1,n.paras[1]], 
         pch=22,cex=1.3, lwd=1.8, col="orange")
  # mtext(paste(sprintf("Best Para. Value = %s & Eff. = %s",round(data[1,n.paras[1]],3),round(data[[ObjFun]][1],3))),
  #       side=3, line=0.2, cex=0.9)
  
  points(data[[ObjFun]][anz.behav:length(data[,n.paras[1]])], data[anz.behav:length(data[,n.paras[1]]),n.paras[1]],
         pch=21, cex=0.5, col=cr[2], bg="white", lwd=0.25)
  
  if(i==1){
    axis(2, at=seq(0,0.02,0.01), labels=F, tck=0.05)
    axis(2, at=seq(0,0.02,0.01), labels=T, line=-0.9, tick=F, tck=0.05)
  }
  
  abline(v=data[[ObjFun]][anz.behav], 
         col="black", lty="solid", lwd=1)
  if(i==NR){
    mtext(paste("MCs=",nrow(data),", behav=",anz.behav, sep=""),
          side=4, las=3, line=0.2,cex=0.5)
  }
  
  box(lwd=1.0, col="grey")
}

for(i in 1:length(peval)){
  # i=1
  data <- peval[[i]]
  
  #sortieren
  data <- data[with(data, order(data[ObjFun], decreasing = T)),]
  
  # what parameters are in file?
  data$PCALT<-0
  n.paras <- 2:(grep("KGE", names(data))[1]-1)
  #Farbgebung fuer Plot
  cr	<- c("#82EEFD","#4A3728")
  
  # par(mfrow = c(1, 2), mar = c(5, 5, 4, 2), cex.axis = 1.1, cex.lab = 1.2, las = 1)
  # for(i in n.paras){
  
  # Dotty plot: parameter 2 - conduit
  par(mar=c(0,0,0,0), yaxt="s")
  
  plot(data[[ObjFun]][1:anz.behav], data[1:anz.behav,n.paras[2]], 
       ylab = "a_cond", axes=F,
       ylim=c(1,0), xlim = c(threshold.y, 1),
       pch = 20, cex = 0.5, las=1, col=cr[1], bg="white", lwd=0.25)
  
  points(data[[ObjFun]][1], data[1,n.paras[2]], 
         pch=22,cex=1.3, lwd=1.8, col="orange")
  # mtext(paste(sprintf("Best Para. Value = %s & Eff. = %s",round(data[1,n.paras[2]],3),round(data[[ObjFun]][1],3))),
  #       side=3, line=0.2, cex=0.9)
  
  points(data[[ObjFun]][anz.behav:length(data[,n.paras[2]])], data[anz.behav:length(data[,n.paras[2]]),n.paras[2]], 
         pch=21, cex=0.5, col=cr[2], bg="white", lwd=0.25)
  
  axis(1, at=seq(threshold.y,1,0.1), labels=F, cex.axis=0.5, tck=0.05)
  axis(1, at=seq(threshold.y,1,0.1), labels=T, cex.axis=0.5, line=-1, tick=F)
  if(i==1){
    axis(2, at=seq(0,1,0.2), labels=F, tck=0.05)
    axis(2, at=seq(0,1,0.2), labels=T, line=-0.9, tick=F, tck=0.05)
  }
  
  abline(v=data[[ObjFun]][anz.behav], 
         col="black", lty="solid", lwd=1)
  # mtext(paste("MCs=",nrow(data),", behav=",anz.behav, sep=""), 
  #       side=4, las=3, line=0.2, cex=0.4)
  box(lwd=1.0, col="grey")
  #}
  #dev.off() 
}
dev.off()

