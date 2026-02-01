# BRUTSEART RECESSION EXTRACTION METHOD
# Master Recession Curve (MRC) extraction
##-------------------------------------------------------------------------------------------------------------------------------------------
MRC <- function(DATA, method, plotSim = TRUE, plotName = NULL){
  #DATA = hydrogr; method = "maillet"
  segs <- list()
  a <- 0
  for(i in 1:length(DATA)){
    if(!is.null(DATA[[i]])){
      a <- a+1
      segs[[a]] <- DATA[[i]][,1:2]
      segs[[a]][,3] <- seq(0, nrow(DATA[[i]])-1,1)
      segs[[a]][,4] <- a
      colnames(segs[[a]]) <- c("Date","Q","t(days)","seg_no")
    }else{
      next
    }
  }
  vertex <- data.frame("Q"=rep(NA,length(segs)), "t(days)"=rep(NA,length(segs)), "seg_no"=rep(NA,length(segs)))
  for(i in 1:length(segs)){
    vertex[i,1:3] <- segs[[i]][,2:4]
  }
  ord <- vertex[unlist(sort(vertex$Q, decreasing = T, index.return=T)[2]), ]
  new_segs <- segs[unlist(ord$seg_no)]
  ord_Q <- ord[,1]
  
  lap <- 0
  for(i in 1:(length(new_segs)-1)){
    seg1 <- new_segs[[i]]
    #seg2 <- new_segs[[i+1]]
    for(j in 1:(nrow(seg1)-1)){
      n <- nrow(seg1)
      if(seg1[j,2]>=ord_Q[i+1] && seg1[j+1,2]<=ord_Q[i+1]){
        b <- seg1[j+1,3] - seg1[j,3]
        d <- (ord_Q[i+1] - seg1[j+1,2])/((seg1[j,2] - seg1[j+1,2])/b)
        TD <- b-d
        lap <- lap + TD
        new_segs[[i+1]][,3] <- new_segs[[i+1]][,3] + lap
        break
      }else{
        new_segs[[i+1]][,3] <- new_segs[[i+1]][,3] + lap
        next
      }
    }
  }
  
 new_segs2 <- do.call(rbind, new_segs)
 new_segs2$Qm <- quantile(new_segs2[,2], probs = 0.5)
 #plot(new_segs2[,3], new_segs2[,2], xlab = "t", ylab = "Qr")
 #x0 <- max(new_segs2[,3]); y0 <- new_segs2[which(new_segs2[,3]==x0),2]
 #reg <- lm(new_segs2[,2] ~ I(new_segs2[,3]-x0+y0))
 #abline(reg, col="red")
 #return(new_segs2)
 
 RP <- new_segs2
 colnames(RP) <- c("Date","Q","t","seg_no","Qm")
 Q0 <- RP[1,2]; Qb <- RP[1,5]; Qf <- Q0 - Qb
 #ti <- which(!is.na(RP$Qm))[1] #end of conduit and start of matrix (baseflow) drainge
 NR <- nrow(RP)
 if(method == "maillet"){
   f <- function(data, par){
     Qb = Qb; Qf = Qf
     a1 <- par[1]
     a2 <- par[2]
     Qs <- with(data, Qb * exp(-(a1)*t) + (Qf * exp(-(a2)*t)))
     rss <- with(data, sum((Q - Qs)^2))
     return(rss)
   }
   f_opt = optim(par = c(0.01,0.1), fn = f, data = RP, method = "L-BFGS-B", 
                 lower = c(0,0), upper = c(Inf,Inf), control = c(trace = T, maxit = 30000))
   a1 = f_opt$par[1]
   a2 = f_opt$par[2]
   
   # simulated Q
   Qb = Qb; Qf = Qf
   RP$simQ = with(data = RP, Qb * exp(-(a1)*t) + (Qf * exp(-(a2)*t)))
   RP$Qb = with(data = RP, Qb * exp(-(a1)*t))
   kge <- KGE(RP$Q,RP$simQ)
   
   # output df
   RP$a1[1] <- a1  #baseflow recession coefficient
   RP$a2[1] <- a2  #qickflow recession coefficient
   RP$KGE[1] <- kge
   
   # plot measured and predicted baseflow recession
   if(isTRUE(plotSim)){
     dev.new()
     par(xaxs='i')
     xlim <- c(min(RP$t), max(RP$t))
     ylim <- c(min(RP$Q), max(RP$Q))
     plot(Q ~ t, data = RP, xlim = xlim, ylim = ylim, pch = 18)
     
     par(new=T, xaxs='i')
     ylim <- c(min(RP$simQ), max(RP$simQ))
     plot(RP$t[order(RP$t)], RP$simQ[order(RP$t)], lwd=3, type = "l", xlim = xlim, ylim = ylim, col = "red", axes = F, xlab = "t", ylab="Q")
     lines(RP$t[order(RP$t)], RP$Qb[order(RP$t)], lwd=3, type = "l", xlim = xlim, ylim = ylim, col = "blue", axes = F, ylab = "")
     leg <- as.character(c("a1 = ", round(a1,3), "a2 = ", round(a2,3), "KGE = ", round(kge,3)))
     legend("topright", bty = "n", cex = 0.8, legend = leg)
     #abline(v = ti, lty = "solid", lwd = 2)
     #abline(v = tm, lty = "dashed", lwd = 2, col = "green")
   }
   
   # save plot if plotName argument is provided, plotName should include dir and output file format
   # plotName must include path and file extension of the image to be saved
   xlim <- c(min(RP$t), max(RP$t))
   ylim <- c(min(RP$Q), max(RP$Q))
   
   if(!is.null(plotName)){
     png(plotName)
     plot(Q ~ t, data = RP, xlim = xlim, ylim = ylim, pch = 18)
     par(new=T)
     plot(simQ ~ t, data = RP, type = "l", xlim = xlim, ylim = ylim, col = "red", axes = F, ylab = "")
     abline(v = ti, lty = "dashed", lwd = 2)
     dev.off()
   }
   return(RP)
 }
 return(RP)
}

# define parameter variables with mangin model
a1_coef <- list(); a2_coef <- list()
parDF_list <- list()
resDF_names <- names(resDF_list)
hydrogr <- resDF_list[[grep("LB-0002@Vogel", resDF_names)]]
res_model <- c("maillet")

v <- MRC(hydrogr, method = "maillet")
Q0 <- v[1,2]; Qro <- v[1,5]
v1 <- maillet(v, Q0 = Q0, Qro = Qro, plotSim = TRUE, plotName = NULL)
 

