# Estimating karstification index
# Probability of karstification degree
# ratio of Kc:Km

wd <- "D:/Project_2"
setwd(wd)

cv <- function(x){
  sd(x) / mean(x)
}

# objects and variables
peval <- readRDS(paste0(wd,"/MC_simulations/BatchRun/peval_proj3_2.rds"))
names(peval) <- sp_names
n <- 10000

# analysis
ObjFun <- "KGE" 
perf_ord <- lapply(peval, function(x) x[with(x, order(x[ObjFun], decreasing = T)),])
perf_best <- lapply(perf_ord, function(x) x[1:(0.20*n),])
rm(perf_ord)

k_indices <- lapply(perf_best, function(x) x['a_base']/x['a_cond'])
k <- do.call("cbind", k_indices)
k_names <- strsplit(names(k_indices),"-")
k_names <- lapply(k_names, function(x) unlist(x)[1])
colnames(k) <- k_names
rm(k_indices)

plot_path <- paste0(wd,"/Results/Karstification/karstification degree/")
pdf(paste0(plot_path,"k_degree.pdf"), height=3.5, width=3.5)
boxplot(k, ylab="Karstification index [-]", axes=F, pch=16, cex=0.5, boxwex=0.5, medlwd=0.75)
axis(1, at=seq(1,6,1), labels=colnames(k), cex.axis=0.8, las=2)
axis(2, las=1)
box()
dev.off()

# k indices statistics
k_mean <- apply(k,2,mean)
k_sd <- apply(k,2,sd)
k_cv <- apply(k,2,cv)
k_stat <- do.call("rbind", list(k_mean,k_sd,k_cv))
rownames(k_stat) <- c("Mean","SD","CV")
write.csv(k_stat, paste0(wd,"/Results/Karstification/karstification degree/k_stat.csv"))
