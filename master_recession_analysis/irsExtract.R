# Analysis for study 3: Master Recession Curve Analysis
# Extract recession events for the master recession analysis

wd <- "D:/Project_2"
source("./Recession analysis/Recession model/REM.R")
result_plot <- "./Results/Fitted recession/"
data <- list.files(paste0("./Datasets/Discharge"), pattern = ".csv")
hydro_files <- paste0("./Datasets/Discharge/", data)
models <- "Vogel"
resDF_list <- list()

# extract recession segments 
for(i in 1:length(hydro_files)){
  i=4
  spring <- hydro_files[i]
  spring_id <- unlist(strsplit(tail(unlist(strsplit(spring,"/")), 1), "@"))[2]
  # spring_id <- gsub(".csv","",spring_id)
  hydrogr <- read.csv(spring, sep=c(",","\t"), dec=".", header = T, skip = 0)
  hydrogr$date <- format(as.Date(hydrogr$Timestamp, "%d.%m.%Y %H:%M"), "%Y-%m-%d")
  # hydrogr$date <- format(as.Date(hydrogr$Timestamp, "%m/%d/%Y %H:%M"), "%Y-%m-%d")
  hydrogr <- aggregate(Data ~ date, data = hydrogr, FUN = "mean")
  # write.csv(hydrogr, file=paste0(sprintf("./Datasets/EC/%s-DailyEC.csv",spring_id)), sep=",")
  
  for(model in 1:length(models)){
    ext_model <- models[model]
    nm <- paste0(spring_id, "@", ext_model)
    res <- rec.extract(hydrogr, model = ext_model, par1 = NULL, par2 = NULL, CoV = 0.20, fit = 0.90, len = 7, plot = T)
    resDF_list[[nm]] <- assign(nm, res)
  }
}
# save extracted recession segment as R file
# saveRDS(resDF_list, paste0(wd,"/Recession analysis/Recession model/resDF_proj3.rds"))
# resDF_proj3 <- readRDS(paste0(wd,"/Recession analysis/Recession model/resDF_proj3.rds"))

saveRDS(resDF_list, paste0(wd,"/Recession analysis/Recession model/Brut_resDF_proj3.rds"))
resDF_proj3 <- readRDS(paste0(wd,"/Recession analysis/Recession model/Brut_resDF_proj3.rds"))


