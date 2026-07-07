library(foreach)
library(doParallel)
ncores<-detectCores()
cluster<-makeCluster(ncores-37)
registerDoParallel(cluster)

results <- foreach(i = 1:10) %dopar% {
  set.seed(round(runif(1,1,10000)))
  library(here)
  source(here("scripts/Simulation/No Movement/StatusQuoSim_updated.R"))
  results<-SimAltsPop_SQ(nsims=45000,n.future=25)
  saveRDS(results, here("results/No Movement/Output",
                        paste0("StatusQuo_",i,".RDS")))
  
}

# Don't fotget to stop the cluster
stopCluster(cl = cluster)
