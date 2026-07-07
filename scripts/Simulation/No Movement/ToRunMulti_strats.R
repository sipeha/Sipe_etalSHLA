source(here("scripts/Simulation/No Movement/SimCodeToRun_updated_multiStrats.R"))

library(foreach)
library(doParallel)




alls2<-read.csv(here("scripts/Simulation_updated/alls2.csv"))

ncores<-detectCores()
cluster<-makeCluster(ncores-20)
registerDoParallel(cluster)

n<-1 #do n in 1:10

results <- foreach(i = 1:length(alls2[,1])) %dopar% {

  set.seed(round(runif(1,1,10000)))
  library(here)
  source(here("scripts/Simulation/No Movement/SimCodeToRun_updated_multiStrats.R"))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/No Movement/Output/",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}
