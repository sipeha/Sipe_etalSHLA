source(here("scripts/Simulation/SimCodeToRun_updated_multiStrats.R"))

library(foreach)
library(doParallel)
library(blastula)

#owl <- compose_email(body = md(c("Hello from Hogwarts. <br><br> The polyjuice potion is complete!")))
# Second, store credentials to later send our message via smtp (using gmail here but could be others)
# create_smtp_creds_file(
#   file = "gmail_creds",
#   user = "sipeh369@gmail.com",
#   provider = "gmail"
# ) # Note, a pop up will ask for the pwd for the user you provided
# # Third, send the email (using gmail here but could be others)
#'qliu aeqf ocom cdfm'

owl <- compose_email(body = md(c("Hey Girl Hey.... <br><br> Your model is done!")))
# owl %>%
#   smtp_send(
#     to = "sipeh369@gmail.com",
#     from = "sipeh369@gmail.com",
#     subject = "Yodel From Loon",
#     credentials = creds_file("gmail_creds")
#   )



# sites<-c("Mima Mounds", "Glacial Heritage", "Scatter Creek",
#          "Violet Prairie", "West Rocky")
# strats<-c("ABPonly", "ADYonly", "INDonly",
#           "ABP+IND", "ABP+ADY","ADY+IND",
#           "ABP+ADY+IND")
# maxIND<-c(50,100,150)
# Aady<-c("Alternative 2", "Alternative 3")
# Aabp<-c("Alternative 7")
# Aind<-c("Alternative 8", "Alternative 9")
# alls<-expand.grid(sites, strats, maxIND[2:3], Aabp,Aady,Aind)
# alls<-rbind(alls, expand.grid(sites, strats[1:3], maxIND[1],Aabp,Aady,Aind))
# 
# 
# alls$ABPnum<-0
# alls$ADYnum<-0
# alls$INDnum<-0
# 
# colnames(alls)<-c("sites","strats","maxIND",
#                   "ABPalt","ADYalt","INDalt","ABPnum","ADYnum","INDnum")
# 
# alls$INDnum[which(alls$strats=="INDonly")]<-10
# alls$ABPnum[which(alls$strats=="ABPonly")]<-7
# alls$ADYnum[which(alls$strats=="ADYonly")]<-7
# 
# alls$INDnum[which(alls$strats=="ABP+IND")]<-10
# alls$ABPnum[which(alls$strats=="ABP+IND")]<-7
# 
# alls$INDnum[which(alls$strats=="ADY+IND")]<-10
# alls$ADYnum[which(alls$strats=="ADY+IND")]<-7
# 
# alls$ABPnum[which(alls$strats=="ABP+ADY")]<-7
# alls$ADYnum[which(alls$strats=="ABP+ADY")]<-7
# 
# 
# alls$ABPnum[which(alls$strats=="ABP+ADY+IND")]<-3
# alls$ADYnum[which(alls$strats=="ABP+ADY+IND")]<-4
# alls$INDnum[which(alls$strats=="ABP+ADY+IND")]<-5
# 
# 
# alls[which(alls$strats=="ABPonly"),c(5,6)]<-NA
# alls[which(alls$strats=="ADYonly"),c(4,6)]<-NA
# alls[which(alls$strats=="INDonly"),c(4,5)]<-NA
# 
# alls[which(alls$strats=="ABP+ADY"),6]<-NA
# alls[which(alls$strats=="ABP+IND"),5]<-NA
# alls[which(alls$strats=="ADY+IND"),4]<-NA
# 
# alls2<-alls[!duplicated(alls),]
# write.csv(alls2, here("scripts/Simulation_updated/alls2.csv"))

alls2<-read.csv(here("scripts/Simulation/alls2.csv"))
# library(foreach)
# library(doParallel)
ncores<-detectCores()
cluster<-makeCluster(ncores-20)
registerDoParallel(cluster)
# How many times will the loop run
# To save the results
#results <- list()
# siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,6), ADfemales=c(0,6),
#                     FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
#                     year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
# saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_nosupp.RDS")))
# Use foreach and %dopar% to run the loop in parallel
n<-1

results <- foreach(i = 1:length(alls2[,1])) %dopar% {
  # Store the results
  #results[i] <- alls[i,]
  set.seed(round(runif(1,1,10000)))
  library(here)
  source(here("scripts/Simulation_updated/SimCodeToRun_updated_multiStrats.R"))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/SimulationUpdated2025/Output",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}

n<-2

results <- foreach(i = 1:length(alls2[,1])) %dopar% {
  # Store the results
  #results[i] <- alls[i,]
  library(here)
  source(here("scripts/Simulation_updated/SimCodeToRun_updated_multiStrats.R"))
  set.seed(round(runif(1,1,10000)))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/SimulationUpdated2025/Output",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}

n<-3

results <- foreach(i = 1:length(alls2[,1])) %dopar% {
  # Store the results
  #results[i] <- alls[i,]
  library(here)
  source(here("scripts/Simulation_updated/SimCodeToRun_updated_multiStrats.R"))
  set.seed(round(runif(1,1,10000)))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/SimulationUpdated2025/Output",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}

n<-4

results <- foreach(i = 1:length(alls2[,1])) %dopar% {
  # Store the results
  #results[i] <- alls[i,]
  library(here)
  source(here("scripts/Simulation_updated/SimCodeToRun_updated_multiStrats.R"))
  set.seed(round(runif(1,1,10000)))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/SimulationUpdated2025/Output",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}

n<-5

results <- foreach(i = 1:length(alls2[,1])) %dopar% {
  # Store the results
  #results[i] <- alls[i,]
  library(here)
  source(here("scripts/Simulation_updated/SimCodeToRun_updated_multiStrats.R"))
  set.seed(round(runif(1,1,10000)))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/SimulationUpdated2025/Output",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}

n<-6

results <- foreach(i = 1:length(alls2[,1])) %dopar% {
  # Store the results
  #results[i] <- alls[i,]
  library(here)
  source(here("scripts/Simulation_updated/SimCodeToRun_updated_multiStrats.R"))
  set.seed(round(runif(1,1,10000)))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/SimulationUpdated2025/Output",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}

n<-7

results <- foreach(i = 170:length(alls2[,1])) %dopar% {
  # Store the results
  #results[i] <- alls[i,]
  library(here)
  source(here("scripts/Simulation_updated/SimCodeToRun_updated_multiStrats.R"))
  set.seed(round(runif(1,1,10000)))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/SimulationUpdated2025/Output",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}

n<-8

results <- foreach(i = 1:length(alls2[,1])) %dopar% {
  # Store the results
  #results[i] <- alls[i,]
  library(here)
  source(here("scripts/Simulation_updated/SimCodeToRun_updated_multiStrats.R"))
  set.seed(round(runif(1,1,10000)))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/SimulationUpdated2025/Output",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}

n<-9

results <- foreach(i = 1:length(alls2[,1])) %dopar% {
  # Store the results
  #results[i] <- alls[i,]
  library(here)
  source(here("scripts/Simulation_updated/SimCodeToRun_updated_multiStrats.R"))
  set.seed(round(runif(1,1,10000)))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/SimulationUpdated2025/Output",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}

n<-10

results <- foreach(i = 1:length(alls2[,1])) %dopar% {
  # Store the results
  #results[i] <- alls[i,]
  set.seed(round(runif(1,1,10000)))
  library(here)
  source(here("scripts/Simulation_updated/SimCodeToRun_updated_multiStrats.R"))
  results<-SimAltsPop(alternativeABP=alls2$ABPalt[i],
                      alternativeADY=alls2$ADYalt[i],
                      alternativeIND=alls2$INDalt[i],
                      siteR=alls2$sites[i], relStrat=alls2$strats[i],
                      ABPmales=alls2$ABPnum[i], ABPfemales=alls2$ABPnum[i],
                      ABPFYmales=0,ABPFYfemales=0,
                      ADYmales=alls2$ADYnum[i], ADYfemales=alls2$ADYnum[i],
                      Indmales=alls2$INDnum[i],Indfemales=alls2$INDnum[i],
                      nsims=45000,n.future=25,maxINDV=alls2$maxIND[i])
  saveRDS(results, here("results/SimulationUpdated2025/Output",
                        paste0(alls2$sites[i],"_",alls2$strats[i],"_",alls2$maxIND[i],"_",i,
                               "_",n,".RDS")))
  
}

# Don't fotget to stop the cluster
stopCluster(cl = cluster)

owl %>%
  smtp_send(
    to = "sipeh369@gmail.com",
    from = "sipeh369@gmail.com",
    subject = "Yodel from Loon",
    credentials = creds_file("gmail_creds")
  )
