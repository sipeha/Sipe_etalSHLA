library(here)


allRuns<-read.csv(here("scripts/Simulation/No Movement/alls2.csv"))


simReps<-seq(1,10,by=1)

nyears<-26


EVzero<-EVfive<-EVten<-EVtwenty<-array(dim=c(195,10,nyears,45000))

processFN<-function(scen, sims){
  i<-scen
  #j<-repli
  # s<-site
  # t<-year
  EV0temp<-EV5temp<-EV10temp<-EV20temp<-array(dim=c(26,45000))
  EV0<-EV5<-EV10<-EV20<-NULL
  
  
  for(j in 1:sims){
    temp2<-readRDS(here(paste0("results/Output/",allRuns$sites[i],"_",
                               allRuns$strats[i],"_",allRuns$maxIND[i],"_",i,"_",simReps[j],".RDS")))
    
    for(t in 1:nyears){
      for(s in 1:45000){
        tots<-temp2$COUNT_NadM[,t,s]+temp2$COUNT_NadF[,t,s]+temp2$COUNT_N1M[,t,s]+temp2$COUNT_N1F[,t,s]
        EV0temp[t,s]<-length(which(tots>0))
        EV5temp[t,s]<-length(which(tots>5))
        EV10temp[t,s]<-length(which(tots>10))
        EV20temp[t,s]<-length(which(tots>20))
      }
    }

    EV0[[j]]<-EV0temp
    EV5[[j]]<-EV5temp
    EV10[[j]]<-EV10temp
    EV20[[j]]<-EV20temp
    
  }
  out<-list(EV0=EV0, 
            EV5=EV5, 
            EV10=EV10,
            EV20=EV20)
  return(out)
}


EVout<-NULL
for(i in 1:195){
  testt<-processFN(scen=i, sims=10)
  EVout[[i]]<-testt
  print(i)
}


EVzero<-EVfive<-EVten<-EVtwenty<-array(dim=c(195,nyears,450000))
for(i in 1:195){
  EVzero[i,,]<-do.call(cbind, EVout[[i]]$EV0)
  EVfive[i,,]<-do.call(cbind, EVout[[i]]$EV5)
  EVten[i,,]<-do.call(cbind, EVout[[i]]$EV10)
  EVtwenty[i,,]<-do.call(cbind, EVout[[i]]$EV20)
}


EV0summary<-EV5summary<-EV10summary<-EV20summary<-array(dim=c(195,26,6))
for(i in 1:195){
  EV0summary[i,,1]<-apply(EVzero[i,,],1,mean)
  EV0summary[i,,2]<-apply(EVzero[i,,],1,quantile, c(0.5))
  EV0summary[i,,3]<-apply(EVzero[i,,],1,quantile, c(0.025))
  EV0summary[i,,4]<-apply(EVzero[i,,],1,quantile, c(0.975))
  EV0summary[i,,5]<-apply(EVzero[i,,],1,min)
  EV0summary[i,,6]<-apply(EVzero[i,,],1,max)
  
  EV5summary[i,,1]<-apply(EVfive[i,,],1,mean)
  EV5summary[i,,2]<-apply(EVfive[i,,],1,quantile, c(0.5))
  EV5summary[i,,3]<-apply(EVfive[i,,],1,quantile, c(0.025))
  EV5summary[i,,4]<-apply(EVfive[i,,],1,quantile, c(0.975))
  EV5summary[i,,5]<-apply(EVfive[i,,],1,min)
  EV5summary[i,,6]<-apply(EVfive[i,,],1,max)
  
  EV10summary[i,,1]<-apply(EVten[i,,],1,mean)
  EV10summary[i,,2]<-apply(EVten[i,,],1,quantile, c(0.5))
  EV10summary[i,,3]<-apply(EVten[i,,],1,quantile, c(0.025))
  EV10summary[i,,4]<-apply(EVten[i,,],1,quantile, c(0.975))
  EV10summary[i,,5]<-apply(EVten[i,,],1,min)
  EV10summary[i,,6]<-apply(EVten[i,,],1,max)
  
  EV20summary[i,,1]<-apply(EVtwenty[i,,],1,mean)
  EV20summary[i,,2]<-apply(EVtwenty[i,,],1,quantile, c(0.5))
  EV20summary[i,,3]<-apply(EVtwenty[i,,],1,quantile, c(0.025))
  EV20summary[i,,4]<-apply(EVtwenty[i,,],1,quantile, c(0.975))
  EV20summary[i,,5]<-apply(EVtwenty[i,,],1,min)
  EV20summary[i,,6]<-apply(EVtwenty[i,,],1,max)
}


saveRDS(EV0summary, here("results/No Movement/EV0summary.RDS"))
saveRDS(EV5summary, here("results/No Movement/EV5summary.RDS"))
saveRDS(EV10summary, here("results/No Movement/EV10summary.RDS"))
saveRDS(EV20summary, here("results/No Movement/EV20summary.RDS"))

#########
#for status Quo

simReps<-seq(1,10,by=1)

nyears<-26
temp<-NULL

EV0temp<-EV5temp<-EV10temp<-EV20temp<-array(dim=c(26,45000))

EV0<-EV5<-EV10<-EV20<-NULL

for(j in 1:length(simReps)){
  temp<-readRDS(here(paste0("results/No Movement/Output/StatusQuo_",j,".RDS")))
  
  #for(s in 1:9){
  for(t in 1:nyears){
    for(k in 1:45000){
      tots<-temp$COUNT_NadM[1:9,t,k]+temp$COUNT_NadF[1:9,t,k]+temp$COUNT_N1M[1:9,t,k]+temp$COUNT_N1F[1:9,t,k]
      EV0temp[t,k]<-length(which(tots>0))
      EV5temp[t,k]<-length(which(tots>5))
      EV10temp[t,k]<-length(which(tots>10))
      EV20temp[t,k]<-length(which(tots>20))
    }
  }
  EV0[[j]]<-EV0temp
  EV5[[j]]<-EV5temp
  EV10[[j]]<-EV10temp
  EV20[[j]]<-EV20temp
  # }
}


EVzero<-do.call(cbind, EV0)
EVfive<-do.call(cbind, EV5)
EVten<-do.call(cbind, EV10)
EVtwenty<-do.call(cbind, EV20)

EV0summary<-EV5summary<-EV10summary<-EV20summary<-array(dim=c(26,6))

EV0summary[,1]<-apply(EVzero,1,mean)
EV0summary[,2]<-apply(EVzero,1,quantile, c(0.5))
EV0summary[,3]<-apply(EVzero,1,quantile, c(0.025))
EV0summary[,4]<-apply(EVzero,1,quantile, c(0.975))
EV0summary[,5]<-apply(EVzero,1,min)
EV0summary[,6]<-apply(EVzero,1,max)

EV5summary[,1]<-apply(EVfive,1,mean)
EV5summary[,2]<-apply(EVfive,1,quantile, c(0.5))
EV5summary[,3]<-apply(EVfive,1,quantile, c(0.025))
EV5summary[,4]<-apply(EVfive,1,quantile, c(0.975))
EV5summary[,5]<-apply(EVfive,1,min)
EV5summary[,6]<-apply(EVfive,1,max)

EV10summary[,1]<-apply(EVten,1,mean)
EV10summary[,2]<-apply(EVten,1,quantile, c(0.5))
EV10summary[,3]<-apply(EVten,1,quantile, c(0.025))
EV10summary[,4]<-apply(EVten,1,quantile, c(0.975))
EV10summary[,5]<-apply(EVten,1,min)
EV10summary[,6]<-apply(EVten,1,max)

EV20summary[,1]<-apply(EVtwenty,1,mean)
EV20summary[,2]<-apply(EVtwenty,1,quantile, c(0.5))
EV20summary[,3]<-apply(EVtwenty,1,quantile, c(0.025))
EV20summary[,4]<-apply(EVtwenty,1,quantile, c(0.975))
EV20summary[,5]<-apply(EVtwenty,1,min)
EV20summary[,6]<-apply(EVtwenty,1,max)


saveRDS(EV0summary, here("results/No Movement/EV0summarySQ.RDS"))
saveRDS(EV5summary, here("results/No Movement/EV5summarySQ.RDS"))
saveRDS(EV10summary, here("results/No Movement/EV10summarySQ.RDS"))
saveRDS(EV20summary, here("results/No Movement/EV20summarySQ.RDS"))

