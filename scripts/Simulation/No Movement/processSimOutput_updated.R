library(here)


allRuns<-read.csv(here("scripts/Simulation_updated/alls2.csv"))


simReps<-seq(1,10,by=1)

nyears<-26

alloutpersist<-allMalemat<-allFemalemat<-allTotsAds<-NULL
sitearrayPersist<-array(dim=c(195,10,10,nyears))
sitelevelMMtemp<-sitelevelFMtemp<-siteleveltotaltemp<-array(dim=c(195,10,10,nyears,45000))#i,j,s
sitelevelMM<-sitelevelFM<-siteleveltotal<-array(dim=c(195,10,4,nyears))
sitelevelpersistout<-array(dim=c(195,10,4,nyears))

processFN<-function(scen, sims){
  i<-scen
  #j<-repli
  # s<-site
  # t<-year
  extemp<-array(dim=c(10,10,26))
  persist<-NULL
  MaleMattemp<-FemaleMattemp<-TotAds<-NULL
  
  for(j in 1:sims){
    temp2<-readRDS(here(paste0("results/No Movement/Output/",allRuns$sites[i],"_",
                               allRuns$strats[i],"_",allRuns$maxIND[i],"_",i,"_",simReps[j],".RDS")))
    
    
    for(s in 1:10){
      for(t in 1:nyears){
        extemp[j,s,t]<-length(which((temp2$COUNT_NadM[s,t,]+temp2$COUNT_NadF[s,t,]+temp2$COUNT_N1F[s,t,]+
                                       temp2$COUNT_N1M[s,t,])>0))/45000
      }
    }
    persist[[j]]<-extemp[j,,]
    
    
    TotAds[[j]]<-temp2$COUNT_NadM+temp2$COUNT_N1M+temp2$COUNT_NadF+temp2$COUNT_N1F
    MaleMattemp[[j]]<-temp2$COUNT_NadM+temp2$COUNT_N1M
    FemaleMattemp[[j]]<-temp2$COUNT_NadF+temp2$COUNT_N1F
  }
  out<-list(persist=persist,
          MaleMattemp=MaleMattemp,
           FemaleMattemp=FemaleMattemp,
           TotAds=TotAds)
  return(out)
}



for(i in 1:length(allRuns[,1])){
  
  testt<-processFN(scen=i, sims=10)
  
  alloutpersist[[i]]<-testt$persist
  allMalemat[[i]]<-testt$MaleMattemp
  allFemalemat[[i]]<-testt$FemaleMattemp
  allTotsAds[[i]]<-testt$TotAds
  print(i)
  
}


for(i in 1:length(allRuns[,1])){
  for(j in 1:length(simReps)){
    for(s in 1:10){
      sitearrayPersist[i,j,s,]<-alloutpersist[[i]][[j]][s,]
    }
  }
}

for(i in 1:length(allRuns[,1])){
  for(s in 1:10){
    sitelevelpersistout[i,s,,]<-rbind(apply(sitearrayPersist[i,,s,],2,quantile, c(0.05), na.rm=T),
                                      apply(sitearrayPersist[i,,s,],2,mean),
                                      apply(sitearrayPersist[i,,s,],2,median),
                                      apply(sitearrayPersist[i,,s,],2,quantile,c(0.95),na.rm=T))
  }
}

saveRDS(sitelevelpersistout, file(here("results/No Movement/PersistenceSum.RDS")))

sitelevelMMlist<-NULL
sitelevelMMtemp<-array(dim=c(10,10,26,45000))



for(i in 1:length(allRuns[,1])){
  for(j in 1:length(simReps)){
    for(s in 1:10){
      sitelevelMMtemp[j,s,,]<-allMalemat[[i]][[j]][s,,]

    }
  }
  templist<-sitelevelMMtemp
  for(s in 1:10){
    sitelevelMM[i,s,,]<-rbind(apply(templist[,s,,],2,quantile,c(0.05),na.rm=T),
                              apply(templist[,s,,],2,mean,na.rm=T),
                              apply(templist[,s,,],2,median,na.rm=T),
                              apply(templist[,s,,],2,quantile,c(0.95),na.rm=T))
  }
}

saveRDS(sitelevelMM, file(here("results/No Movement/MalesSum.RDS")))

sitelevelFMlist<-NULL
sitelevelFMtemp<-array(dim=c(10,10,26,45000))

for(i in 1:length(allRuns[,1])){
  for(j in 1:length(simReps)){
    for(s in 1:10){
      sitelevelFMtemp[j,s,,]<-allFemalemat[[i]][[j]][s,,]

    }
  }
  templist<-sitelevelFMtemp
  for(s in 1:10){
    sitelevelFM[i,s,,]<-rbind(apply(templist[,s,,],2,quantile,c(0.05),na.rm=T),
                              apply(templist[,s,,],2,mean,na.rm=T),
                              apply(templist[,s,,],2,median,na.rm=T),
                              apply(templist[,s,,],2,quantile,c(0.95),na.rm=T))
  }
}

saveRDS(sitelevelFM, file(here("results/No Movement/FemalesSum.RDS")))

sitelevelTotlist<-NULL
sitelevelTottemp<-array(dim=c(10,10,26,45000))

for(i in 1:length(allRuns[,1])){
  for(j in 1:length(simReps)){
    for(s in 1:10){
      sitelevelTottemp[j,s,,]<-allTotsAds[[i]][[j]][s,,]
    }
  }
  templist<-sitelevelTottemp
  for(s in 1:10){
    siteleveltotal[i,s,,]<-rbind(apply(templist[,s,,],2,quantile,c(0.05),na.rm=T),
                                 apply(templist[,s,,],2,mean,na.rm=T),
                                 apply(templist[,s,,],2,median,na.rm=T),
                                 apply(templist[,s,,],2,quantile,c(0.95),na.rm=T))
  }
}






saveRDS(siteleveltotal, file(here("results/No Movement/TotSums.RDS")))



SQmulti<-readRDS(here("results/No Movement/Output/StatusQuo_1.RDS"))

simReps<-seq(1,10,by=1)

nyears<-26
temp<-NULL
MaleMat<-FemaleMat<-totalmat<-NULL
extemp<-array(dim=c(10,9,nyears))
persistarray<-NULL
SQallout<-NULL


SQmalearraytemp<-SQfemalearraytemp<-SQtotalarraytemp<-array(dim=c(10,10,26,45000))
SQmalearray<-SQfemalearray<-SQtotalarray<-array(dim=c(10,4,26))


for(j in 1:length(simReps)){
  temp<-readRDS(here(paste0("results/No Movement/Output/StatusQuo_",j,".RDS")))
  
  for(s in 1:9){
    for(t in 1:nyears){
      extemp[j,s,t]<-length(which((temp$COUNT_NadM[s,t,]+temp$COUNT_NadF[s,t,]+temp$COUNT_N1F[s,t,]+
                                     temp$COUNT_N1M[s,t,])>0))/45000
    }
    SQmalearraytemp[j,,,]<-temp$COUNT_NadM+temp$COUNT_N1M
    SQfemalearraytemp[j,,,]<-temp$COUNT_N1F+temp$COUNT_NadF
    SQtotalarraytemp[j,,,]<-temp$COUNT_NadM+temp$COUNT_N1M+temp$COUNT_N1F+temp$COUNT_NadF
  }
}


for(s in 1:9){
  SQmalearray[s,,]<-rbind(apply(SQmalearraytemp[,s,,], 2, quantile, c(0.05), na.rm=T),
                          apply(SQmalearraytemp[,s,,], 2, mean, na.rm=T),
                          apply(SQmalearraytemp[,s,,], 2, median, na.rm=T),
                          apply(SQmalearraytemp[,s,,], 2, quantile, c(0.95), na.rm=T))
  SQfemalearray[s,,]<-rbind(apply(SQfemalearraytemp[,s,,], 2, quantile, c(0.05), na.rm=T),
                            apply(SQfemalearraytemp[,s,,], 2, mean, na.rm=T),
                            apply(SQfemalearraytemp[,s,,], 2, median, na.rm=T),
                            apply(SQfemalearraytemp[,s,,], 2, quantile, c(0.95), na.rm=T))
  SQtotalarray[s,,]<-rbind(apply(SQtotalarraytemp[,s,,], 2, quantile, c(0.05), na.rm=T),
                           apply(SQtotalarraytemp[,s,,], 2, mean, na.rm=T),
                           apply(SQtotalarraytemp[,s,,], 2, median, na.rm=T),
                           apply(SQtotalarraytemp[,s,,], 2, quantile, c(0.95), na.rm=T))
  
  persistarray[[s]]<-rbind(apply(extemp[,s,],2,quantile, c(0.05), na.rm=T),
                           apply(extemp[,s,],2,mean, na.rm=T),
                           apply(extemp[,s,],2, median, na.rm=T),
                           apply(extemp[,s,],2,quantile, c(0.95),na.rm=T))
}


SQpersistarray<-persistarray

saveRDS(SQmalearray, file(here("results/No Movement/SQmalearray.RDS")))
saveRDS(SQfemalearray, file(here("results/No Movement/SQfemalearray.RDS")))
saveRDS(SQtotalarray, file(here("results/No Movement/SQtotalarray.RDS")))
saveRDS(SQpersistarray, file(here("results/No Movement/SQpersistarray.RDS")))
