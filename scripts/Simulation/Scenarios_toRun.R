library(here)

sites<-c("Mima Mounds", "Glacial Heritage", "Scatter Creek",
         "Violet Prairie", "West Rocky")
strats<-c("ABPonly", "ADYonly", "INDonly",
          "ABP+IND", "ABP+ADY","ADY+IND",
          "ABP+ADY+IND")
maxIND<-c(50,100,150)
Aady<-c("Alternative 2", "Alternative 3")
Aabp<-c("Alternative 7")
Aind<-c("Alternative 8", "Alternative 9")
alls<-expand.grid(sites, strats, maxIND[2:3], Aabp,Aady,Aind)
alls<-rbind(alls, expand.grid(sites, strats[1:3], maxIND[1],Aabp,Aady,Aind))


alls$ABPnum<-0
alls$ADYnum<-0
alls$INDnum<-0

colnames(alls)<-c("sites","strats","maxIND",
                  "ABPalt","ADYalt","INDalt","ABPnum","ADYnum","INDnum")

alls$INDnum[which(alls$strats=="INDonly")]<-10
alls$ABPnum[which(alls$strats=="ABPonly")]<-7
alls$ADYnum[which(alls$strats=="ADYonly")]<-7

alls$INDnum[which(alls$strats=="ABP+IND")]<-10
alls$ABPnum[which(alls$strats=="ABP+IND")]<-7

alls$INDnum[which(alls$strats=="ADY+IND")]<-10
alls$ADYnum[which(alls$strats=="ADY+IND")]<-7

alls$ABPnum[which(alls$strats=="ABP+ADY")]<-7
alls$ADYnum[which(alls$strats=="ABP+ADY")]<-7


alls$ABPnum[which(alls$strats=="ABP+ADY+IND")]<-3
alls$ADYnum[which(alls$strats=="ABP+ADY+IND")]<-4
alls$INDnum[which(alls$strats=="ABP+ADY+IND")]<-5


alls[which(alls$strats=="ABPonly"),c(5,6)]<-NA
alls[which(alls$strats=="ADYonly"),c(4,6)]<-NA
alls[which(alls$strats=="INDonly"),c(4,5)]<-NA

alls[which(alls$strats=="ABP+ADY"),6]<-NA
alls[which(alls$strats=="ABP+IND"),5]<-NA
alls[which(alls$strats=="ADY+IND"),4]<-NA

alls2<-alls[!duplicated(alls),]
write.csv(alls2, here("scripts/Simulation_updated/alls2.csv"))