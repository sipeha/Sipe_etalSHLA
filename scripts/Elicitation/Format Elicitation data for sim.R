library(here); library(dplyr)

source(here("scripts/Elicitation/Functions for Format.R"))

#load in alternative release data
#TODO:
RelData<-read.csv(here("data/Elicitation/Phase 2/Round 2.csv"))
#load in release site params data
Params<-read.csv("data/Elicitation/Phase 1/Part 1.csv")

Params<-Params[which(Params$Round=="Round 2"),]


xx<-which(Params$Conf>1)
Params$Conf[xx]<-Params$Conf[xx]/100


#combine the two data frames, so there is just one
SHLAparams<-data.frame(Expert=c(Params$Expert.Code, RelData$Expert),
                       Parameter=c(Params$Parameter, RelData$Parameter),
                       Site=c(Params$Site, c(rep("All", length(RelData$X)))),
                       Alternative=c(c(rep("All", length(Params$Expert))), RelData$Alternative),
                       Min=c(Params$Min, RelData$Min),
                       Best=c(Params$Best, RelData$Best),
                       Max=c(Params$Max, RelData$Max),
                       Conf=c(Params$Conf, RelData$Conf)
)


#this needs to be changed to include Dispersal c1, Dipsersal c2
betaparams<-c("Adult Survival", "Juvenile Survival", "Nest Success", "Nests per pair",
              "Fledglings per nest", "Porportion Suitable", "Proportion Overlap", #overlap is not beta
              "Dispersal (a)", "Dispersal (b)", "Dispersal (c1)","Dispersal (c2)", "Dispersal (d)",
              "Adult Survival (a)", "Adult Survival (b)", "Hatch-year Survival (a)", "Hatch-year Survival (b)",
              "Fecundity (a)", "Fecundity (b)", "Fecundity (c)", "Fecundity (d)", "Fecundity (e)")
gammaparams<-c("Nests per pair","Fledglings per nest", "Proportion Overlap") #overlap is not beta

alphas<-betas<-dist<-numeric(length(SHLAparams$Expert))
SHLAparams<-cbind(SHLAparams, alphas, betas, dist)

SHLAparams$dist<-"beta"
SHLAparams$dist[SHLAparams$Parameter==gammaparams[1]]<-"gamma"
SHLAparams$dist[SHLAparams$Parameter==gammaparams[2]]<-"gamma"
SHLAparams$dist[SHLAparams$Parameter==gammaparams[3]]<-"gamma"


for(i in 1:length(SHLAparams$Expert)){
  if(SHLAparams$dist[i]=="beta"){
    temp<-getparams(prob=T, paramvect=as.numeric(SHLAparams[i,5:8]))
    SHLAparams$alphas[i]<-temp$alpha
    SHLAparams$betas[i]<-temp$beta
  }else if (SHLAparams$dist[i]=="gamma"){
    temp<-getparams(prob=F, paramvect=as.numeric(SHLAparams[i,5:8]))
    SHLAparams$alphas[i]<-temp$alpha
    SHLAparams$betas[i]<-temp$beta
  }
}


write.csv(SHLAparams, here("data/Simulation/SHLAparams.csv"))
