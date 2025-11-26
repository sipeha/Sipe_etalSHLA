library(here)
library(tidyr)
library(dplyr)
   
source(here("scripts", "Elicitation","Phase 1", "Functions for summarized results.R")) 
part1<-read.csv(file=here::here("data/Elicitation/Phase 1/Part 1.csv"))[,-1]



for(i in 1:length(part1$Conf)){
  if(part1$Conf[i]>1){
    part1$Conf[i]<-part1$Conf[i]/100
  }else{
    part1$Conf[i]<-part1$Conf[i]
  }
}


hyperparamfn<-function(parameter, prob){
  if(prob==T){
  P1list<-list(E1=part1 %>% filter(part1$Expert.Code=="Expert 1" & part1$Parameter==parameter &
                                     part1$Round=="Round 2"),
               E2=part1 %>% filter(part1$Expert.Code=="Expert 2" & part1$Parameter==parameter &
                                     part1$Round=="Round 2"),
               E3=part1 %>% filter(part1$Expert.Code=="Expert 3" & part1$Parameter==parameter &
                                     part1$Round=="Round 2"),
               E4=part1 %>% filter(part1$Expert.Code=="Expert 4" & part1$Parameter==parameter &
                                     part1$Round=="Round 2"))
  paramout<-makerands12(P1list, nalts=length(P1list$E1[,1]), num_ex=4)
  out<-as.data.frame(cbind(expert=rep(colnames(paramout$alphamat), each=length(paramout$alphamat[,1])), 
                           alpha=melt(paramout$alphamat)[,2],
                           beta=melt(paramout$betamat)[,2], 
                           parameter=rep(parameter,(length(paramout$alphamat[1,])*length(paramout$alphamat[,1]))),
                           site=rep(rownames(paramout$alphamat), length(paramout$alphamat[1,])), 
                           dist=rep("Beta", (length(paramout$alphamat[1,])*length(paramout$alphamat[,1])))))
  }else{
    P1list<-list(E1=part1 %>% filter(part1$Expert.Code=="Expert 1" & part1$Parameter==parameter &
                                       part1$Round=="Round 2"),
                 E2=part1 %>% filter(part1$Expert.Code=="Expert 2" & part1$Parameter==parameter &
                                       part1$Round=="Round 2"),
                 E3=part1 %>% filter(part1$Expert.Code=="Expert 3" & part1$Parameter==parameter &
                                       part1$Round=="Round 2"),
                 E4=part1 %>% filter(part1$Expert.Code=="Expert 4" & part1$Parameter==parameter &
                                       part1$Round=="Round 2"))
    paramout<-makerands12_gamma(P1list, nalts=length(P1list$E1[,1]), num_ex=4)
    out<-as.data.frame(cbind(expert=rep(colnames(paramout$alphamat), each=length(paramout$alphamat[,1])), 
                             alpha=melt(paramout$alphamat)[,2],
                             beta=melt(paramout$betamat)[,2], 
                             parameter=rep(parameter,(length(paramout$alphamat[1,])*length(paramout$alphamat[,1]))),
                             site=rep(rownames(paramout$alphamat), length(paramout$alphamat[1,])), 
                             dist=rep("Gamma", (length(paramout$alphamat[1,])*length(paramout$alphamat[,1])))))
  }

  return(out)
}

adsurv<-hyperparamfn("Adult Survival", prob=T)
jvsurv<-hyperparamfn("Juvenile Survival", prob=T)
nestsuccess<-hyperparamfn("Nest Success", prob=T)  
nestPpair<-hyperparamfn("Nests per pair", prob=F)  
flPnest<-hyperparamfn("Fledglings per nest", prob=F)  
protsuit<-hyperparamfn("Proportion Suitable", prob=T)  
protOver<-hyperparamfn("Proportion Overlap", prob=F)


hyperparamDF<-rbind(adsurv, jvsurv, nestsuccess, nestPpair, 
                    flPnest, protsuit, protOver)
      
write.csv(hyperparamDF, here("data", "Elicitation","Phase 1","hyperparams part1.csv"))




