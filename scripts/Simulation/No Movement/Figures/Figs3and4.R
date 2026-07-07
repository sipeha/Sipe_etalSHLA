
library(here)
library(ggplot2)
library(dplyr)


allRuns<-read.csv(here("scripts/Simulation/No Movement/alls2.csv"))
AllRe<-NULL
for(i in 1:10){
  temp<-readRDS(here(paste0("results/No Movement/For MetaPop/Glacial Heritage_ADYonly_150_42_",i,".RDS")))
  AllRe[[i]]<-temp$COUNT_N1F+temp$COUNT_N1M+temp$COUNT_NadM+temp$COUNT_NadF
}

byyear<-array(dim=c(10,10,26,45000))
for(i in 1:10){
  for(t in 1:26){
    byyear[i,,t,]<-AllRe[[i]][,t,]
  }
}

sitetotals<-array(dim=c(10,26,45000))
for(i in 1:10){
  for(t in 1:26){
    sitetotals[i,t,]<-apply(byyear[i,,t,], 2,sum, na.rm=T)
  }
}

sumyear<-data.frame(year=1:26)
for(t in 1:26){
  sumyear$mean[t]<-mean(sitetotals[,t,], na.rm=T)
  sumyear$median[t]<-median(sitetotals[,t,], na.rm=T)
  sumyear$lci[t]<-quantile(sitetotals[,t,],c(0.025), na.rm=T)
  sumyear$uci[t]<-quantile(sitetotals[,t,],c(0.975), na.rm=T)
  sumyear$persist[t]<-length(which(sitetotals[,t,]>0))/length(sitetotals[,t,])
}

rm(list=c("temp","byyear", "AllRe"))
##########
#SQ
AllSQ<-NULL
for(i in 1:10){
  temp<-readRDS(here(paste0("results/No Movement/For MetaPop/StatusQuo_",i,".RDS")))
  AllSQ[[i]]<-temp$COUNT_N1F+temp$COUNT_N1M+temp$COUNT_NadM+temp$COUNT_NadF
}

byyearSQ<-array(dim=c(10,10,26,(45000)))
for(i in 1:10){
  for(t in 1:26){
    byyearSQ[i,,t,]<-AllSQ[[i]][,t,]
  }
}

sitetotalsSQ<-array(dim=c(10,26,45000))
for(i in 1:10){
  for(t in 1:26){
    sitetotalsSQ[i,t,]<-apply(byyearSQ[i,,t,], 2,sum, na.rm=T)
  }
}

sumyearSQ<-data.frame(year=1:26)
for(t in 1:26){
  sumyearSQ$mean[t]<-mean(sitetotalsSQ[,t,], na.rm=T)
  sumyearSQ$median[t]<-median(sitetotalsSQ[,t,], na.rm=T)
  sumyearSQ$lci[t]<-quantile(sitetotalsSQ[,t,],c(0.025), na.rm=T)
  sumyearSQ$uci[t]<-quantile(sitetotalsSQ[,t,],c(0.975), na.rm=T)
  sumyearSQ$persist[t]<-length(which(sitetotalsSQ[,t,]>0))/length(sitetotalsSQ[,t,])
}


rm(list=c("temp","byyearSQ", "AllSQ"))
#together

sumyear$AL<-"With Reintroduction"
sumyearSQ$AL<-"Without Reintroduction"
bothbyyear<-rbind(sumyear, sumyearSQ)

bothbyyear<-bothbyyear %>% filter(year<=20)

BOTHAB<-ggplot(bothbyyear, aes(x=year, y=mean, color=AL))+
  facet_grid(~AL)+
  geom_line(linewidth=1)+
  geom_ribbon(data=bothbyyear, aes(min=lci, max=uci, fill=AL), 
              alpha=0.2, linetype=2, linewidth=0.5)+
  xlab("Year")+
  ylab("Adult Abundance")+
  #labs(title="a)")+
  scale_color_manual(name="AL", 
                     values=c("#785EF0", "#FE6100")
  )+
  scale_fill_manual(name="AL",
                    values=c("#785EF0", "#FE6100")
  )+
  theme_bw()+
  theme(legend.position="none",
        strip.text=element_text(size=12),
        text=element_text(size=12))

BOTHAB

###########
#persistence
###########
BOTHP<-ggplot(bothbyyear, aes(x=year, y=persist, color=AL))+
  facet_grid(~AL)+
  geom_line(linewidth=1)+
  xlab("Year")+
  ylab("Probability of persistence")+
  #labs(title="b)")+
  scale_color_manual(name="AL", 
                     values=c("#785EF0", "#FE6100")
  )+
  theme_bw()+ylim(c(0.8,1))+
  theme(legend.position="none",
        strip.text=element_text(size=12),
        text=element_text(size=12))

BOTHP


#with ev: 

EV0 <- readRDS(here("results/No Movement/EV0summary.RDS"))
EV5 <- readRDS(here("results/No Movement/EV5summary.RDS"))
EV10 <- readRDS(here("results/No Movement/EV10summary.RDS"))
EV20 <- readRDS(here("results/No Movement/EV20summary.RDS"))
EV0SQ <- readRDS(here("results/No Movement/EV0summarySQ.RDS"))
EV5SQ <- readRDS(here("results/No Movement/EV5summarySQ.RDS"))
EV10SQ <- readRDS(here("results/No Movement/EV10summarySQ.RDS"))
EV20SQ <- readRDS(here("results/No Movement/EV20summarySQ.RDS"))



allRuns<-read.csv(here("scripts/Simulation/No Movement/alls2.csv"))

TotDF<-data.frame(site=rep(allRuns$sites, times=26), 
                  strat=rep(allRuns$strats, times=26),
                  maxInd=rep(allRuns$maxIND, times=26),
                  ABPalt=rep(allRuns$ABPalt, times=26),
                  ADYalt=rep(allRuns$ADYalt, times=26),
                  INDalt=rep(allRuns$INDalt, times=26),
                  ABPnum=rep(allRuns$ABPnum, times=26),
                  ADYnum=rep(allRuns$ADYnum, times=26),
                  INDnum=rep(allRuns$INDnum, times=26),
                  meanEV0=c(EV0[,,1]),
                  medEV0=c(EV0[,,2]),
                  lowerQEV0=c(EV0[,,3]),
                  upperQEV0=c(EV0[,,4]),
                  # minEV0=c(EV0[,,5]),
                  # maxEV0=c(EV0[,,6]),
                  meanEV5=c(EV5[,,1]),
                  medEV5=c(EV5[,,2]),
                  lowerQEV5=c(EV5[,,3]),
                  upperQEV5=c(EV5[,,4]),
                  # minEV5=c(EV5[,,5]),
                  # maxEV5=c(EV5[,,6]),
                  meanEV10=c(EV10[,,1]),
                  medEV10=c(EV10[,,2]),
                  lowerQEV10=c(EV10[,,3]),
                  upperQEV10=c(EV10[,,4]),
                  # minEV10=c(EV10[,,5]),
                  # maxEV10=c(EV10[,,6]),
                  meanEV20=c(EV20[,,1]),
                  medEV20=c(EV20[,,2]),
                  lowerQEV20=c(EV20[,,3]),
                  upperQEV20=c(EV20[,,4]),
                  # minEV20=c(EV20[,,5]),
                  # maxEV20=c(EV20[,,6]),
                  years=rep(seq(1,26,by=1), each=195))

TotDFSQ<-data.frame(site=rep("Occupied Sites", times=26), 
                    strat=rep("Status Quo", times=26),
                    maxInd=rep("0", times=26),
                    meanEV0=c(EV0SQ[,1]),
                    medEV0=c(EV0SQ[,2]),
                    lowerQEV0=c(EV0SQ[,3]),
                    upperQEV0=c(EV0SQ[,4]),
                    #minEV0=c(EV0SQ[,5]),
                    #maxEV0=c(EV0SQ[,6]),
                    meanEV5=c(EV5SQ[,1]),
                    medEV5=c(EV5SQ[,2]),
                    lowerQEV5=c(EV5SQ[,3]),
                    upperQEV5=c(EV5SQ[,4]),
                    #minEV5=c(EV5SQ[,5]),
                    #maxEV5=c(EV5SQ[,6]),
                    meanEV10=c(EV10SQ[,1]),
                    medEV10=c(EV10SQ[,2]),
                    lowerQEV10=c(EV10SQ[,3]),
                    upperQEV10=c(EV10SQ[,4]),
                    #minEV10=c(EV10SQ[,5]),
                    #maxEV10=c(EV10SQ[,6]),
                    meanEV20=c(EV20SQ[,1]),
                    medEV20=c(EV20SQ[,2]),
                    lowerQEV20=c(EV20SQ[,3]),
                    upperQEV20=c(EV20SQ[,4]),
                    #minEV20=c(EV20SQ[,5]),
                    #maxEV20=c(EV20SQ[,6]),
                    years=rep(seq(1,26,by=1)))

TotDF<-TotDF[-which(TotDF$ADYalt=="Alternative 3"),]
TotDF<-TotDF[-which(TotDF$INDalt=="Alternative 8"),]



TotDF$maxInd<-factor(TotDF$maxInd)
TotDF$strat<-factor(TotDF$strat, levels=c("ABPonly", "ADYonly","INDonly",
                                          "ABP+ADY", "ABP+IND", "ADY+IND",
                                          "ABP+ADY+IND"))
#make appendix figures for each EV for all alts, except SQ

TotDF20<-TotDF %>% filter(years<=20)
# 
# Tot20<-ggplot(TotDF20, aes(x=years, y=meanEV20, color=maxInd))+
#   facet_grid(site~strat, scales="free")+
#   geom_ribbon(data=TotDF20, aes(min=lowerQEV20, max=upperQEV20, fill=maxInd),
#               alpha=0.2, linetype=2, linewidth=0.5)+
#   geom_line(linewidth=1, position=position_dodge(width=1))+ylim(c(0,10))+
#   xlab("Year")+ylab("Expected number of breeding sites")+
#   scale_color_manual(name="Total SHLA released",
#                      values=c("#DC267F", "#FE6100", "#648FFF")
#   )+
#   scale_fill_manual(name="Total SHLA released",
#                     values=c( "#DC267F", "#FE6100", "#648FFF")
#   )+
#   theme(strip.text=element_text(size=7))+theme_bw()


# temp<-TotDF20 %>% filter(years==20)
# 
# ggplot(TotDFSQ, aes(x=years, y=meanEV20, color=maxInd))+
#   #facet_grid(site~strat, scales="free")+
#   geom_ribbon(data=TotDFSQ, aes(min=lowerQEV20, max=upperQEV20, fill=maxInd), 
#               alpha=0.2)+
#   geom_line()+ylim(c(0,10))+theme_bw()
#Make a figure showing all: 
TotDF2<-TotDF %>% select(-c("ABPalt","ADYalt","INDalt","ABPnum","ADYnum",    
                            "INDnum")) %>% filter(years<=20)
alltotEV<-rbind(TotDF2, TotDFSQ)
alltotEV$maxInd<-factor(alltotEV$maxInd, c("0","50","100","150"))
alltotEV$strat<-factor(alltotEV$strat, c("Status Quo", "ABPonly", "ADYonly","INDonly",
                                         "ABP+ADY", "ABP+IND", "ADY+IND",
                                         "ABP+ADY+IND"))
alltotEV <- alltotEV %>% filter(years <=20)


#try overlaying alts with SQ
TotDFSQ2<-TotDFSQ %>% select(-c(site, strat)) %>% filter(years<=20)


TotDFSQ2$maxInd<-as.factor(TotDFSQ2$maxInd)
library(forcats)
TotDFSQ2$maxInd <- fct_recode(
  TotDFSQ2$maxInd,
  "0 (Status Quo)" = "0"
)

TotDFSQ2$movement<-"No"


TotDF20$movement<-"None"



Figure1rev<-ggplot(TotDF20, aes(x=years, y=meanEV20, color=maxInd))+
  facet_grid(site~strat, scales="free")+
  geom_ribbon(data=TotDFSQ2, aes(min=lowerQEV20, max=upperQEV20, color=maxInd), 
              alpha=0.2,linetype=2, linewidth=0.5)+
  geom_line(data=TotDFSQ2, aes(x=years, y=meanEV20, color=maxInd), linewidth=1, linetype=2)+
  geom_ribbon(data=TotDF20, aes(min=lowerQEV20, max=upperQEV20, fill=maxInd), 
              alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1, position=position_dodge(width=1))+ylim(c(0,10))+
  xlab("Year")+ylab("Expected number of breeding sites")+
  scale_color_manual(name="Total SHLA released", 
                     values=c("0 (Status Quo)"="black",
                              "50"="#DC267F","100"="#FE6100","150"="#648FFF")
  )+
  scale_fill_manual(name="Total SHLA released",
                    values=c("0 (Status Quo)"="black",
                             "50"="#DC267F","100"="#FE6100","150"="#648FFF")
  )+guides(fill="none")+
  theme(strip.text=element_text(size=8))+theme_bw()

ggsave(Figure1rev, filename = here("Figures/No Movement/Fig 3.png"),  bg = "white",
       width = 10, height = 8, dpi = 300, units = "in", device='png')


#one figure with varing EVs for best alt and SQ
Alt<-TotDF %>% filter(strat=="ADYonly",
                      maxInd==150,site=="Glacial Heritage",
                      ADYalt=="Alternative 2") %>%
  select(-c(ABPalt, ADYalt, INDalt, ABPnum, ADYnum, INDnum))
Alt

TotDF$AL<-"With Reintroduction"
TotDFSQ$AL<-"Without Reintroduction"
Alt$AL<-"With Reintroduction"

library(dplyr)
library(tidyr)

allEV <- bind_rows(Alt, TotDFSQ)



allEVbetter <- allEV %>%
  pivot_longer(
    cols = matches("(meanEV|medEV|lowerQEV|upperQEV|minEV|maxEV)"),
    names_to = c(".value", "threshold"),
    names_pattern = "([A-Za-z]+)([0-9]+)"
  ) %>%
  mutate(
    EV = recode(
      threshold,
      "5" = "More than 5",
      "10" = "More than 10",
      "20" = "More than 20"
    ),
    EV = factor(EV,
                levels = c("More than 5",
                           "More than 10",
                           "More than 20"))
  ) %>%
  filter(!is.na(EV))

allEVbetter<-allEVbetter %>% filter(EV %in% c(
                                              "More than 10",
                                              "More than 20"))

ENB<-ggplot(allEVbetter, aes(x=years, y=meanEV, color=EV))+
  facet_grid(EV~AL)+
  geom_ribbon(data=allEVbetter, aes(min=lowerQEV, max=upperQEV, fill=EV), 
              alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1)+
  scale_color_manual(name="EV", 
                     values=c("#DC267F", "#FE6100", "#648FFF"),
                     limits=c("More than 5","More than 10","More than 20")
  )+
  scale_fill_manual(name="EV", 
                    values=c("#DC267F", "#FE6100", "#648FFF"),
                    limits=c("More than 5","More than 10","More than 20")
  )+guides(fill="none",
           color="none")+
  labs(x="Years", y="Expected number of breeding sites")+
  theme_bw()+
  theme(legend.position="none",
        strip.text=element_text(size=15),
        text=element_text(size=15))+
  scale_y_continuous(breaks = c(0, 2, 4, 6,8, 10))
ENB


allEVbetter<-allEVbetter %>% filter(years<=20)

allEV<-allEV %>% filter(years<=20)

ENB20<-ggplot(allEV, aes(x=years, y=meanEV20, color=AL))+
  facet_grid(~AL)+
  geom_ribbon(data=allEV, aes(min=lowerQEV20, max=upperQEV20, fill=AL), 
              alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1)+
  scale_color_manual(name="AL", 
                     values=c("#785EF0", "#FE6100"),
                     limits=c("With Reintroduction","Without Reintroduction")
  )+
  scale_fill_manual(name="AL", 
                    values=c("#785EF0", "#FE6100"),
                    limits=c("With Reintroduction","Without Reintroduction")
  )+guides(fill="none",
           color="none")+
  labs(x="Years", y="Expected number of breeding \n sites with >20 adults")+
  theme_bw()+
  theme(legend.position="none",
        strip.text=element_text(size=12),
        text=element_text(size=12))+
  scale_y_continuous(breaks = c(0, 2, 4, 6,8, 10))
ENB20


library(cowplot)

Metapop<-plot_grid(ENB20,BOTHAB, BOTHP, nrow=3, labels=c("a)","b)","c)"),
                   label_fontface="plain")
Metapop
#save it
ggsave(Metapop, filename = here("Figures/No Movement/Fig 4.png"),  bg = "white",
       width = 8, height = 9, dpi = 300, units = "in", device='png')


