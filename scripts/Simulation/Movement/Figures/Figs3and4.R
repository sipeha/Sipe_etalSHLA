
library(here)
library(ggplot2)
library(dplyr)


#update folders and locations

allRuns<-read.csv(here("scripts/Simulation/Movement/alls2.csv"))
AllRe<-NULL
simReps<-c(seq(1,5),seq(11,13),15,16)
for(i in 1:length(simReps)){
  temp<-readRDS(here(paste0("results/Movement/For Metapop/Glacial Heritage_ADYonly_150_42_",simReps[i],".RDS")))
  AllRe[[i]]<-temp$COUNT_N1F+temp$COUNT_N1M+temp$COUNT_NadM+temp$COUNT_NadF
}

byyear<-array(dim=c(10,10,24,45000))
for(i in 1:10){
  for(t in 1:24){
    byyear[i,,t,]<-AllRe[[i]][,t,]
  }
}

sitetotals<-array(dim=c(10,24,45000))
for(i in 1:10){
  for(t in 1:24){
    sitetotals[i,t,]<-apply(byyear[i,,t,], 2,sum, na.rm=T)
  }
}

sumyear<-data.frame(year=1:24)
for(t in 1:24){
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
  temp<-readRDS(here(paste0("results/Movement/For Metapop/StatusQuo_",i,".RDS")))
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
  theme_bw()+
  theme(legend.position="none",
        strip.text=element_text(size=12),
        text=element_text(size=12))

BOTHP

#####figure out
library(cowplot)

Metapop<-plot_grid(BOTHAB, BOTHP, nrow=2, labels=c("a)","b)"),
                   label_fontface="plain")
Metapop



#############
#Adult Abundance
#Reintroduction sites


#data frame for adult abundance reintroduction at each potential site 
TotDF<-data.frame(site=rep(allRuns$sites, times=24), 
                  strat=rep(allRuns$strats, times=24),
                  maxInd=rep(allRuns$maxIND, times=24),
                  ABPalt=rep(allRuns$ABPalt, times=24),
                  ADYalt=rep(allRuns$ADYalt, times=24),
                  INDalt=rep(allRuns$INDalt, times=24),
                  ABPnum=rep(allRuns$ABPnum, times=24),
                  ADYnum=rep(allRuns$ADYnum, times=24),
                  INDnum=rep(allRuns$INDnum, times=24),
                  meanTot=c(TotSums[,10,2,3:26]),
                  lowerQ=c(TotSums[,10,1, 3:26]),
                  upperQ=c(TotSums[,10,4,3:26]),
                  median=c(TotSums[,10,3,3:26]),
                  years=rep(seq(3,26,by=1), each=195))

#####
#data frame for population persistence for reintroduction at each potential site 

PerDF<-data.frame(site=rep(allRuns$sites, times=24), 
                  strat=rep(allRuns$strats, times=24),
                  maxInd=rep(allRuns$maxIND, times=24),
                  ABPalt=rep(allRuns$ABPalt, times=24),
                  ADYalt=rep(allRuns$ADYalt, times=24),
                  INDalt=rep(allRuns$INDalt, times=24),
                  ABPnum=rep(allRuns$ABPnum, times=24),
                  ADYnum=rep(allRuns$ADYnum, times=24),
                  INDnum=rep(allRuns$INDnum, times=24),
                  meanTot=c(PersistSums[,10,2,3:26]),
                  lowerQ=c(PersistSums[,10,1, 3:26]),
                  upperQ=c(PersistSums[,10,4,3:26]),
                  median=c(PersistSums[,10,3,3:26]),
                  years=rep(seq(3,26,by=1), each=195))


# gh<-TotDF %>% filter(TotDF$site=="Glacial Heritage")
# 
# ggplot(gh, aes(x=years, y=meanTot, color=strat))+geom_line()+
#   facet_grid(maxInd~INDalt+ADYalt)

# ggplot(TotDF, aes(x=years, y=meanTot, color=interaction(strat, maxInd)))+geom_line()+
#   facet_grid(site~ADYalt+INDalt+ABPalt)+
#   geom_ribbon(data=TotDF, aes(min=lowerQ, max=upperQ, fill=interaction(strat,maxInd)), 
#               alpha=0.2, linetype=2, linewidth=0.5)
# 
# 
# ggplot(TotDF, aes(x=years, y=meanTot, color=interaction(site,maxInd)))+geom_line()+
#   facet_grid(strat~ADYalt+INDalt+ABPalt)+
#   geom_ribbon(data=TotDF, aes(min=lowerQ, max=upperQ, fill=interaction(site,maxInd)), 
#               alpha=0.2, linetype=2, linewidth=0.5)


#look at whih alternatives were better for total abundance
A2A8<-TotDF %>% filter(TotDF$ADYalt %in% c(NA, "Alternative 2") &
                         TotDF$INDalt %in% c(NA, "Alternative 8"))
A2A9<-TotDF %>% filter(TotDF$ADYalt %in% c(NA, "Alternative 2") &
                         TotDF$INDalt %in% c(NA, "Alternative 9"))
A3A8<-TotDF %>% filter(TotDF$ADYalt %in% c(NA, "Alternative 3") &
                         TotDF$INDalt %in% c(NA, "Alternative 8"))
A3A9<-TotDF %>% filter(TotDF$ADYalt %in% c(NA, "Alternative 3") &
                         TotDF$INDalt %in% c(NA, "Alternative 9"))
sum(A2A8$meanTot-A3A8$meanTot, na.rm=T)
sum(A2A9$meanTot-A2A8$meanTot, na.rm=T)

sum(A2A8$meanTot)
sum(A2A9$meanTot)
sum(A3A8$meanTot)
sum(A3A9$meanTot)
rm("A2A8", "A3A8","A3A9")

#A2 and A9 dominate A3 and A8

####persistence
#look at whih alternatives were better
PA2A8<-PerDF %>% filter(PerDF$ADYalt %in% c(NA, "Alternative 2") &
                          PerDF$INDalt %in% c(NA, "Alternative 8"))
PA2A9<-PerDF %>% filter(PerDF$ADYalt %in% c(NA, "Alternative 2") &
                          PerDF$INDalt %in% c(NA, "Alternative 9"))
PA3A8<-PerDF %>% filter(PerDF$ADYalt %in% c(NA, "Alternative 3") &
                          PerDF$INDalt %in% c(NA, "Alternative 8"))
PA3A9<-PerDF %>% filter(PerDF$ADYalt %in% c(NA, "Alternative 3") &
                          PerDF$INDalt %in% c(NA, "Alternative 9"))
sum(PA2A8$meanTot-PA3A8$meanTot, na.rm=T)
sum(PA2A9$meanTot-PA2A8$meanTot, na.rm=T)

rm("PA2A8", "PA3A8","PA3A9")

#same as above, A2 and A9 dominant A3 and A8

#make table of last year mean, med, 95%
tableALL<-A2A9 %>% filter(years==26) %>%
  select(site, strat, maxInd, meanTot, lowerQ, upperQ, median)%>%
  group_by(strat, maxInd) %>%
  rename(Initial_Release_Strategy=strat, 
         Release_Site=site,
         Target_Total_SHLA=maxInd,
         mean=meanTot,
         lower_conf_interval=lowerQ,
         upper_conf_interval=upperQ)
write.csv(tableALL, here("results/Figures2025/lastyearsummary.csv"))


###################
#make plots for total adult abundance - reintroduction sites 

A2A9$maxInd<-factor(A2A9$maxInd)
A2A9$stratS<-factor(A2A9$strat, levels=c("ABPonly", "ADYonly","INDonly",
                                         "ABP+ADY", "ABP+IND", "ADY+IND",
                                         "ABP+ADY+IND"))
A2A9$site<-factor(A2A9$site, c("Glacial Heritage", "Mima Mounds",
                               "Violet Prairie", "Scatter Creek","West Rocky"))
Abundance1<-ggplot(A2A9, aes(x=years, y=meanTot, color=maxInd))+
  facet_grid(site~stratS, scales="free")+
  geom_ribbon(data=A2A9, aes(min=lowerQ, max=upperQ, fill=maxInd), 
              alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1,position=position_dodge(width=1))+
  xlab("Year")+ylab("Adult abundance")+
  scale_color_manual(name="Total SHLA released", 
                     values=c("#DC267F", "#FE6100", "#648FFF")
  )+
  scale_fill_manual(name="Total SHLA released",
                    values=c("#DC267F", "#FE6100", "#648FFF")
  )+
  theme(strip.text=element_text(size=7))+
  theme_bw()

Abundance1

ggsave(Abundance1, filename = here("results/Figures2025/Abundance1.png"),  bg = "white",
       width = 12, height = 10, dpi = 300, units = "in", device='png')

#by strat

cbbPalette <- c("#785EF0", "#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#DC267F")
Abundance2<-ggplot(A2A9, aes(x=years, y=meanTot, color=stratS))+
  facet_grid(site~maxInd, scales="free")+
  geom_ribbon(data=A2A9, aes(min=lowerQ, max=upperQ, fill=stratS), 
              alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1)+
  xlab("Year")+ylab("Adult Abundance")+
  scale_color_manual(name="Strategy",
                     values=cbbPalette
  )+
  scale_fill_manual(name="Strategy",
                    values=cbbPalette
  )+
  theme(strip.text=element_text(size=7))+theme_bw()
Abundance2

ggsave(Abundance2, filename = here("results/Figures2025/Abundance2.png"),  bg = "white",
       width = 8, height = 10, dpi = 300, units = "in", device='png')

A2A9_2<-A2A9
A2A9_2$onlycombo<-NA
for(i in 1:length(A2A9_2$site)){
  if(A2A9_2$strat[i] %in% c("ABPonly", "ADYonly","INDonly")){
    A2A9_2$onlycombo[i]<-"Single"
  }else{
    A2A9_2$onlycombo[i]<-"Combination"
  }
}
A2A9_2$stratS<-factor(A2A9_2$strat, levels=c("ABPonly", "ADYonly","INDonly",
                                             "ABP+ADY", "ABP+IND", "ADY+IND",
                                             "ABP+ADY+IND"))
A2A9_2$onlycombo<-factor(A2A9_2$onlycombo, levels=c("Single", "Combination"))
#TODO: need to split the strats into two different columns in the df
# then can have them separately in the legend
#change the ordering in the facet grid, so only is first then combination
#but without the numbers
#perhaps is easier to do with cowplot and just have two separates combined...
Abundance22<-ggplot(A2A9_2, aes(x=years, y=meanTot, color=stratS))+
  facet_grid(site~maxInd+onlycombo, scales="free")+
  geom_ribbon(data=A2A9_2, aes(min=lowerQ, max=upperQ, fill=stratS), 
              alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1)+
  xlab("Year")+ylab("Adult abundance")+
  scale_color_manual(name="Initial release strategy",
                     values=cbbPalette
  )+
  scale_fill_manual(name="Initial release strategy",
                    values=cbbPalette
  )+
  theme(strip.text=element_text(size=7))+theme_bw()
Abundance22

ggsave(Abundance22, filename = here("results/Figures2025/Abundance22.png"),  bg = "white",
       width = 9, height = 10, dpi = 300, units = "in", device='png')

#by site
palette2<-c("#DC267F","#648FFF","#FFB000", "#785EF0","#FE6100")
Abundance3<-ggplot(A2A9, aes(x=years, y=meanTot, color=site))+
  facet_grid(stratS~maxInd, scales="free")+
  geom_ribbon(data=A2A9, aes(min=lowerQ, max=upperQ, fill=site), 
              alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1)+
  xlab("Year")+ylab("Adult Abundance")+
  scale_color_manual(name="Release Site",
                     values=palette2
  )+
  scale_fill_manual(name="Release Site",
                    values=palette2
  )+
  theme(strip.text=element_text(size=7))+theme_bw()
Abundance3
ggsave(Abundance3, filename = here("results/Figures2025/Abundance3.png"),  bg = "white",
       width = 8, height = 10, dpi = 300, units = "in", device='png')


#Persistence of reintroduced 
PA2A9$maxInd<-factor(PA2A9$maxInd)
PA2A9$stratS<-factor(PA2A9$strat, levels=c("ABPonly", "ADYonly","INDonly",
                                           "ABP+ADY", "ABP+IND", "ADY+IND",
                                           "ABP+ADY+IND"))
PA2A9$site<-factor(PA2A9$site, c("Glacial Heritage", "Mima Mounds",
                                 "Violet Prairie", "Scatter Creek","West Rocky"))
Persistence1<-ggplot(PA2A9, aes(x=years, y=meanTot, color=maxInd, linetype=maxInd))+
  facet_grid(site~stratS, scales="free")+
  geom_line(linewidth=1.25, position=position_dodge(width=1))+
  xlab("Year")+ylab("Probability of persistence")+
  scale_color_manual(name="Total SHLA released", 
                     values=c("#DC267F", "#FE6100", "#648FFF"),
                     limits=c("50","100","150")
  )+
  scale_linetype_manual(name="Total SHLA released", values=c("50"="twodash",
                                                             "100"="dashed",
                                                             "150"="longdash"))+
  #theme(strip.text=element_text(size=7))+
  theme_bw()

Persistence1
ggsave(Persistence1, filename = here("results/Figures2025/Persistence1.png"),  bg = "white",
       width = 12, height = 10, dpi = 300, units = "in", device='png')

Persistence2<-ggplot(PA2A9, aes(x=years, y=meanTot, color=stratS))+
  facet_grid(site~maxInd, scales="free")+
  geom_line(linewidth=1)+
  xlab("Year")+ylab("Probability of persistence")+
  scale_color_manual(name="Number released",
                     values=cbbPalette
  )+
  theme(strip.text=element_text(size=7))+theme_bw()
Persistence2
ggsave(Persistence2, filename = here("results/Figures2025/Persistence2.png"),  bg = "white",
       width = 8, height = 10, dpi = 300, units = "in", device='png')


Persistence3<-ggplot(PA2A9, aes(x=years, y=meanTot, color=site))+
  facet_grid(stratS~maxInd, scales="free")+
  geom_line(linewidth=1)+
  xlab("Year")+ylab("Probability of persistence")+
  scale_color_manual(name="Release site",
                     values=palette2
  )+
  theme(strip.text=element_text(size=7))+theme_bw()

Persistence3
ggsave(Persistence3, filename = here("results/Figures2025/Persistence3.png"),  bg = "white",
       width = 8, height = 10, dpi = 300, units = "in", device='png')



#look at status quo vs. release, condense down to number of individuals
# and/or maxIND

#Total number of adults

survsites<-c("13DIV", "GAAF", "MAFB","OA","R50","R52",
             "R76","SAAF","TN")
#p = prairie, a_s = airport, source site
# a = airport

OccTotDF<-data.frame(occsites=rep(rep(survsites, each=195), times=26),
                     strat=rep(allRuns$strats, times=9*26),
                     relSite=rep(allRuns$sites, times=9*26),
                     maxInd=rep(allRuns$maxIND, times=9*26),
                     ABPalt=rep(allRuns$ABPalt, times=9*26),
                     ADYalt=rep(allRuns$ADYalt, times=9*26),
                     INDalt=rep(allRuns$INDalt, times=9*26),
                     ABPnum=rep(allRuns$ABPnum, times=9*26),
                     ADYnum=rep(allRuns$ADYnum, times=9*26),
                     INDnum=rep(allRuns$INDnum, times=9*26),
                     meanTot=c(TotSums[,1:9,2,]),
                     lowerQ=c(TotSums[,1:9,1, ]),
                     upperQ=c(TotSums[,1:9,4,]),
                     median=c(TotSums[,1:9,3,]),
                     years=(rep(seq(1,26,by=1), each=195*9)))


OccTotDF_filter<-OccTotDF %>% filter(OccTotDF$ADYalt %in% c(NA, "Alternative 2") &
                                       OccTotDF$INDalt %in% c(NA, "Alternative 9"))

OccTotDF_filter
ggplot(OccTotDF_filter, aes(x=years, y=meanTot, color=interaction(maxInd, relSite)))+
  facet_grid(occsites~strat)+geom_line()


# OccTotDF_filter2<-OccTotDF %>% filter(OccTotDF$ADYalt %in% c(NA, "Alternative 2") &
#                                        OccTotDF$INDalt %in% c(NA, "Alternative 9") &
#                                        OccTotDF$relSite =="West Rocky" &
#                                        OccTotDF$maxInd=="50")
# 
# ggplot(OccTotDF_filter2, aes(x=years, y=meanTot))+
#   facet_grid(occsites~strat)+geom_line()
# 
# OccTotDF %>% filter(OccTotDF$occsites=="(a_s) GAAF" & OccTotDF$maxInd==50 & 
#                       OccTotDF$years==5 & OccTotDF$strat=="ADYonly")
#                                      

test<-OccTotDF_filter %>% group_by(occsites,maxInd, years, strat) %>%summarise(Average=mean(meanTot))
upperQ<-OccTotDF_filter %>% group_by(occsites, maxInd, years,strat) %>% summarise(UQ=mean(upperQ))
lowerQ<-OccTotDF_filter %>% group_by(occsites, maxInd, years,strat) %>% summarise(LQ=mean(lowerQ))
median<-OccTotDF_filter %>% group_by(occsites, maxInd, years,strat) %>% summarise(med=mean(median))
OccSitesout<-data.frame(occsites=test$occsites, 
                        maxInd=test$maxInd, 
                        years=test$years,
                        strat=test$strat, 
                        meanTot=test$Average, 
                        upperQ=upperQ$UQ,
                        lowerQ=lowerQ$LQ,
                        med=median$med)

OccSitesout$maxInd<-factor(OccSitesout$maxInd)
OccSitesout$strat<-factor(OccSitesout$strat, levels=c("ABPonly", "ADYonly","INDonly",
                                                      "ABP+ADY", "ABP+IND", "ADY+IND",
                                                      "ABP+ADY+IND"))
P1<-ggplot(OccSitesout, aes(x=years, y=meanTot, color=maxInd))+
  facet_grid(occsites~strat, scales="free")+
  geom_ribbon(data=OccSitesout, aes(min=lowerQ, max=upperQ, fill=maxInd), 
              alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1, position=position_dodge(width=1))+
  xlab("Year")+ylab("")+
  scale_color_manual(name="Total SHLA released", 
                     values=c("#DC267F", "#FE6100", "#648FFF")
  )+
  scale_fill_manual(name="Total SHLA released",
                    values=c("#DC267F", "#FE6100", "#648FFF")
  )+
  theme(strip.text=element_text(size=7))+theme_bw()

P1
#without release
SQtots<-data.frame(occsites=(rep(survsites, times=26)),
                   means=c(SQtotsums[1:9,2,]),
                   medians=c(SQtotsums[1:9,3,]),
                   upper=c(SQtotsums[1:9,4,]),
                   lower=c(SQtotsums[1:9,1,]),
                   year=rep(1:26, each=9),
                   strat=rep("Status Quo", times=9*26))
P2<-ggplot(SQtots, aes(x=year, y=means))+
  facet_grid(occsites~strat, scales="free")+geom_ribbon(data=SQtots, aes(min=lower, max=upper), 
                                                        alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1)+xlab("Year")+ylab("Adult Abundance")+
  #theme(strip.text=element_text(size=7))+
  theme_bw()

library(cowplot)
pp<-plot_grid(P2, P1, ncol=2, rel_widths = c(1,5))
pp
ggsave(pp, filename = here("results/Figures2025/SourceSites1.png"),  bg = "white",
       width = 13, height = 10, dpi = 300, units = "in", device='png')

##################
####metapop
##################



SQalltots<-SQtots %>% group_by(year) %>%
  mutate(allmeans=mean(means),
         lci=quantile(lower, c(0.025)),
         uci=quantile(upper, c(0.975))) %>%
  select(year, allmeans, lci, uci) %>%
  distinct()

SQall<-ggplot(SQalltots, aes(x=year, y=allmeans))+
  geom_line()+
  geom_ribbon(data=SQalltots, aes(min=lci, max=uci),alpha=0.2, linetype=2, linewidth=0.5)

SQall
head(OccSitesout)
Occsitestop<-OccSitesout %>% filter(maxInd=="150", 
                                    strat=="ADYonly") %>%
  rename(site=occsites)
Rtop<-A2A9 %>% filter(site=="Glacial Heritage",
                      strat=="ADYonly",
                      maxInd=="150") %>%
  rename(med=median) %>%
  select(site, maxInd, years, meanTot, upperQ, lowerQ, strat, med)

Rall<-rbind(Occsitestop, Rtop) %>%
  group_by(years) %>%
  mutate(allmeans=mean(meanTot),
         lci=quantile(lowerQ, c(0.025)),
         uci=quantile(upperQ, c(0.975))) %>%
  select(years, allmeans, lci, uci) %>%
  distinct()

Rall<-ggplot(Rall, aes(x=years, y=allmeans))+
  geom_line()+
  geom_ribbon(data=Rall, aes(min=lci, max=uci),alpha=0.2, linetype=2, linewidth=0.5)

Rall

plot_grid(SQall, Rall, ncol=2)

########persistence?



####persistence SQ vs. source
PerSSTotDF<-data.frame(occsites=rep(rep(survsites, each=195), times=26),
                       strat=rep(allRuns$strats, times=9*26),
                       relSite=rep(allRuns$sites, times=9*26),
                       maxInd=rep(allRuns$maxIND, times=9*26),
                       ABPalt=rep(allRuns$ABPalt, times=9*26),
                       ADYalt=rep(allRuns$ADYalt, times=9*26),
                       INDalt=rep(allRuns$INDalt, times=9*26),
                       ABPnum=rep(allRuns$ABPnum, times=9*26),
                       ADYnum=rep(allRuns$ADYnum, times=9*26),
                       INDnum=rep(allRuns$INDnum, times=9*26),
                       meanTot=c(PersistSums[,1:9,2,]),
                       lowerQ=c(PersistSums[,1:9,1, ]),
                       upperQ=c(PersistSums[,1:9,4,]),
                       median=c(PersistSums[,1:9,3,]),
                       years=(rep(seq(1,26,by=1), each=195*9)))


PerSSTotDF_filter<-PerSSTotDF %>% filter(PerSSTotDF$ADYalt %in% c(NA, "Alternative 2") &
                                           PerSSTotDF$INDalt %in% c(NA, "Alternative 9"))

ggplot(PerSSTotDF_filter, aes(x=years, y=meanTot, color=interaction(maxInd, relSite)))+
  facet_grid(occsites~strat)+geom_line()



meanSSP<-PerSSTotDF_filter %>% group_by(occsites,maxInd, years, strat) %>%summarise(Average=mean(meanTot))
upperQSSP<-PerSSTotDF_filter %>% group_by(occsites, maxInd, years,strat) %>% summarise(UQ=mean(upperQ))
lowerQSSP<-PerSSTotDF_filter %>% group_by(occsites, maxInd, years,strat) %>% summarise(LQ=mean(lowerQ))
medianSSP<-PerSSTotDF_filter %>% group_by(occsites, maxInd, years,strat) %>% summarise(med=mean(median))
PerSSTotDFOut<-data.frame(occsites=meanSSP$occsites, 
                          maxInd=meanSSP$maxInd, 
                          years=meanSSP$years,
                          strat=meanSSP$strat, 
                          meanTot=meanSSP$Average, 
                          upperQ=upperQSSP$UQ,
                          lowerQ=lowerQSSP$LQ,
                          med=medianSSP$med)

PerSSTotDFOut$maxInd<-factor(PerSSTotDFOut$maxInd)
PerSSTotDFOut$strat<-factor(PerSSTotDFOut$strat, levels=c("ABPonly", "ADYonly","INDonly",
                                                          "ABP+ADY", "ABP+IND", "ADY+IND",
                                                          "ABP+ADY+IND"))
P1P<-ggplot(PerSSTotDFOut, aes(x=years, y=meanTot, color=maxInd,linetype=maxInd))+
  facet_grid(occsites~strat, scales="fixed")+
  # geom_ribbon(data=PerSSTotDFOut, aes(min=lowerQ, max=upperQ, fill=maxInd), 
  #             alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1.25,position=position_dodge(width=1))+
  xlab("Year")+ylab("")+
  scale_color_manual(name="Total SHLA released", 
                     values=c("#DC267F", "#FE6100", "#648FFF"),
                     limits=c("50","100","150")
  )+
  scale_linetype_manual(name="Total SHLA released", values=c("50"="twodash",
                                                             "100"="dashed",
                                                             "150"="longdash"))+
  theme(strip.text=element_text(size=7))+
  scale_y_continuous(limits = c(0.82, NA), expand = expansion(mult = c(0, 0.1)))+
  theme_bw()

P1P
###status Quo
SQperarray<-array(dim=c(9,4,26))
for(i in 1:9){
  SQperarray[i,1,]<-SQpersistList[[i]][1,]
  SQperarray[i,2,]<-SQpersistList[[i]][2,]
  SQperarray[i,3,]<-SQpersistList[[i]][3,]
  SQperarray[i,4,]<-SQpersistList[[i]][4,]
}

SqPerDF<-data.frame(occsites=rep(survsites, times=26),
                    means=c(SQperarray[1:9,2,]),
                    lower=c(SQperarray[1:9,1,]),
                    upper=c(SQperarray[1:9,4,]),
                    meds=c(SQperarray[1:9,3,]),
                    years=rep(1:26,each=9),
                    strat=rep("Status Quo", times=26*9))
P2P<-ggplot(SqPerDF, aes(x=years, y=means))+geom_line()+
  facet_grid(occsites~strat, scales="fixed")+
  geom_line(linewidth=1.25)+xlab("Year")+ylab("Probability of persistence")+
  scale_y_continuous(limits = c(0.82, NA), expand = expansion(mult = c(0, 0.1)))+
  theme_bw()
pp2<-plot_grid(P2P, P1P, ncol=2, rel_widths = c(1,5))
pp2


ggsave(pp2, filename = here("results/Figures2025/SourceSites2.png"),  bg = "white",
       width = 13, height = 10, dpi = 300, units = "in", device='png')




########metapop

