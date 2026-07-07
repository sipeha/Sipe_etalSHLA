
library(here)
library(ggplot2)
library(dplyr)
TotSums <- readRDS(here("results/Movement/TotSums.RDS"))
PersistSums<-readRDS(here("results/Movement/PersistenceSum.RDS"))
SQtotsums<-readRDS(here("results/Movement/SQtotalarray.RDS"))
SQpersistList<-readRDS(here("results/Movement/SQpersistarray.RDS"))

allRuns<-read.csv(here("scripts/Simulation/Movement/alls2.csv"))


#data frame for adult abundance reintroduction at each potential site 
TotDF<-data.frame(site=rep(allRuns$sites, times=22), 
                  strat=rep(allRuns$strats, times=22),
                  maxInd=rep(allRuns$maxIND, times=22),
                  ABPalt=rep(allRuns$ABPalt, times=22),
                  ADYalt=rep(allRuns$ADYalt, times=22),
                  INDalt=rep(allRuns$INDalt, times=22),
                  ABPnum=rep(allRuns$ABPnum, times=22),
                  ADYnum=rep(allRuns$ADYnum, times=22),
                  INDnum=rep(allRuns$INDnum, times=22),
                  meanTot=c(TotSums[,10,2,3:24]),
                  lowerQ=c(TotSums[,10,1, 3:24]),
                  upperQ=c(TotSums[,10,4,3:24]),
                  median=c(TotSums[,10,3,3:24]),
                  years=rep(seq(3,24,by=1), each=195))

#####
#data frame for population persistence for reintroduction at each potential site 

PerDF<-data.frame(site=rep(allRuns$sites, times=22), 
                  strat=rep(allRuns$strats, times=22),
                  maxInd=rep(allRuns$maxIND, times=22),
                  ABPalt=rep(allRuns$ABPalt, times=22),
                  ADYalt=rep(allRuns$ADYalt, times=22),
                  INDalt=rep(allRuns$INDalt, times=22),
                  ABPnum=rep(allRuns$ABPnum, times=22),
                  ADYnum=rep(allRuns$ADYnum, times=22),
                  INDnum=rep(allRuns$INDnum, times=22),
                  meanTot=c(PersistSums[,10,2,3:24]),
                  lowerQ=c(PersistSums[,10,1, 3:24]),
                  upperQ=c(PersistSums[,10,4,3:24]),
                  median=c(PersistSums[,10,3,3:24]),
                  years=rep(seq(3,24,by=1), each=195))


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



###################
#make plots for total adult abundance - reintroduction sites 

A2A9$maxInd<-factor(A2A9$maxInd)
A2A9$stratS<-factor(A2A9$strat, levels=c("ABPonly", "ADYonly","INDonly",
                      "ABP+ADY", "ABP+IND", "ADY+IND",
                      "ABP+ADY+IND"))
A2A9$site<-factor(A2A9$site, c("Glacial Heritage", "Mima Mounds",
                               "Violet Prairie", "Scatter Creek","West Rocky"))
A2A9 <- A2A9 %>% filter(years<=20)

A2A9$movement<-"None"

Abundance1<-ggplot(A2A9, aes(x=years, y=median, color=maxInd))+
  facet_grid(site~stratS, scales="fixed")+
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

ggsave(Abundance1, filename = here("Figures/Movement/FigA3_2.png"),  bg = "white",
       width = 12, height = 10, dpi = 300, units = "in", device='png')






#Persistence of reintroduced 
PA2A9$maxInd<-factor(PA2A9$maxInd)
PA2A9$stratS<-factor(PA2A9$strat, levels=c("ABPonly", "ADYonly","INDonly",
                                         "ABP+ADY", "ABP+IND", "ADY+IND",
                                         "ABP+ADY+IND"))
PA2A9$site<-factor(PA2A9$site, c("Glacial Heritage", "Mima Mounds",
                               "Violet Prairie", "Scatter Creek","West Rocky"))
PA2A9 <- PA2A9 %>% filter(years<=20)

PA2A9$movement<-"None"


Persistence1<-ggplot(PA2A9, aes(x=years, y=median, color=maxInd, linetype=maxInd))+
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
  theme_bw()

Persistence1
ggsave(Persistence1, filename = here("Figures/Movement/FigA3_3.png"),  bg = "white",
       width = 12, height = 10, dpi = 300, units = "in", device='png')



survsites<-c("13DIV", "GAAF", "MAFB","OA","R50","R52",
             "R76","SAAF","TN")

OccTotDF<-data.frame(occsites=rep(rep(survsites, each=195), times=24),
                     strat=rep(allRuns$strats, times=9*24),
                     relSite=rep(allRuns$sites, times=9*24),
                     maxInd=rep(allRuns$maxIND, times=9*24),
                     ABPalt=rep(allRuns$ABPalt, times=9*24),
                     ADYalt=rep(allRuns$ADYalt, times=9*24),
                     INDalt=rep(allRuns$INDalt, times=9*24),
                     ABPnum=rep(allRuns$ABPnum, times=9*24),
                     ADYnum=rep(allRuns$ADYnum, times=9*24),
                     INDnum=rep(allRuns$INDnum, times=9*24),
                     meanTot=c(TotSums[,1:9,2,]),
                     lowerQ=c(TotSums[,1:9,1, ]),
                     upperQ=c(TotSums[,1:9,4,]),
                     median=c(TotSums[,1:9,3,]),
                     years=(rep(seq(1,24,by=1), each=195*9)))


OccTotDF_filter<-OccTotDF %>% filter(OccTotDF$ADYalt %in% c(NA, "Alternative 2") &
                                       OccTotDF$INDalt %in% c(NA, "Alternative 9"))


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
OccSitesout <- OccSitesout %>% filter(years<=20)

SQtots<-data.frame(occsites=(rep(survsites, times=26)),
                   means=c(SQtotsums[1:9,2,]),
                   medians=c(SQtotsums[1:9,3,]),
                   upper=c(SQtotsums[1:9,4,]),
                   lower=c(SQtotsums[1:9,1,]),
                   year=rep(1:26, each=9),
                   strat=rep("Status Quo", times=9*26))
SQtots<-SQtots %>% filter(year<=20)
#to put them on the same plot and scale
SQtotsmerge<-SQtots %>% rename(meanTot=means, med=medians, 
                               lowerQ=lower, upperQ=upper, years=year) %>%
  mutate(maxInd=0)
SQtotsmerge$maxInd<-factor(SQtotsmerge$maxInd)
allocc<-rbind(OccSitesout, SQtotsmerge)

allocc$maxInd<-factor(allocc$maxInd, c("0","50","100","150"))
allocc$strat<-factor(allocc$strat, c("Status Quo", "ABPonly", "ADYonly","INDonly",
                                      "ABP+ADY", "ABP+IND", "ADY+IND",
                                      "ABP+ADY+IND"))

allocc$movement<-"None"

ABDSS<-ggplot(allocc, aes(x=years, y=med, color=maxInd))+
  facet_grid(occsites~strat, scales="fixed")+
  geom_ribbon(data=allocc, aes(min=lowerQ, max=upperQ, fill=maxInd), 
              alpha=0.2, linetype=2, linewidth=0.5)+
  geom_line(linewidth=1, position=position_dodge(width=1))+
  xlab("Year")+ylab("Adult abundance")+
  scale_color_manual(name="Total SHLA released", 
                     values=c("black", "#DC267F", "#FE6100", "#648FFF")
  )+
  scale_fill_manual(name="Total SHLA released",
                    values=c("black", "#DC267F", "#FE6100", "#648FFF")
  )+
  theme(strip.text=element_text(size=7))+theme_bw()

ABDSS
ggsave(ABDSS, filename = here("Figures/Movement/Fig A3_4.png"),  bg = "white",
       width = 13, height = 10, dpi = 300, units = "in", device='png')





