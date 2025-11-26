# output for round 2 - make sure the data org is consistent with round 1
# make something to output hyperparams similar to part 1

library(gsheet);library(mc2d);library(reshape2);library(dplyr);library(stringi);library(ggplot2);library(tidyverse)
#setwd("/Users/sipeh/Desktop/Desktop - Hannah’s MacBook Pro/SHLA Project/SHLA elicitation part 2")
library(here); library(cowplot)
source(here("scripts", "Elicitation","Phase 2", "Functions for summarized results _2.R"))

n.experts<-3
n.alts<-14
n.params<-14
#load in each sheet for each expert .
#TODO - pull from actual csv in repo, not google sheets
E1list<-list(idE1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=1123217761'))[1,2],
             P1E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=1979060032'))[,-1],
             P2E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=1496368109'))[1:4,-1],
             P3E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1vzzukaIivGeCaPGNj-FcjWpPTdmbywHkwCsqePL5NcM/edit#gid=1374585254'))[1:4,-1],
             P4E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1vzzukaIivGeCaPGNj-FcjWpPTdmbywHkwCsqePL5NcM/edit#gid=1711507058'))[1:4,-1],
             P5E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=1545627308'))[1:4,-1],
             P6E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=1145855712'))[1:4,-1],
             P7E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=526874349'))[1:4,-1],
             P8E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=480434146'))[1:4,-1],
             P9E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=25716101'))[1:4,-1],
             P10E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=602886639'))[1:4,-1],
             P11E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=1057272181'))[1:4,-1],
             P12E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=1916113583'))[1:4,-1],
             P13E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=479219495'))[1:4,-1],
             P14E1=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1BjSgC3ggOqd-q5LPqVDGi0IEcodi4qLyYnTDmPtvJJk/edit#gid=1093755379'))[1:4,-1])

E2list<-list(idE2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=1123217761'))[1,2],
             P1E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=1979060032'))[,-1],
             P2E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=1496368109'))[1:4,-1],
             P3E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1IdXrmrYIoPfV1M4lqSegixKv0lnnBG-Z_LENtOrtbkE/edit#gid=1374585254'))[1:4,-1],
             P4E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1IdXrmrYIoPfV1M4lqSegixKv0lnnBG-Z_LENtOrtbkE/edit#gid=1711507058'))[1:4,2:9],
             P5E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=1545627308'))[1:4,-1],
             P6E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=1145855712'))[1:4,-1],
             P7E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=526874349'))[1:4,-1],
             P8E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=480434146'))[1:4,-1],
             P9E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=25716101'))[1:4,-1],
             P10E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=602886639'))[1:4,-1],
             P11E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=1057272181'))[1:4,-1],
             P12E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=1916113583'))[1:4,-1],
             P13E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=479219495'))[1:4,-1],
             P14E2=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1NWSh0VLVOZ0dwGiB225ATO-PONGJYyDOKPJRnsm5d6w/edit#gid=1093755379'))[1:4,-1])

E3list<-list(idE3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=1123217761'))[1,2],
             P1E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=1979060032'))[,2:9],
             P2E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=1496368109'))[1:4,2:9],
             P3E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1zQz_8zI2aWNEny12Pahi_YAlZip-L5JRtSGptYdvWVw/edit#gid=1374585254'))[1:4,2:9],
             P4E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1zQz_8zI2aWNEny12Pahi_YAlZip-L5JRtSGptYdvWVw/edit#gid=1711507058'))[1:4,2:9],
             P5E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=1545627308'))[1:4,2:11],
             P6E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=1145855712'))[1:4,2:9],
             P7E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=526874349'))[1:4,2:9],
             P8E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=480434146'))[1:4,2:9],
             P9E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=25716101'))[1:4,2:9],
             P10E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=602886639'))[1:4,2:5],
             P11E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=1057272181'))[1:4,2:4],
             P12E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=1916113583'))[1:4,2:13],
             P13E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=479219495'))[1:4,2:3],
             P14E3=as.data.frame(gsheet2tbl('https://docs.google.com/spreadsheets/d/1AW5csl5dlOYxdaoFVFKRHXWoBcTRI8fEdR8YbrCE_xs/edit#gid=1093755379'))[1:4,2:3])

#make lists by parameter
P1list<-list(P1E1=E1list$P1E1, P1E2=E2list$P1E2, P1E3=E3list$P1E3)
P2list<-list(P2E1=E1list$P2E1, P2E2=E2list$P2E2, P2E3=E3list$P2E3)
P3list<-list(P3E1=E1list$P3E1, P3E2=E2list$P1E2, P3E3=E3list$P3E3)
P4list<-list(P4E1=E1list$P4E1, P4E2=E2list$P4E2, P4E3=E3list$P4E3)

E3list$P5E3[,10]<-as.numeric(E3list$P5E3[,10])
P5list<-list(P5E1=E1list$P5E1, P5E2=E2list$P5E2, P5E3=E3list$P5E3)
P6list<-list(P6E1=E1list$P6E1, P6E2=E2list$P6E2, P6E3=E3list$P6E3)
P7list<-list(P7E1=E1list$P7E1, P7E2=E2list$P7E2, P7E3=E3list$P7E3)
P8list<-list(P8E1=E1list$P8E1, P8E2=E2list$P8E2, P8E3=E3list$P8E3)
P9list<-list(P9E1=E1list$P9E1, P9E2=E2list$P9E2, P9E3=E3list$P9E3)
P10list<-list(P10E1=E1list$P10E1, P10E2=E2list$P10E2, P10E3=E3list$P10E3)
P11list<-list(P11E1=E1list$P11E1, P11E2=E2list$P11E2, P11E3=E3list$P11E3)
P12list<-list(P12E1=E1list$P12E1, P12E2=E2list$P12E2, P12E3=E3list$P12E3)
P13list<-list(P13E1=E1list$P13E1, P13E2=E2list$P13E2, P13E3=E3list$P13E3)
P14list<-list(P14E1=E1list$P14E1, P14E2=E2list$P14E2, P14E3=E3list$P14E3)

params<-c("Dispersal (a)", "Dispersal (b)", "Dispersal (c1)", "Dispersal (c2)", "Dispersal (d)",
          "Adult Survival (a)", "Adult Survival (b)", "Hatch-year Survival (a)", "Hatch-year Survival (b)",
          "Fecundity (a)", "Fecundity (b)", "Fecundity (c)", "Fecundity (d)", "Fecundity (e)")


P1listC<-datacleanfn(nqs=length(P1list[[1]]), num_ex=3, datalist=P1list)
P2listC<-datacleanfn(nqs=length(P2list[[1]]), num_ex=3, datalist=P2list)
P3listC<-datacleanfn(nqs=length(P3list[[1]]), num_ex=3, datalist=P3list)
P4listC<-datacleanfn(nqs=length(P4list[[1]]), num_ex=3, datalist=P4list)
P5listC<-datacleanfn(nqs=length(P5list[[1]]), num_ex=3, datalist=P5list)
P6listC<-datacleanfn(nqs=length(P6list[[1]]), num_ex=3, datalist=P6list)
P7listC<-datacleanfn(nqs=length(P7list[[1]]), num_ex=3, datalist=P7list)
P8listC<-datacleanfn(nqs=length(P8list[[1]]), num_ex=3, datalist=P8list)
P9listC<-datacleanfn(nqs=length(P9list[[1]]), num_ex=3, datalist=P9list)
P10listC<-datacleanfn(nqs=length(P10list[[1]]), num_ex=3, datalist=P10list)
P11listC<-datacleanfn(nqs=length(P11list[[1]]), num_ex=3, datalist=P11list)
P12listC<-datacleanfn(nqs=length(P12list[[1]]), num_ex=3, datalist=P12list)
P13listC<-datacleanfn(nqs=length(P13list[[1]]), num_ex=3, datalist=P13list)
P14listC<-datacleanfn(nqs=length(P14list[[1]]), num_ex=3, datalist=P14list)

Part2R2datNS<-melt(as.data.frame(cbind(expert=c(rep(c(E1list$idE1, E2list$idE2,E3list$idE3), each=4)),
                                      vals=c(rep(c("min", "best", "max", "conf"), times=3)),
                                      parameter=c(rep(c("Dispersal (a)"), 12)),
                                      rbind(P1listC$P1E1, P1listC$P1E2, 
                                            P1listC$P1E3))))
for(i in 2:14){
  temp<-melt(as.data.frame(cbind(expert=c(rep(c(E1list$idE1, E2list$idE2,E3list$idE3), each=4)),
                                 vals=c(rep(c("min", "best", "max", "conf"), times=3)),
                                 parameter=c(rep(params[i], 12)),
                                 rbind(eval(parse(text=paste0("P",i,"listC$P",i,"E1"))),
                                       eval(parse(text=paste0("P",i,"listC$P",i,"E2"))),
                                       eval(parse(text=paste0("P",i,"listC$P",i,"E3")))))))
  Part2R2datNS<-rbind(Part2R2datNS, temp)
  
}
Part2R2datNS<-Part2R2datNS %>% pivot_wider(names_from = vals, values_from = value)
round2<-rep("Round 2", length(Part2R2datNS[,1]))
S_NS<-rep("non-standardized", length(Part2R2datNS[,1]))
Part2R2datNS<-cbind(Part2R2datNS, round2, S_NS)
colnames(Part2R2datNS)<-c("Expert", "Parameter", "Alternative", "Min","Best","Max","Conf","Round", "S_NS")
Part2R2datNS<-as.data.frame(Part2R2datNS)

#Part2R2dat<-rbind(Part2R2datS, Part2R2datNS)
write.csv(Part2R2datNS, file=here("data/Expert elicitation/Part 2/Round 2/Round 2.csv"))


#Now make plots, include round 1 where necessary
# Round1<-read.csv(here("data/Expert elicitation/Part 2/Round 1/Round 1.csv"))
# Round2<-read.csv(here("data/Expert elicitation/Part 2/Round 2/Round 2.csv"))


