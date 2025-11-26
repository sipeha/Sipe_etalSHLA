#feed in data:
#abby posteriors
#hyperparams from ee, release and long term params
library(here); library(nimble); library(dplyr); library(tidyr)
#load(here("scripts", "Simulation","Posteriors_Abby2.RData")) #need to source this so it is drawing new params each year
SHLAParams<-read.csv(here("data/Simulation/SHLAParams.csv"))
source(here("scripts/Simulation/FunctionsforSim_updated_multistrats.R")) 
area<-read.csv(here("data/Simulation/area_updated.csv"))


# alternativeABP<-"Alternative 4"
# alternativeADY<-"Alternative 1"
# alternativeIND<-"Alternative 8"
# siteR<-"Mima Mounds"
# relStrat<-"ABP+ADY+IND"
# ABPmales<-ABPfemales<-3
# ABPFYmales<-ABPFYfemales<-0
# ADYmales<-ADYfemales<-4
# Indmales<-Indfemales<-5
# nsims<-15000
# n.future<-10
# maxINDV<-100
SimAltsPop<-function(alternativeABP, alternativeADY, alternativeIND,
                     siteR, #ADmales, ADfemales, FYmales, FYfemales, 
                     relStrat,
                     ABPmales, ABPfemales, ABPFYmales, ABPFYfemales,
                     ADYmales, ADYfemales,
                     Indfemales, Indmales, #supplement,  
                     nsims, n.future, maxINDV){
  #need to match this to the site
  survsites<-c("13DIV", "GAAF", "MAFB","OA","R50","R52","R76","SAAF","TN","MM","GH","VP","SC","WR")
  #survsites
  area <- area[match(survsites, area$SiteCode), ]
  #area
  area_R<-rbind(area[1:9,],area[which(area$Site==siteR),])
  #area_R
  
  propover_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Proportion Overlap", 
                                       SHLAParams$Alternative=="All", SHLAParams$Site=="All")
  propover<-replicate(nsims, rgammamix(alpha=propover_temp$alphas, beta=propover_temp$betas, num_ex=4))
  
  propsuit_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Proportion Suitable", 
                                       SHLAParams$Alternative=="All", SHLAParams$Site=="All")
  propsuit<-replicate(nsims, rbetamix(alpha=propsuit_temp$alphas, beta=propsuit_temp$betas, num_ex=4))
  
  
  #terrsize<-runif(nsims,2,5) #reported typical territory size across regions, in acres
  terrsize<-3.5
  K<-matrix(nrow=length(area_R$Site), ncol=nsims)
  for(i in 1:length(K[,1])){
    K[i,]<-(area_R$Area.ac.[i]*propsuit*propover)/(terrsize)
  }
  
  sites<-9
  #survsites<-c("13DIV", "GAAF", "MAFB","OA","R50","R52","R76","SAAF","TN",
  #"MM","GH","VP","SC","WR") #prospective sites
  #fec
  sourceone<-SourceFN(nsims=nsims)
  fec<-matrix(nrow=nsims, ncol=(sites+1))
  fec[,1:9]<-sourceone$tmp_NEST_fec
  
  #survival
  phi1<-phiad<-phiHY<-matrix(nrow=nsims, ncol=(sites+1))
  phi1[,1:9]<-sourceone$tmp_CMR_true.phi1
  phiad[,1:9]<-sourceone$tmp_CMR_true.phi2
  phiHY[,1:9]<-sourceone$tmp_CMR_true.phi12
  
  nsites <- 9
  COUNT_nsites <- 9
  
  
  #current pop arrays
  #make these by 10 sites
  COUNT_N1M <- array(NA, dim = c(10, n.future+1, nsims)) #10
  COUNT_N1F <- array(NA, dim = c(10, n.future+1, nsims))
  COUNT_NadM <- array(NA, dim = c(10, n.future+1, nsims))
  COUNT_NadF <- array(NA, dim = c(10, n.future+1, nsims))
  COUNT_NtotM <- array(NA, dim = c(10, n.future+1, nsims))
  COUNT_NtotF <- array(NA, dim = c(10, n.future+1, nsims))
  COUNT_lambda <- array(NA, c(10, n.future+1, nsims))
  COUNT_N1M_premove <- array(NA, dim=c(10, n.future+1, nsims))
  COUNT_N1F_premove <- array(NA, dim=c(10, n.future+1, nsims))
  COUNT_NadM_premove <- array(NA, dim=c(10, n.future+1, nsims))
  COUNT_NadF_premove <- array(NA, dim=c(10, n.future+1, nsims))
  COUNT_NfyF<-COUNT_NfyM<-array(NA, dim = c(10, n.future+1, nsims))
  COUNT_NindF<-COUNT_NindM<-array(NA, dim = c(10, n.future+1, nsims))
  modelmoves<-NULL
  
  COUNT_N1M[1:9, 1, ] <- COUNT_N1M_samps %>% 
    pivot_longer(everything()) %>% 
    group_by(name) %>% 
    mutate(index = row_number()) %>% 
    pivot_wider(names_from = index, values_from = value) %>% 
    ungroup() %>% 
    select(-1) %>% 
    as.matrix()
  COUNT_N1F[1:9, 1, ] <- COUNT_N1F_samps %>% 
    pivot_longer(everything()) %>% 
    group_by(name) %>% 
    mutate(index = row_number()) %>% 
    pivot_wider(names_from = index, values_from = value) %>% 
    ungroup() %>% 
    select(-1) %>% 
    as.matrix()
  COUNT_NadM[1:9, 1, ] <- COUNT_NadM_samps %>% 
    pivot_longer(everything()) %>% 
    group_by(name) %>% 
    mutate(index = row_number()) %>% 
    pivot_wider(names_from = index, values_from = value) %>% 
    ungroup() %>% 
    select(-1) %>% 
    as.matrix()
  COUNT_NadF[1:9, 1, ] <- COUNT_NadF_samps %>% 
    pivot_longer(everything()) %>% 
    group_by(name) %>% 
    mutate(index = row_number()) %>% 
    pivot_wider(names_from = index, values_from = value) %>% 
    ungroup() %>% 
    select(-1) %>% 
    as.matrix()
  
  COUNT_NtotM[1:9, 1, ] <- COUNT_N1M[1:9, 1, ] + COUNT_NadM[1:9, 1, ]
  COUNT_NtotF[1:9, 1, ] <- COUNT_N1F[1:9, 1, ] + COUNT_NadF[1:9, 1, ]
  COUNT_NfyF[1:9,1,]<-COUNT_N1F[1:9, 1, ]
  COUNT_NfyM[1:9,1,]<-COUNT_N1M[1:9, 1, ]
  
  a<-SourceABP<-SourceADY<-SourceIND<-NULL #change those assigned below
  INDVcounter<-numeric(n.future+1)
  
  for (t in 2:(n.future+1)){
    if(t==2){
      moveProbs<-moveprobsFN(nsites=9, mu.psi1=sourceone$mu.psi1, mu.psi3=sourceone$mu.psi3, 
                             eps.psi=sourceone$eps.psi, beta.D=sourceone$beta.D,
                             nsims=nsims)
      for (site in 1:9) {
        #add in carrying capacity
        temp<-ifelse(COUNT_NtotF[site,t-1,]>K[site,],fec[,site]*0, fec[,site])
        COUNT_lambda[site,t,] <- (temp*COUNT_N1F[site, t - 1, ]+temp*COUNT_NadF[site, t - 1, ]) * phi1[, site] 
        
        COUNT_N1M_premove[site,t,] <- rpois(nsims, COUNT_lambda[site,t,]) #
        COUNT_N1F_premove[site,t,] <- rpois(nsims, COUNT_lambda[site,t,]) #
        
        COUNT_NadM_premove[site,t,]<-rbinom(nsims, COUNT_NadM[site,t-1,], phiad[,site])
        COUNT_NadF_premove[site,t,]<-rbinom(nsims, COUNT_NadF[site,t-1,], phiad[,site])
        COUNT_NfyM[site,t,]<-rbinom(nsims, COUNT_N1M[site,t-1,], phiad[,site])
        COUNT_NfyF[site,t,]<-rbinom(nsims, COUNT_N1F[site,t-1,], phiad[,site])
        COUNT_NadM_premove[site,t,] <- COUNT_NadM_premove[site,t,]#+COUNT_NfyM[site,t,]
        COUNT_NadF_premove[site,t,] <- COUNT_NadF_premove[site,t,]#+COUNT_NfyF[site,t,]
      }
      #source individuals for A1-7
      #initial release year, so dont worry about counter
      if(relStrat %in% c("ABP+ADY+IND")){
        SourceADY[[t]]<-sourcesite_removalA1to3(t, alternativeADY, 
                                                COUNT_NadF_premove, COUNT_NadM_premove,
                                                COUNT_N1F_premove, COUNT_N1M_premove,
                                                COUNT_NfyF, COUNT_NfyM, 
                                                ADmales=(ADYmales+ABPmales), 
                                                ADfemales=(ADYfemales+ABPfemales), 
                                                INDVcounter[t], maxINDV)
        
        COUNT_NadF_premove[,t,]<-SourceADY[[t]]$COUNT_NadF_premove[,t,]
        COUNT_NadM_premove[,t,]<-SourceADY[[t]]$COUNT_NadM_premove[,t,]
      }else{
        if (alternativeABP %in% c("Alternative 4",
                                  "Alternative 5", "Alternative 6", "Alternative 7")){
          SourceABP[[t]]<-sourcesite_removalA4to7(t, alternativeABP, 
                                               COUNT_NadF_premove, COUNT_NadM_premove,
                                               COUNT_N1F_premove, COUNT_N1M_premove,
                                               COUNT_NfyF, COUNT_NfyM, 
                                               ADmales=ABPmales, 
                                               ADfemales=ABPfemales, 
                                               FYfemales=ABPFYfemales, 
                                               FYmales=ABPFYmales,
                                               INDVcounter[t], maxINDV)
          
          COUNT_NadF_premove[,t,]<-SourceABP[[t]]$COUNT_NadF_premove[,t,]
          COUNT_NadM_premove[,t,]<-SourceABP[[t]]$COUNT_NadM_premove[,t,]
        }else{}
        
        if(alternativeADY %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
          SourceADY[[t]]<-sourcesite_removalA1to3(t, alternativeADY, 
                                               COUNT_NadF_premove, COUNT_NadM_premove,
                                               COUNT_N1F_premove, COUNT_N1M_premove,
                                               COUNT_NfyF, COUNT_NfyM, 
                                               ADmales=ADYmales, ADfemales=ADYfemales, 
                                               INDVcounter[t], maxINDV, nsims=nsims)
          
          COUNT_NadF_premove[,t,]<-SourceADY[[t]]$COUNT_NadF_premove[,t,]
          COUNT_NadM_premove[,t,]<-SourceADY[[t]]$COUNT_NadM_premove[,t,]
        }
      }
      
      modelmoves[[t]]<-modelMovesFN(t, moveProbs, COUNT_N1M_premove, COUNT_N1F_premove,
                                    COUNT_NadM_premove, COUNT_NadF_premove,COUNT_nsites,
                                    n.future, nsims=nsims)
      for(site in 1:9){
        COUNT_N1M[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1M_go[1:COUNT_nsites, site,t, ])
        COUNT_N1F[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1F_go[1:COUNT_nsites, site,t, ])
        COUNT_NadM[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadM_go[1:COUNT_nsites, site,t, ])
        COUNT_NadF[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadF_go[1:COUNT_nsites, site,t, ])
        
        
        #make sure to recalculate this below
        COUNT_NtotM[site, t,] <- COUNT_NadM[site, t,] + COUNT_N1M[site, t,]
        COUNT_NtotF[site, t,] <- COUNT_NadF[site, t,] + COUNT_N1F[site, t,] 
      }
      
      # Source individuals for A8-12
      if(alternativeIND %in% c("Alternative 8", "Alternative 9", "Alternative 10",
                            "Alternative 11")){ #removed alternative 12
        SourceIND[[t]]<-sourcesite_removalA8to12(t, alternativeIND, COUNT_NindF, COUNT_NindM,
                                              COUNT_N1F,COUNT_N1M, phiHY,
                                              COUNT_NadF, COUNT_NadM, 
                                              COUNT_NtotF, COUNT_NtotM, 
                                              Indfemales, Indmales,
                                              INDVcounter=INDVcounter[t], maxINDV=maxINDV, 
                                              nsims=nsims)
        COUNT_NadF[,t,]<-SourceIND[[t]]$COUNT_NadF[,t,]
        COUNT_NadM[,t,]<-SourceIND[[t]]$COUNT_NadM[,t,]
        COUNT_N1F[,t,]<-SourceIND[[t]]$COUNT_N1F[,t,]
        COUNT_N1M[,t,]<-SourceIND[[t]]$COUNT_N1M[,t,]
        COUNT_N1F[,t,]<-SourceIND[[t]]$COUNT_N1F[,t,]
        COUNT_NtotF[,t,]<-SourceIND[[t]]$COUNT_NtotF[,t,]
        COUNT_NtotM[,t,]<-SourceIND[[t]]$COUNT_NtotM[,t,]
      }else{}
      
      #params for all years
      ReintroSiteParams<-elicitedparamsSite(rel_site=siteR, nsims=nsims, n.future=n.future)
      #simulate release strats
      if(INDVcounter[t]<maxINDV){
        a[[t]]<-SimReleaseStrat(alternativeABP=alternativeABP, 
                                alternativeADY=alternativeADY,
                                alternativeIND=alternativeIND, 
                                siteR=siteR, SourceABP=SourceABP, SourceADY=SourceADY, 
                                SourceIND=SourceIND, 
                                nsims=nsims, relStrat=relStrat, fec=fec, t=t,
                                #somthing like this:
                                phiadR=ReintroSiteParams$phiad[,t], 
                                phijR=ReintroSiteParams$phij[,t], 
                                fecR=ReintroSiteParams$fec[,t])
      }
      
    }
    
    if(t==3){
      # POP PROCESS ####
      modelouts<-SourceFN(nsims=nsims)
      phi1[,1:9]<-modelouts$tmp_CMR_true.phi1
      phiad[,1:9]<-modelouts$tmp_CMR_true.phi2
      phiHY[,1:9]<-modelouts$tmp_CMR_true.phi12
      fec[,1:9]<-modelouts$tmp_NEST_fec
      
      moveProbs<-moveprobsFN(nsites=9, mu.psi1=modelouts$mu.psi1, mu.psi3=modelouts$mu.psi3,
                             eps.psi=modelouts$eps.psi, beta.D=modelouts$beta.D,
                             nsims=nsims)
      
      for(site in 1:9) {
        
        temp<-ifelse(COUNT_NtotF[site,t-1,]>K[site,],fec[,site]*0, fec[,site])
        COUNT_lambda[site,t,] <- (temp*COUNT_N1F[site, t - 1, ]+temp*COUNT_NadF[site, t - 1, ]) * phi1[, site]
        
        COUNT_N1M_premove[site,t,] <- rpois(nsims, COUNT_lambda[site,t,]) #
        COUNT_N1F_premove[site,t,] <- rpois(nsims, COUNT_lambda[site,t,]) #
        
        COUNT_NadM_premove[site,t,]<-rbinom(nsims, COUNT_NadM[site,t-1,], phiad[,site])
        COUNT_NadF_premove[site,t,]<-rbinom(nsims, COUNT_NadF[site,t-1,], phiad[,site])
        COUNT_NfyM[site,t,]<-rbinom(nsims, COUNT_N1M[site,t-1,], phiad[,site])
        COUNT_NfyF[site,t,]<-rbinom(nsims, COUNT_N1F[site,t-1,], phiad[,site])
        COUNT_NadM_premove[site,t,] <- COUNT_NadM_premove[site,t,]+COUNT_NfyM[site,t,]
        COUNT_NadF_premove[site,t,] <- COUNT_NadF_premove[site,t,]+COUNT_NfyF[site,t,]
        
      }
      #add in initial release to population in time t=3
      # COUNT_lambda[10,t,]<-(a[[t-1]]$fec*a[[t-1]]$fecC*a[[t-1]]$count_n1F+
      #                         a[[t-1]]$fec*a[[t-1]]$fecC*a[[t-1]]$count_nadF)*a[[t-1]]$phij
      COUNT_N1M_premove[10,t,]<-a[[t-1]]$COUNT_N1M_premove#rpois(nsims, COUNT_lambda[10,t,]) 
      COUNT_N1F_premove[10,t,]<-a[[t-1]]$COUNT_N1F_premove#rpois(nsims, COUNT_lambda[10,t,])
      #above 3 removed for combinations - a[[t-1]]$COUNT_N1M_premove directly assigned 
      
      
      COUNT_NadM_premove[10,t,]<-rbinom(nsims,(a[[t-1]]$count_n1M+a[[t-1]]$count_nadM), 
                                        ReintroSiteParams$phiad[,t])# a[[t-1]]$phiad)
      COUNT_NadF_premove[10,t,]<-rbinom(nsims,(a[[t-1]]$count_n1F+a[[t-1]]$count_nadF), 
                                        ReintroSiteParams$phiad[,t])#a[[t-1]]$phiad)

      #track the number of individuals released
      INDVcounter[t]<-a[[t-1]]$counter+INDVcounter[t-1]
      #if there is another release, which one is it
      #source individuals
      #add in counter to alternative output
      
      if((INDVcounter[t]<maxINDV) &&
          alternativeABP %in% c("Alternative 4","Alternative 5", 
                                "Alternative 6", "Alternative 7")){
        SourceABP[[t]]<-sourcesite_removalA4to7(t, alternativeABP, 
                                                COUNT_NadF_premove, COUNT_NadM_premove,
                                                COUNT_N1F_premove, COUNT_N1M_premove,
                                                COUNT_NfyF, COUNT_NfyM, 
                                                ADmales=ABPmales, 
                                                ADfemales=ABPfemales, 
                                                FYfemales=ABPFYfemales, 
                                                FYmales=ABPFYmales,
                                                INDVcounter[t], maxINDV)
        
        COUNT_NadF_premove[,t,]<-SourceABP[[t]]$COUNT_NadF_premove[,t,]
        COUNT_NadM_premove[,t,]<-SourceABP[[t]]$COUNT_NadM_premove[,t,]
      }else{}
      
      if((INDVcounter[t]<maxINDV) && 
         alternativeADY %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
        SourceADY[[t]]<-sourcesite_removalA1to3(t, alternative=alternativeADY,
                                             COUNT_NadF_premove, COUNT_NadM_premove,
                                             COUNT_N1F_premove, COUNT_N1M_premove,
                                             COUNT_NfyF, COUNT_NfyM,
                                             ADmales=ADYmales, ADfemales=ADYfemales,
                                             INDVcounter=INDVcounter[t], maxINDV)
        
        COUNT_NadF_premove[,t,]<-SourceADY[[t]]$COUNT_NadF_premove[,t,]
        COUNT_NadM_premove[,t,]<-SourceADY[[t]]$COUNT_NadM_premove[,t,]
      }else{}
      

      
      modelmoves[[t]]<-modelMovesFN(t, moveProbs, COUNT_N1M_premove, COUNT_N1F_premove,
                                    COUNT_NadM_premove, COUNT_NadF_premove,COUNT_nsites,
                                    n.future, nsims=nsims)
      for(site in 1:9){
        COUNT_N1M[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1M_go[1:COUNT_nsites, site,t, ])
        COUNT_N1F[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1F_go[1:COUNT_nsites, site,t, ])
        COUNT_NadM[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadM_go[1:COUNT_nsites, site,t, ])
        COUNT_NadF[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadF_go[1:COUNT_nsites, site,t, ])
        # COUNT_N1M[site, t,] <- COUNT_N1M_premove[site, t,]
        # COUNT_N1F[site, t,] <- COUNT_N1F_premove[site, t,]
        # COUNT_NadM[site, t,] <- COUNT_NadM_premove[site, t,]
        # COUNT_NadF[site, t,] <- COUNT_NadF_premove[site, t,]
        
        COUNT_NtotM[site, t,] <- COUNT_NadM[site, t,] + COUNT_N1M[site, t,]
        COUNT_NtotF[site, t,] <- COUNT_NadF[site, t,] + COUNT_N1F[site, t,]
      }
      COUNT_N1M[10,t,]<-COUNT_N1M_premove[10,t,]
      COUNT_N1F[10,t,]<-COUNT_N1F_premove[10,t,]
      COUNT_NadM[10,t,]<-COUNT_NadM_premove[10,t,]
      COUNT_NadF[10,t,]<-COUNT_NadF_premove[10,t,]
      COUNT_NtotM[10, t,] <- COUNT_NadM[10, t,] + COUNT_N1M[10, t,]
      COUNT_NtotF[10, t,] <- COUNT_NadF[10, t,] + COUNT_N1F[10, t,]
      
      #source individuals for A8-A12
      if((INDVcounter[t]<maxINDV) && 
         alternativeIND %in% c("Alternative 8", "Alternative 9", "Alternative 10",
                            "Alternative 11")){#, "Alternative 12")){
        SourceIND[[t]]<-sourcesite_removalA8to12(t, alternativeIND, COUNT_NindF, COUNT_NindM,
                                              COUNT_N1F,COUNT_N1M, phiHY,
                                              COUNT_NadF, COUNT_NadM,
                                              COUNT_NtotF, COUNT_NtotM,
                                              Indfemales, Indmales,
                                              #ADmales, ADfemales,
                                              INDVcounter=INDVcounter[t], maxINDV=maxINDV,
                                              nsims=nsims)
        COUNT_NadF[,t,]<-SourceIND[[t]]$COUNT_NadF[,t,]
        COUNT_NadM[,t,]<-SourceIND[[t]]$COUNT_NadM[,t,]
        COUNT_N1F[,t,]<-SourceIND[[t]]$COUNT_N1F[,t,]
        COUNT_N1M[,t,]<-SourceIND[[t]]$COUNT_N1M[,t,]
        COUNT_N1F[,t,]<-SourceIND[[t]]$COUNT_N1F[,t,]
        COUNT_NtotF[,t,]<-SourceIND[[t]]$COUNT_NtotF[,t,]
        COUNT_NtotM[,t,]<-SourceIND[[t]]$COUNT_NtotM[,t,]
      }else{}
      
      #I dont think this is necessary
      # fec[,10]<-a[[t-1]]$fec
      # phi1[,10]<-a[[t-1]]$phij
      # phiad[,10]<-a[[t-1]]$phiad
      

      if(INDVcounter[t]<maxINDV){
        #simulate release strats
        a[[t]]<-SimReleaseStrat(alternativeABP=alternativeABP, 
                                alternativeADY=alternativeADY,
                                alternativeIND=alternativeIND, 
                                siteR=siteR, SourceABP=SourceABP, SourceADY=SourceADY, 
                                SourceIND=SourceIND, 
                                nsims=nsims, relStrat=relStrat, fec=fec, t=t, 
                                phiadR=ReintroSiteParams$phiad[,t],
                                phijR=ReintroSiteParams$phij[,t],
                                fecR=ReintroSiteParams$fec[,t])
      }
    }
    if(t>3){
      

      phi1[,10]<-ReintroSiteParams$phij[,t] 
      phiad[,10]<-ReintroSiteParams$phiad[,t] 
      fec[,10]<-ReintroSiteParams$fec[,t] 
      
      modelouts<-SourceFN(nsims=nsims)
      phi1[,1:9]<-modelouts$tmp_CMR_true.phi1
      phiad[,1:9]<-modelouts$tmp_CMR_true.phi2
      phiHY[,1:9]<-modelouts$tmp_CMR_true.phi12
      fec[,1:9]<-modelouts$tmp_NEST_fec
      
      moveProbs<-moveprobsFN(nsites=9, mu.psi1=modelouts$mu.psi1, mu.psi3=modelouts$mu.psi3, 
                             eps.psi=modelouts$eps.psi, beta.D=modelouts$beta.D,
                             nsims=nsims)
      if(INDVcounter[t-1]<maxINDV){

        N1F_temprel<-a[[t-1]]$COUNT_N1F_premove#rpois(nsims, tempRel)
        N1M_temprel<-a[[t-1]]$COUNT_N1M_premove
        #for combos - above will be a[[t-1]]$COUNT_N1M_premove directly
        
        
        NadM_temprel<-rbinom(nsims,(a[[t-1]]$count_n1M+a[[t-1]]$count_nadM), 
                            ReintroSiteParams$phiad[,t])#  a[[t-1]]$phiad)
        NadF_temprel<-rbinom(nsims,(a[[t-1]]$count_n1F+a[[t-1]]$count_nadF), 
                            ReintroSiteParams$phiad[,t])#  a[[t-1]]$phiad)
      }else{}
      
      for (site in 1:10) {
        #add in carrying capacity like above
        temp<-ifelse(COUNT_NtotF[site,t-1,]>K[site,],fec[,site]*0, fec[,site])
        COUNT_lambda[site,t,] <- (temp*COUNT_N1F[site, t - 1, ]+temp*COUNT_NadF[site, t - 1, ]) * phi1[, site]
      }
      
      for(site in 1:10){
        COUNT_N1M_premove[site,t,] <- rpois(nsims, COUNT_lambda[site,t,]) #independent young?
        COUNT_N1F_premove[site,t,] <- rpois(nsims, COUNT_lambda[site,t,]) #independent young?
        
        COUNT_NadM_premove[site,t,]<-rbinom(nsims, COUNT_NadM[site,t-1,], phiad[,site])
        COUNT_NadF_premove[site,t,]<-rbinom(nsims, COUNT_NadF[site,t-1,], phiad[,site])
        COUNT_NfyM[site,t,]<-rbinom(nsims, COUNT_N1M[site,t-1,], phiad[,site])
        COUNT_NfyF[site,t,]<-rbinom(nsims, COUNT_N1F[site,t-1,], phiad[,site])
        COUNT_NadM_premove[site,t,] <- COUNT_NadM_premove[site,t,]+COUNT_NfyM[site,t,]
        COUNT_NadF_premove[site,t,] <- COUNT_NadF_premove[site,t,]+COUNT_NfyF[site,t,]
        
      }
      if(INDVcounter[t-1]<maxINDV){
        INDVcounter[t]<-INDVcounter[t-1]+a[[t-1]]$counter
      }else{
        INDVcounter[t]<-INDVcounter[t-1]
      }
      
      if((INDVcounter[t]<maxINDV) && 
          alternativeABP %in% c("Alternative 4",
                                "Alternative 5", "Alternative 6", "Alternative 7")){
        SourceABP[[t]]<-sourcesite_removalA4to7(t, alternativeABP, 
                                                COUNT_NadF_premove, COUNT_NadM_premove,
                                                COUNT_N1F_premove, COUNT_N1M_premove,
                                                COUNT_NfyF, COUNT_NfyM, 
                                                ADmales=ABPmales, 
                                                ADfemales=ABPfemales, 
                                                FYfemales=ABPFYfemales, 
                                                FYmales=ABPFYmales,
                                                INDVcounter[t], maxINDV)
        
        COUNT_NadF_premove[,t,]<-SourceABP[[t]]$COUNT_NadF_premove[,t,]
        COUNT_NadM_premove[,t,]<-SourceABP[[t]]$COUNT_NadM_premove[,t,]
      }else{}
      
      if((INDVcounter[t]<maxINDV) && 
         alternativeADY %in% c("Alternative 1", "Alternative 2",
                            "Alternative 3")){
        SourceADY[[t]]<-sourcesite_removalA1to3(t, alternative=alternativeADY,
                                             COUNT_NadF_premove, COUNT_NadM_premove,
                                             COUNT_N1F_premove, COUNT_N1M_premove,
                                             COUNT_NfyF, COUNT_NfyM,
                                             ADmales=ADYmales, 
                                             ADfemales=ADYfemales,
                                             INDVcounter=INDVcounter[t], maxINDV)
        
        COUNT_NadF_premove[,t,]<-SourceADY[[t]]$COUNT_NadF_premove[,t,]
        COUNT_NadM_premove[,t,]<-SourceADY[[t]]$COUNT_NadM_premove[,t,]
      }else{}
      

      modelmoves[[t]]<-modelMovesFN(t, moveProbs, COUNT_N1M_premove, COUNT_N1F_premove,
                                    COUNT_NadM_premove, COUNT_NadF_premove,COUNT_nsites,
                                    n.future, nsims=nsims)
      for(site in 1:9){
        COUNT_N1M[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1M_go[1:COUNT_nsites, site,t, ])
        COUNT_N1F[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1F_go[1:COUNT_nsites, site,t, ])
        
        COUNT_NadM[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadM_go[1:COUNT_nsites, site,t, ])
        COUNT_NadF[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadF_go[1:COUNT_nsites, site,t, ])

        
        COUNT_NtotM[site, t,] <- COUNT_NadM[site, t,] + COUNT_N1M[site, t,]
        COUNT_NtotF[site, t,] <- COUNT_NadF[site, t,] + COUNT_N1F[site, t,] 
      }
      if(INDVcounter[t-1]<maxINDV){
        COUNT_N1M[10,t,]<-COUNT_N1M_premove[10,t,]+N1M_temprel
        COUNT_N1F[10,t,]<-COUNT_N1F_premove[10,t,]+N1F_temprel
        COUNT_NadM[10,t,]<-COUNT_NadM_premove[10,t,]+NadM_temprel
        COUNT_NadF[10,t,]<-COUNT_NadF_premove[10,t,]+NadF_temprel
        COUNT_NtotM[10, t,] <- COUNT_NadM[10, t,] + COUNT_N1M[10, t,]
        COUNT_NtotF[10, t,] <- COUNT_NadF[10, t,] + COUNT_N1F[10, t,] 
      }else{
        COUNT_N1M[10,t,]<-COUNT_N1M_premove[10,t,]
        COUNT_N1F[10,t,]<-COUNT_N1F_premove[10,t,]
        COUNT_NadM[10,t,]<-COUNT_NadM_premove[10,t,]
        COUNT_NadF[10,t,]<-COUNT_NadF_premove[10,t,]
        COUNT_NtotM[10, t,] <- COUNT_NadM[10, t,] + COUNT_N1M[10, t,]
        COUNT_NtotF[10, t,] <- COUNT_NadF[10, t,] + COUNT_N1F[10, t,] 
      }
      
      if((INDVcounter[t]<maxINDV) && 
         alternativeIND %in% c("Alternative 8", "Alternative 9", "Alternative 10",
                            "Alternative 11")){
        SourceIND[[t]]<-sourcesite_removalA8to12(t, alternativeIND, COUNT_NindF, COUNT_NindM,
                                              COUNT_N1F,COUNT_N1M, phiHY,
                                              COUNT_NadF, COUNT_NadM,
                                              COUNT_NtotF, COUNT_NtotM,
                                              Indfemales, Indmales,
                                              #ADmales, ADfemales, 
                                              maxINDV, INDVcounter=INDVcounter[t], 
                                              nsims=nsims)
        COUNT_NadF[,t,]<-SourceIND[[t]]$COUNT_NadF[,t,]
        COUNT_NadM[,t,]<-SourceIND[[t]]$COUNT_NadM[,t,]
        COUNT_N1F[,t,]<-SourceIND[[t]]$COUNT_N1F[,t,]
        COUNT_N1M[,t,]<-SourceIND[[t]]$COUNT_N1M[,t,]
        COUNT_N1F[,t,]<-SourceIND[[t]]$COUNT_N1F[,t,]
        COUNT_NtotF[,t,]<-SourceIND[[t]]$COUNT_NtotF[,t,]
        COUNT_NtotM[,t,]<-SourceIND[[t]]$COUNT_NtotM[,t,]
      }else{}
      
      if(INDVcounter[t]<maxINDV){
        #simulate release strats
        a[[t]]<-SimReleaseStrat(alternativeABP=alternativeABP, 
                                alternativeADY=alternativeADY,
                                alternativeIND=alternativeIND, 
                                siteR=siteR, SourceABP=SourceABP, SourceADY=SourceADY, 
                                SourceIND=SourceIND, 
                                nsims=nsims, relStrat=relStrat, fec=fec, t=t, 
                                phiadR=ReintroSiteParams$phiad[,t],
                                phijR=ReintroSiteParams$phij[,t],
                                fecR=ReintroSiteParams$fec[,t])
      }else{}
    }
  }
  
  out<-list(COUNT_NadM=COUNT_NadM, COUNT_NadF=COUNT_NadF, 
            COUNT_N1M=COUNT_N1M, COUNT_N1F=COUNT_N1F, 
            INDVcounter=INDVcounter, SourceABP=SourceABP, SourceADY=SourceADY, 
            SourceIND=SourceIND, ReintroSiteParams=ReintroSiteParams)
  out
}
# 

# alls2<-read.csv(here("scripts/Simulation_updated/alls2.csv"))
# test<-SimAltsPop(alternativeABP=alls2$ABPalt[1],
#                  alternativeADY=alls2$ADYalt[1],
#                  alternativeIND=alls2$INDalt[1],
#                  siteR=alls2$sites[1], relStrat=alls2$strats[1],
#                  ABPmales=alls2$ABPnum[1], ABPfemales=alls2$ABPnum[1],
#                  ABPFYmales=0,ABPFYfemales=0,
#                  ADYmales=alls2$ADYnum, ADYfemales=alls2$ADYnum[1],
#                  Indmales=alls2$INDnum[1],Indfemales=alls2$INDnum[1],
#                  nsims=45000,n.future=25,maxINDV=alls2$maxIND[1])
# 
# mean(test$COUNT_N1F[10,11,]+test$COUNT_N1M[10,11,])
# rowSums(test$COUNT_NadM[10,,], na.rm=T)/15000
# test$INDVcounter
# # alternativeABP, alternativeADY, alternativeIND,
# # siteR, #ADmales, ADfemales, FYmales, FYfemales, 
# # relStrat,
# # ABPmales, ABPfemales, ABPFYmales, ABPFYfemales,
# # ADYmales, ADYfemales,
# # Indfemales, Indmales, #supplement,  
# # nsims, n.future, maxINDV
# 
# 
# library(foreach)
# library(doParallel)
# ncores<-detectCores()
# cluster<-makeCluster(ncores-2)
# registerDoParallel(cluster)
# # How many times will the loop run
# n_iterations <- c("a","b","c","d")
# m_iterations<-c("w","x","y","z")
# # To save the results
# results <- list()
# # Use foreach and %dopar% to run the loop in parallel
# results <- foreach(i = 1:length(n_iterations)) %dopar% {
#   # Store the results
#   results[i] <- n_iterations[i]
# }
# # Don't fotget to stop the cluster
# stopCluster(cl = cluster)
# 
# 
# sites<-c("Mima Mounds", "Glacial Heritage", "Scatter Creek",
#         "Violet Prairie", "West Rocky")
# strats<-c("ABPonly", "ADYonly", "INDonly",
#           "ABP+IND", "ABP+ADY","ADY+IND",
#           "ABP+ADY+IND")
# maxIND<-c(50,100,150)
# alls<-expand.grid(sites, strats, maxIND[2:3])
# alls<-rbind(alls, expand.grid(sites, strats[1:3], maxIND[1]))
# 
# 
# 
# alls$ABPnum<-0
# alls$ADYnum<-0
# alls$INDnum<-0
# 
# colnames(alls)<-c("sites","strats","maxIND",
#                   "ABPnum","ADYnum","INDnum")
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
# 
# library(foreach)
# library(doParallel)
# ncores<-detectCores()
# cluster<-makeCluster(ncores-2)
# registerDoParallel(cluster)
# # How many times will the loop run
# # To save the results
# #results <- list()
# # siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,6), ADfemales=c(0,6),
# #                     FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
# #                     year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
# # saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_nosupp.RDS")))
# # Use foreach and %dopar% to run the loop in parallel
# results <- foreach(i = 1:length(alls[,1])) %dopar% {
#   # Store the results
#   #results[i] <- alls[i,]
#   library(here)
#   results<-alls[i,]
#   saveRDS(results, here("results/SimulationUpdated/Test",
#                         paste0(alls$sites[i],"_",alls$strats[i],"_",alls$maxIND[i],".RDS")))
#   
# }
# # Don't fotget to stop the cluster
# stopCluster(cl = cluster)
# 
# #test the counter#tclusterest the counter
# test<-SimAltsPop(alternative="Alternative 6", siteR="Mima Mounds", 
#                  ADmales=2, ADfemales=2,
#                  FYmales=5, FYfemales=5, 
#                  Indfemales=0, Indmales=0, 
#                  supplement=T, 
#                  n.future=10, nsims=15000, maxINDV=100)
# 
# test$INDVcounter[,1]
# test2GH<-SimAltsPop(alternative="Alternative 9", siteR="Glacial Heritage", 
#                     ADmales=0, ADfemales=0,
#                     FYmales=0, FYfemales=0, 
#                     Indfemales=10, Indmales=10, 
#                     supplement=T, 
#                     n.future=10, nsims=15000, maxAD=50)
# 
# 
# #write a function that does by site, across alternatives, with release numbers for 
# #each alternative 
# 
# #Initial release 6, nosupplement
# alternatives<-c("Alternative 1", "Alternative 2", "Alternative 3", "Alternative 4",
#                 "Alternative 5", "Alternative 6", "Alternative 7", "Alternative 8",
#                 "Alternative 9", "Alternative 10","Alternative 11", "Alternative 12")
# for(i in 1:length(alternatives)){
#   if(alternatives[i] %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,6), ADfemales=c(0,6),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_nosupp.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 4", "Alternative 5", 
#                                    "Alternative 7")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,6), ADfemales=c(0,6),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_nosupp.RDS")))
#   }else if(alternatives[i] == "Alternative 6"){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,3), ADfemales=c(0,3),
#                         FYmales=c(0,3), FYfemales=c(0,3), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_nosupp.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 8","Alternative 9", "Alternative 10","Alternative 11")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,0), ADfemales=c(0,0),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,6), Indmales=c(0,6), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_nosupp.RDS")))
#   }else if (alternatives[i]=="Alternative 12"){
#     siteout12<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,2), ADfemales=c(0,2),
#                           FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,6), Indmales=c(0,6), supplement=F, 
#                           year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_nosupp.RDS")))
#   }
# }
# 
# #initial release of 6, with supplement A13
# for(i in 1:length(alternatives)){
#   if(alternatives[i] %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,6,5,5,5), ADfemales=c(0,6,5,5,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,4,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_supp_est13.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 4", "Alternative 5", 
#                                    "Alternative 7")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,6,5,5,5), ADfemales=c(0,6,5,5,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,4,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_supp_est13.RDS")))
#   }else if(alternatives[i] == "Alternative 6"){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,3,2,3,2), ADfemales=c(0,3,2,3,2),
#                         FYmales=c(0,3,3,2,3), FYfemales=c(0,3,3,2,3), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,4,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_supp_est13.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 8","Alternative 9", "Alternative 10","Alternative 11")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,0), ADfemales=c(0,0),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,6,5,5,5), Indmales=c(0,6,5,5,5), supplement=T, 
#                         year=c(3,4,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_supp_est13.RDS")))
#   }else if (alternatives[i]=="Alternative 12"){
#     siteout12<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,2,1,1,1), ADfemales=c(0,2,1,1,1),
#                           FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,4,4,4,4), Indmales=c(0,4,4,4,4), supplement=T, 
#                           year=c(3,4,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_supp_est13.RDS")))
#   }
# }
# 
# #initial release of 6, with supplement, A14
# for(i in 1:length(alternatives)){
#   if(alternatives[i] %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,6,5,5,5), ADfemales=c(0,6,5,5,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,4,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_supp_est14.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 4", "Alternative 5", 
#                                    "Alternative 7")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,6,5,5,5), ADfemales=c(0,6,5,5,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,4,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_supp_est14.RDS")))
#   }else if(alternatives[i] == "Alternative 6"){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,3,2,3,2), ADfemales=c(0,3,2,3,2),
#                         FYmales=c(0,3,3,2,3), FYfemales=c(0,3,3,2,3), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,4,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_supp_est14.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 8","Alternative 9", "Alternative 10","Alternative 11")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,0), ADfemales=c(0,0),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,6,5,5,5), Indmales=c(0,6,5,5,5), supplement=T, 
#                         year=c(3,4,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_supp_est14.RDS")))
#   }else if (alternatives[i]=="Alternative 12"){
#     siteout12<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,2,1,1,1), ADfemales=c(0,2,1,1,1),
#                           FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,4,4,4,4), Indmales=c(0,4,4,4,4), supplement=T,  
#                           year=c(3,4,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel6_supp_est14.RDS")))
#   }
# }
# 
# ##############################
# #initial year 10, no supplement
# for(i in 1:length(alternatives)){
#   if(alternatives[i] %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,10), ADfemales=c(0,10),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_nosupp.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 4", "Alternative 5", 
#                                    "Alternative 7")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,10), ADfemales=c(0,10),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_nosupp.RDS")))
#   }else if(alternatives[i] == "Alternative 6"){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,5), ADfemales=c(0,5),
#                         FYmales=c(0,5), FYfemales=c(0,5), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_nosupp.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 8","Alternative 9", "Alternative 10","Alternative 11")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=0, ADfemales=0,
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,10), Indmales=c(0,10), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_nosupp.RDS")))
#   }else if (alternatives[i]=="Alternative 12"){
#     siteout12<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,2), ADfemales=c(0,2),
#                           FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,8), Indmales=c(0,8), supplement=F, 
#                           year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_nosupp.RDS")))
#   }
# }
# 
# #Initial release 10, supplement A13
# for(i in 1:length(alternatives)){
#   if(alternatives[i] %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,10,5,0,5), ADfemales=c(0,10,5,0,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est13.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 4", "Alternative 5", 
#                                    "Alternative 7")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,10,5,0,5), ADfemales=c(0,10,5,0,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est13.RDS")))
#   }else if(alternatives[i] == "Alternative 6"){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,5,2,0,3), ADfemales=c(0,5,2,0,3),
#                         FYmales=c(0,5,3,0,2), FYfemales=c(0,5,3,0,2), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est13.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 8","Alternative 9", "Alternative 10","Alternative 11")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,0), ADfemales=c(0,0),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,10,5,0,5), Indmales=c(0,10,5,0,5), supplement=T, 
#                         year=c(3,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est13.RDS")))
#   }else if (alternatives[i]=="Alternative 12"){
#     siteout12<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,2,1,0,1), ADfemales=c(0,2,1,0,1),
#                           FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,8,4,0,4), Indmales=c(0,8,4,0,4), supplement=T, 
#                           year=c(3,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est13.RDS")))
#   }
# }
# #Initial release 10, supplement A14
# for(i in 1:length(alternatives)){
#   if(alternatives[i] %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,10,5,0,5), ADfemales=c(0,10,5,0,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est14.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 4", "Alternative 5", 
#                                    "Alternative 7")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,10,5,0,5), ADfemales=c(0,10,5,0,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est14.RDS")))
#   }else if(alternatives[i] == "Alternative 6"){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,5,2,0,3), ADfemales=c(0,5,2,0,3),
#                         FYmales=c(0,5,3,0,2), FYfemales=c(0,5,3,0,2), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(3,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est14.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 8","Alternative 9", "Alternative 10","Alternative 11")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,0), ADfemales=c(0,0),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,10,5,0,5), Indmales=c(0,10,5,0,5), supplement=T, 
#                         year=c(3,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est14.RDS")))
#   }else if (alternatives[i]=="Alternative 12"){
#     siteout12<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,2,1,0,1), ADfemales=c(0,2,1,0,1),
#                           FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,8,4,0,4), Indmales=c(0,8,4,0,4), supplement=T, 
#                           year=c(3,5), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est14.RDS")))
#   }
# }
# 
# ####################
# #initial year 15, no supplement
# for(i in 1:length(alternatives)){
#   if(alternatives[i] %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,15), ADfemales=c(0,15),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_nosupp.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 4", "Alternative 5", 
#                                    "Alternative 7")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,15), ADfemales=c(0,15),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_nosupp.RDS")))
#   }else if(alternatives[i] == "Alternative 6"){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,7), ADfemales=c(0,7),
#                         FYmales=c(0,8), FYfemales=c(0,8), Indfemales=c(0,0), Indmales=c(0,0), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_nosupp.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 8","Alternative 9", "Alternative 10","Alternative 11")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR,Indfemales=c(0,0), Indmales=c(0,0),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,15), Indmales=c(0,15), supplement=F, 
#                         year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_nosupp.RDS")))
#   }else if (alternatives[i]=="Alternative 12"){
#     siteout12<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,3), ADfemales=c(0,3),
#                           FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,12), Indmales=c(0,12), supplement=F, 
#                           year=c(2), suppyear=c(2), n.future=20, nsims=15000, est_alternative="")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_nosupp.RDS")))
#   }
# }
# 
# ####################
# #initial year 15, supplement and A13
# for(i in 1:length(alternatives)){
#   if(alternatives[i] %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,15,0,5), ADfemales=c(0,15,0,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(4), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_supp_est13.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 4", "Alternative 5", 
#                                    "Alternative 7")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,15,0,5), ADfemales=c(0,15,0,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(4), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_supp_est13.RDS")))
#   }else if(alternatives[i] == "Alternative 6"){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,7,0,3), ADfemales=c(0,7,0,3),
#                         FYmales=c(0,8,0,2), FYfemales=c(0,8,0,2), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(4), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_supp_est13.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 8","Alternative 9", "Alternative 10","Alternative 11")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR,ADfemales=c(0,0), ADmales=c(0,0),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,15,0,5), Indmales=c(0,15,0,5), supplement=T, 
#                         year=c(4), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_supp_est13.RDS")))
#   }else if (alternatives[i]=="Alternative 12"){
#     siteout12<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,3,0,1), ADfemales=c(0,3,0,1),
#                           FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,12,0,4), Indmales=c(0,12,0,4), supplement=T, 
#                           year=c(4), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 13")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel10_supp_est13.RDS")))
#   }
# }
# 
# #initial year 15, supplement and A14
# for(i in 1:length(alternatives)){
#   if(alternatives[i] %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,15,0,5), ADfemales=c(0,15,0,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(4), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_supp_est14.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 4", "Alternative 5", 
#                                    "Alternative 7")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,15,0,5), ADfemales=c(0,15,0,5),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(4), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_supp_est14.RDS")))
#   }else if(alternatives[i] == "Alternative 6"){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,7,0,3), ADfemales=c(0,7,0,3),
#                         FYmales=c(0,8,0,2), FYfemales=c(0,8,0,2), Indfemales=c(0,0), Indmales=c(0,0), supplement=T, 
#                         year=c(4), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_supp_est14.RDS")))
#   }else if (alternatives[i] %in% c("Alternative 8","Alternative 9", "Alternative 10","Alternative 11")){
#     siteout<-SimAltsPop(alternative=alternatives[i], siteR=siteR,ADfemales=c(0,0), ADmales=c(0,0),
#                         FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,15,0,5), Indmales=c(0,15,0,5), supplement=T, 
#                         year=c(4), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_supp_est14.RDS")))
#   }else if (alternatives[i]=="Alternative 12"){
#     siteout12<-SimAltsPop(alternative=alternatives[i], siteR=siteR, ADmales=c(0,3,0,1), ADfemales=c(0,3,0,1),
#                           FYmales=c(0,0), FYfemales=c(0,0), Indfemales=c(0,12,0,4), Indmales=c(0,12,0,4), supplement=T, 
#                           year=c(4), suppyear=c(5,6), n.future=20, nsims=15000, est_alternative="Alternative 14")
#     saveRDS(siteout, here("SimOutFiles",paste0(siteR, "_", alternatives[i],"_rel15_supp_est14.RDS")))
#   }
# }
# 
# 
# 
# 
# 
# 
# 
# 
# 
# alternative<-"Alternative 1"
# est_alternative<-""#"Alternative 14"
# siteR<-"Violet Prairie"
# ADmales<-ADfemales<-c(0,10,5,5)
# FYmales<-FYfemales<-c(0,0,0,0)
# Indfemales<-Indmales<-c(0,0,0,0)
# supplement<-T
# year<-c(3,4)
# suppyear<-c(5)
# n.future<-15
# nsims<-15000
# Rsite<-"Violet Prairie"
# 
# 
# 
# # SimByAltFN<-function(){
# #   simsbyalt<-NULL
# #   alternatives<-c()
# #   for(i in 1:length(alternatives)){
# #     simsbyalt[[i]]<-
# #   }
# # }
# #and a sims by site
# 
# 
# 
# apply(test$COUNT_N1M[10,,],1,mean, na.rm=T)
# apply(COUNT_N1F[10,,],1,mean, na.rm=T)
# apply(COUNT_NadM[10,,],1,mean)
# apply(COUNT_NadF[10,,],1,mean)
# apply(COUNT_NtotM[10,,],1,mean)
# apply(COUNT_NtotF[10,,],1,mean)
# 
# low<-apply((test$COUNT_NadM[10,3:21,]+test$COUNT_NadF[10,3:21,]),1,quantile, c(0.05))
# mean<-apply((test$COUNT_NadM[10,3:21,]+test$COUNT_NadF[10,3:21,]),1,mean)
# high<-apply((test$COUNT_NadM[10,3:21,]+test$COUNT_NadF[10,3:21,]),1,quantile, c(0.95))
# plot(high, ylim=c(0,max(high)))
# points(mean, type="l")
# points(low)
# 
# 
# apply(COUNT_NadM[1,,],1,mean)
# apply(COUNT_NadF[1,,],1,mean, na.rm=T)
# 
# 
# #expected monetary/bird value
# length(which(COUNT_N1M[10,3:11,]>0))/(15000*9) #persistence
# 1-length(which(COUNT_N1M[10,3:6,]>0))/(15000*4) #extinction
# 
# #length(which(COUNT_N1M[s_site,2:6,]>0))/(15000*5)
# 
# 
# 
# 
