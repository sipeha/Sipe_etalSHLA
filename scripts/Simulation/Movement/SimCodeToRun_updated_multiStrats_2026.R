
library(here); library(nimble); library(dplyr); library(tidyr)
SHLAParams<-read.csv(here("data/Simulation/SHLAParams.csv"))
source(here("scripts/Simulation/Movement/FunctionsforSim_updated_multistrats_2026.R")) 
area<-read.csv(here("data/Simulation/area_updated.csv"))



SimAltsPop<-function(alternativeABP, alternativeADY, alternativeIND,
                     siteR, 
                     relStrat,
                     ABPmales, ABPfemales, ABPFYmales, ABPFYfemales,
                     ADYmales, ADYfemales,
                     Indfemales, Indmales, #supplement,  
                     nsims, n.future, maxINDV){
  #need to match this to the site
  survsites<-c("13DIV", "GAAF", "MAFB","OA","R50","R52","R76","SAAF","TN","MM","GH","VP","SC","WR")
  area <- area[match(survsites, area$SiteCode), ]
  area_R<-rbind(area[1:9,],area[which(area$Site==siteR),])

  propover_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Proportion Overlap", 
                                       SHLAParams$Alternative=="All", SHLAParams$Site=="All")
  propover<-replicate(nsims, rgammamix(alpha=propover_temp$alphas, beta=propover_temp$betas, num_ex=4))
  
  propsuit_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Proportion Suitable", 
                                       SHLAParams$Alternative=="All", SHLAParams$Site=="All")
  propsuit<-replicate(nsims, rbetamix(alpha=propsuit_temp$alphas, beta=propsuit_temp$betas, num_ex=4))
  
  
  #reported typical territory size across regions, in acres
  terrsize<-3.5
  K<-matrix(nrow=length(area_R$Site), ncol=nsims)
  for(i in 1:length(K[,1])){
    K[i,]<-(area_R$Area.ac.[i]*propsuit*propover)/(terrsize)
  }
  
  sites<-9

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
  
  COUNT_N1M <- array(NA, dim = c(10, n.future+1, nsims)) 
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
  
  a<-SourceABP<-SourceADY<-SourceIND<-NULL 
  INDVcounter<-numeric(n.future+1)
  
  for (t in 2:(n.future+1)){
    if(t==2){
      moveProbs<-moveprobsFN(nsites=9, mu.psi1=sourceone$mu.psi1, mu.psi3=sourceone$mu.psi3, 
                             eps.psi=sourceone$eps.psi, beta.D=sourceone$beta.D,
                             nsims=nsims, distmat=distmat)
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
        COUNT_NadM_premove[site,t,] <- COUNT_NadM_premove[site,t,]
        COUNT_NadF_premove[site,t,] <- COUNT_NadF_premove[site,t,]
      }
      #source individuals for A1-7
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
                                               INDVcounter[t], maxINDV)
          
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
                            "Alternative 11")){ 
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
      
      
      #Here would be first instance of including new site:
      # moveProbs<-moveprobsFN(nsites=9, mu.psi1=modelouts$mu.psi1, mu.psi3=modelouts$mu.psi3,
      #                        eps.psi=modelouts$eps.psi, beta.D=modelouts$beta.D,
      #                        nsims=nsims, distmat=distmat)
      distmatR<-DistMatFN(releasesite=siteR)
      moveProbs<-moveprobsFN(nsites=10, mu.psi1=modelouts$mu.psi1, mu.psi3=modelouts$mu.psi3, 
                             eps.psi=cbind(modelouts$eps.psi, rowSums(modelouts$eps.psi)/nsims),
                             beta.D=modelouts$beta.D,
                             nsims=nsims, distmat=distmatR)
      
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

      COUNT_N1M_premove[10,t,]<-a[[t-1]]$COUNT_N1M_premove
      COUNT_N1F_premove[10,t,]<-a[[t-1]]$COUNT_N1F_premove

      
      COUNT_NadM_premove[10,t,]<-rbinom(nsims,(a[[t-1]]$count_n1M+a[[t-1]]$count_nadM), 
                                        ReintroSiteParams$phiad[,t])# a[[t-1]]$phiad)
      COUNT_NadF_premove[10,t,]<-rbinom(nsims,(a[[t-1]]$count_n1F+a[[t-1]]$count_nadF), 
                                        ReintroSiteParams$phiad[,t])#a[[t-1]]$phiad)

      #track the number of individuals released
      INDVcounter[t]<-a[[t-1]]$counter+INDVcounter[t-1]
      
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
      

      
      # modelmoves[[t]]<-modelMovesFN(t, moveProbs, COUNT_N1M_premove, COUNT_N1F_premove,
      #                               COUNT_NadM_premove, COUNT_NadF_premove,COUNT_nsites,
      #                               n.future, nsims=nsims)
      
      modelmoves[[t]]<-modelMovesR_FN(t, moveProbs, COUNT_N1M_premove, COUNT_N1F_premove,
                                      COUNT_NadM_premove, COUNT_NadF_premove,COUNT_nsites,
                                      n.future, nsims=nsims)
      for(site in 1:10){
        COUNT_N1M[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1M_go[1:COUNT_nsites, site,t, ])
        COUNT_N1F[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1F_go[1:COUNT_nsites, site,t, ])
        COUNT_NadM[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadM_go[1:COUNT_nsites, site,t, ])
        COUNT_NadF[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadF_go[1:COUNT_nsites, site,t, ])

        
        COUNT_NtotM[site, t,] <- COUNT_NadM[site, t,] + COUNT_N1M[site, t,]
        COUNT_NtotF[site, t,] <- COUNT_NadF[site, t,] + COUNT_N1F[site, t,]
      }

      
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
      
      moveProbs<-moveprobsFN(nsites=10, mu.psi1=modelouts$mu.psi1, mu.psi3=modelouts$mu.psi3, 
                             eps.psi=cbind(modelouts$eps.psi, rowSums(modelouts$eps.psi)/nsims),
                             beta.D=modelouts$beta.D,
                             nsims=nsims, distmat=distmatR)
      

      if(INDVcounter[t-1]<maxINDV){

        N1F_temprel<-a[[t-1]]$COUNT_N1F_premove
        N1M_temprel<-a[[t-1]]$COUNT_N1M_premove

        
        NadM_temprel<-rbinom(nsims,(a[[t-1]]$count_n1M+a[[t-1]]$count_nadM), 
                            ReintroSiteParams$phiad[,t])
        NadF_temprel<-rbinom(nsims,(a[[t-1]]$count_n1F+a[[t-1]]$count_nadF), 
                            ReintroSiteParams$phiad[,t])
      }else{}
      
      for (site in 1:10) {
        #add in carrying capacity like above
        temp<-ifelse(COUNT_NtotF[site,t-1,]>K[site,],fec[,site]*0, fec[,site])
        COUNT_lambda[site,t,] <- (temp*COUNT_N1F[site, t - 1, ]+temp*COUNT_NadF[site, t - 1, ]) * phi1[, site]
      }
      
      for(site in 1:10){
        COUNT_N1M_premove[site,t,] <- rpois(nsims, COUNT_lambda[site,t,]) 
        COUNT_N1F_premove[site,t,] <- rpois(nsims, COUNT_lambda[site,t,]) 
        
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
      
      if(INDVcounter[t-1]<maxINDV){
        COUNT_N1M_premove[10,t,]<-COUNT_N1M_premove[10,t,]+N1M_temprel
        COUNT_N1F_premove[10,t,]<-COUNT_N1F_premove[10,t,]+N1F_temprel
        COUNT_NadM_premove[10,t,]<-COUNT_NadM_premove[10,t,]+NadM_temprel
        COUNT_NadF_premove[10,t,]<-COUNT_NadF_premove[10,t,]+NadF_temprel

      }else{
        COUNT_N1M_premove[10,t,]<-COUNT_N1M_premove[10,t,]
        COUNT_N1F_premove[10,t,]<-COUNT_N1F_premove[10,t,]
        COUNT_NadM_premove[10,t,]<-COUNT_NadM_premove[10,t,]
        COUNT_NadF_premove[10,t,]<-COUNT_NadF_premove[10,t,]

      }

      modelmoves[[t]]<-modelMovesR_FN(t, moveProbs, COUNT_N1M_premove, COUNT_N1F_premove,
                                    COUNT_NadM_premove, COUNT_NadF_premove,COUNT_nsites,
                                    n.future, nsims=nsims)
      for(site in 1:10){
        COUNT_N1M[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1M_go[1:COUNT_nsites, site,t, ])
        COUNT_N1F[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1F_go[1:COUNT_nsites, site,t, ])
        
        COUNT_NadM[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadM_go[1:COUNT_nsites, site,t, ])
        COUNT_NadF[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadF_go[1:COUNT_nsites, site,t, ])

        
        COUNT_NtotM[site, t,] <- COUNT_NadM[site, t,] + COUNT_N1M[site, t,]
        COUNT_NtotF[site, t,] <- COUNT_NadF[site, t,] + COUNT_N1F[site, t,] 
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

