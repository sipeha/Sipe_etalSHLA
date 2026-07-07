library(here); library(nimble); library(dplyr); library(tidyr)
SHLAParams<-read.csv(here("data/Simulation/SHLAParams.csv"))
source(here("scripts/Simulation/No Movement/FunctionsforSim_updated_multistrats.R")) 
area<-read.csv(here("data/Simulation/area_updated.csv"))

SimAltsPop_SQ<-function(nsims, n.future){
  #need to match this to the site
  survsites<-c("13DIV", "GAAF", "MAFB","OA","R50","R52","R76","SAAF","TN","MM","GH","VP","SC","WR")
  survsites
  area <- area[match(survsites, area$SiteCode), ]
  area
  area_R<-rbind(area[1:9,])
  area_R
  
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
  
  
  for (t in 2:(n.future+1)){
    moveProbs<-moveprobsFN(nsites=9, mu.psi1=sourceone$mu.psi1, mu.psi3=sourceone$mu.psi3, 
                           eps.psi=sourceone$eps.psi, beta.D=sourceone$beta.D, nsims=nsims)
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
      COUNT_NadM_premove[site,t,] <- COUNT_NadM_premove[site,t,]+COUNT_NfyM[site,t,]
      COUNT_NadF_premove[site,t,] <- COUNT_NadF_premove[site,t,]+COUNT_NfyF[site,t,]
    }
    
    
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
    
  }
  
  if(t>2){
    
    modelouts<-SourceFN(nsims=nsims)
    phi1[,1:9]<-modelouts$tmp_CMR_true.phi1
    phiad[,1:9]<-modelouts$tmp_CMR_true.phi2
    phiHY[,1:9]<-modelouts$tmp_CMR_true.phi12
    fec[,1:9]<-modelouts$tmp_NEST_fec
    
    moveProbs<-moveprobsFN(nsites=9, mu.psi1=modelouts$mu.psi1, mu.psi3=modelouts$mu.psi3, 
                           eps.psi=modelouts$eps.psi, beta.D=modelouts$beta.D, 
                           nsims=nsims)
    
    for (site in 1:9) {
      #add in carrying capacity like above
      temp<-ifelse(COUNT_NtotF[site,t-1,]>K[site,],fec[,site]*0, fec[,site])
      COUNT_lambda[site,t,] <- (temp*COUNT_N1F[site, t - 1, ]+temp*COUNT_NadF[site, t - 1, ]) * phi1[, site]
      COUNT_N1M_premove[site,t,] <- rpois(nsims, COUNT_lambda[site,t,]) 
      COUNT_N1F_premove[site,t,] <- rpois(nsims, COUNT_lambda[site,t,]) 
      
      COUNT_NadM_premove[site,t,]<-rbinom(nsims, COUNT_NadM[site,t-1,], phiad[,site])
      COUNT_NadF_premove[site,t,]<-rbinom(nsims, COUNT_NadF[site,t-1,], phiad[,site])
      COUNT_NfyM[site,t,]<-rbinom(nsims, COUNT_N1M[site,t-1,], phiad[,site])
      COUNT_NfyF[site,t,]<-rbinom(nsims, COUNT_N1F[site,t-1,], phiad[,site])
      COUNT_NadM_premove[site,t,] <- COUNT_NadM_premove[site,t,]+COUNT_NfyM[site,t,]
      COUNT_NadF_premove[site,t,] <- COUNT_NadF_premove[site,t,]+COUNT_NfyF[site,t,]
      
    }
    
    modelmoves[[t]]<-modelMovesFN(t, moveProbs, COUNT_N1M_premove, COUNT_N1F_premove,
                                  COUNT_NadM_premove, COUNT_NadF_premove,COUNT_nsites,
                                  n.future,nsims=nsims)
    for(site in 1:9){
      COUNT_N1M[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1M_go[1:COUNT_nsites, site,t, ])
      COUNT_N1F[site, t,] <- colSums(modelmoves[[t]]$COUNT_N1F_go[1:COUNT_nsites, site,t, ])
      
      COUNT_NadM[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadM_go[1:COUNT_nsites, site,t, ])
      COUNT_NadF[site, t,] <- colSums(modelmoves[[t]]$COUNT_NadF_go[1:COUNT_nsites, site,t, ])

      
      COUNT_NtotM[site, t,] <- COUNT_NadM[site, t,] + COUNT_N1M[site, t,]
      COUNT_NtotF[site, t,] <- COUNT_NadF[site, t,] + COUNT_N1F[site, t,] 
    }
    
  }
  
  out<-list(COUNT_NadM=COUNT_NadM, COUNT_NadF=COUNT_NadF, 
            COUNT_N1M=COUNT_N1M, COUNT_N1F=COUNT_N1F)
  out
}