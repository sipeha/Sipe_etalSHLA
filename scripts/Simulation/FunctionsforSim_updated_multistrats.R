

library(coda)
library(postpack)
library(strex)
library(tidyverse)
library(beepr)
library(here)

#SEE SCRIPT 'ProcessAbby'sOutput_updated.R' in path: "scripts/Simulation_Updated"
# #TODO 2025: update output here with OCT 2024 - DONE
# `out-IPMocc-Oct2024-chain1` <- readRDS(here("data/Simulation/AbbyOutputsandData/out-IPMocc-Oct2024-chain1.RDS"))
# `out-IPMocc-Oct2024-chain2` <- readRDS(here("data/Simulation/AbbyOutputsandData/out-IPMocc-Oct2024-chain2.RDS"))
# `out-IPMocc-Oct2024-chain3` <- readRDS(here("data/Simulation/AbbyOutputsandData/out-IPMocc-Oct2024-chain3.RDS"))
# 
# out <- list(chain1 =`out-IPMocc-Oct2024-chain1` %>% as.mcmc(), 
#             chain2 =`out-IPMocc-Oct2024-chain1` %>% as.mcmc(),
#             chain3 = `out-IPMocc-Oct2024-chain1` %>% as.mcmc()
# ) %>% 
#   as.mcmc.list()
# 
# 
# nb <- dim(out$chain1)[1]/2
# out_wburnin <- lapply(out, function(x) x[(nrow(x)-nb+1):nrow(x), ] %>% as.mcmc()) %>% 
#   as.mcmc.list()
# out_wburnin_thinned <- post_thin(out_wburnin, keep_iters = nb) #nb/5 for abby's
# 
# rm(list=c("out-IPMocc-April2024-chain1", "out-IPMocc-Oct2024-chain3",
#           "out-IPMocc-Oct2024-chain3", "nb","out_wburnin"))


out_wburnin_thinned<-readRDS(here("data/Simulation/Bratt_etal IPM output/out_withburnin_thinned.RData"))


COUNT_N1M_samps <- post_subset(out_wburnin_thinned, "COUNT_N1M[", matrix = T, iters = F, chains = F) %>% 
  as.data.frame() %>% 
  select(contains(", 11]"))
COUNT_N1F_samps <- post_subset(out_wburnin_thinned, "COUNT_N1F[", matrix = T, iters = F, chains = F) %>% 
  as.data.frame() %>% 
  select(contains(", 11]"))
COUNT_NadM_samps <- post_subset(out_wburnin_thinned, "COUNT_NadM[", matrix = T, iters = F, chains = F) %>% 
  as.data.frame() %>% 
  select(contains(", 11]"))
COUNT_NadF_samps <- post_subset(out_wburnin_thinned, "COUNT_NadF[", matrix = T, iters = F, chains = F) %>% 
  as.data.frame() %>% 
  select(contains(", 11]"))

load(here("data/Simulation/Bratt_etal IPM output/cmrData.RData"))
distmat <- CMR_dist.mat
nsims<-(dim(out_wburnin_thinned[[1]])[1]*3)

#process abby posteriors
SourceFN<-function(nsims){
  #nsims<-(dim(out_wburnin_thinned[[1]])[1]*3)
  phi <- post_subset(out_wburnin_thinned, "mean.phi|CMR_eps.site[|CMR_sigma.year|positive", matrix = T, iters = F, chains = F) %>% 
    as.data.frame() %>% 
    pivot_longer(1:9, values_to = "Site", names_to = "SiteIndex") %>% 
    pivot_longer(1:3, values_to = "Age", names_to = "AgeIndex") %>% 
    mutate(SiteIndex = str_first_number(SiteIndex), 
           AgeIndex = str_first_number(AgeIndex)) #%>% 
  #filter(AgeIndex != 2)
  #logit(CMR_true.phi[1, s, y]) <- CMR_mean.phi[1] + CMR_eps.site[s] + CMR_eps.year[y] + CMR_positive.correction 
  
  out <- post_subset(out_wburnin_thinned, "NEST") 
  out <- post_subset(out, "beta0|eps.site|mean|sigma.year", matrix = T, iters = F, chains = F) %>% 
    as.data.frame() %>% 
    select(-c(4:5))
  out_fledge <- out %>% select(contains(".f")) 
  out_renest <- out %>% select(contains(".r"))
  out_nest <- out %>% select(!contains(".r") & !contains(".f"))
  # NEST_fec[s,y] <- 1/2 * NEST_lambda.r[s,y] * NEST_lambda.f[s,y] * expit(NEST_beta0[1]+NEST_eps.site[s]+NEST_eps.year[y])^NEST_laymid * expit(NEST_beta0[2]+NEST_eps.site[s]+NEST_eps.year[y])^NEST_incmid * expit(NEST_beta0[3]+NEST_eps.site[s]+NEST_eps.year[y])^NEST_nesmid
  
  move <- post_subset(out_wburnin_thinned, 'CMR')
  move <- post_subset(move, 'mu.psi|eps.site|beta.D', matrix = T, iters = F, chains = F) %>% 
    as.data.frame()
  
  load(here("data/Simulation/Bratt_etal IPM output/cmrData.RData"))

  load(here("data/Simulation/Bratt_etal IPM output/nestData.RData"))
  #load(here("data", "processed", "nestData.RData"))
  
  # PVA #####
  
  tmp_CMR_mean.phi1 <- phi %>% filter(AgeIndex == 1, SiteIndex == 1) %>% select(Age) %>% unlist() %>% unname()
  tmp_CMR_mean.phi2 <- phi %>% filter(AgeIndex == 2, SiteIndex == 1) %>% select(Age) %>% unlist() %>% unname()
  tmp_CMR_mean.phi3 <- phi %>% filter(AgeIndex == 3, SiteIndex == 1) %>% select(Age) %>% unlist() %>% unname()
  tmp_CMR_eps.site <- phi %>% filter(AgeIndex == 1) %>% select(Site, SiteIndex) %>% 
    group_by(SiteIndex) %>% 
    mutate(index = row_number()) %>% 
    pivot_wider(names_from = SiteIndex, values_from = Site) %>% 
    select(-1) %>% 
    as.matrix()
  tmp_CMR_eps.year <- rnorm(nsims, 0, phi$CMR_sigma.year)
  #tmp_CMR_eps.year <- 0
  tmp_CMR_positive.correction <- phi %>% filter(AgeIndex == 1, SiteIndex == 1) %>% select(CMR_positive.correction) %>% unlist() %>% unname()
  
  tmp_CMR_true.phi1 <- plogis(tmp_CMR_mean.phi1 + tmp_CMR_eps.site + tmp_CMR_eps.year + tmp_CMR_positive.correction)
  #phi12 is independent young
  tmp_CMR_true.phi12 <- plogis(tmp_CMR_mean.phi2+ tmp_CMR_eps.site + tmp_CMR_eps.year + tmp_CMR_positive.correction)
  tmp_CMR_true.phi2 <- plogis(tmp_CMR_mean.phi3 + tmp_CMR_eps.site + tmp_CMR_eps.year + tmp_CMR_positive.correction)
  
  
  # FECUNDITY
  tmp_NEST_lambda.r <- out$NEST_mean.r %>% exp() %>% unlist() %>% unname()
  
  tmp_NEST_mean.f <- out$NEST_mean.f %>% unlist() %>% unname()
  tmp_NEST_eps.year.f <- rnorm(nsims, 0, out$NEST_sigma.year.f)
  #tmp_NEST_eps.year.f <- 0
  tmp_NEST_eps.site.f <- out %>% select(13:21) %>% 
    as.matrix()
  tmp_NEST_lambda.f <- exp(tmp_NEST_mean.f + tmp_NEST_eps.site.f + tmp_NEST_eps.year.f)
  
  tmp_NEST_eps.site <-  out %>% select(4:12) %>% 
    as.matrix()
  tmp_NEST_eps.year <- rnorm(nsims, 0, out$NEST_sigma.year)
  #tmp_NEST_eps.year <- 0
  tmp_NEST_lay <- plogis((out$`NEST_beta0[1]` %>%  unlist() %>% unname()) + tmp_NEST_eps.site + tmp_NEST_eps.year)^NEST_laymid
  tmp_NEST_inc <- plogis((out$`NEST_beta0[2]` %>%  unlist() %>% unname()) + tmp_NEST_eps.site + tmp_NEST_eps.year)^NEST_incmid
  tmp_NEST_nes <- plogis((out$`NEST_beta0[3]` %>%  unlist() %>% unname()) + tmp_NEST_eps.site + tmp_NEST_eps.year)^NEST_nesmid
  
  tmp_NEST_fec <- 0.5 * tmp_NEST_lambda.r * tmp_NEST_lambda.f * tmp_NEST_lay * tmp_NEST_inc * tmp_NEST_nes
  
  
  mu.psi1 <- move$`CMR_mu.psi[1]` %>% unlist() %>% unname()
  mu.psi3 <- move$`CMR_mu.psi[3]` %>% unlist() %>% unname()
  eps.psi <- move %>% select(2:10) %>% 
    as.matrix()
  beta.D <- move$CMR_beta.D %>% unlist() %>% unname()
  
  
  
  out<-list(tmp_CMR_true.phi1=tmp_CMR_true.phi1,tmp_CMR_true.phi2=tmp_CMR_true.phi2,
            tmp_CMR_true.phi12=tmp_CMR_true.phi12,tmp_NEST_fec=tmp_NEST_fec,
            mu.psi1=mu.psi1,mu.psi3=mu.psi3, eps.psi=eps.psi,
            beta.D=beta.D)
  return(out)
}



moveprobsFN<-function(nsites, mu.psi1, mu.psi3, beta.D, eps.psi,nsims){
  moveProbs <- array(NA, dim = c(2, nsites, nsites, nsims))
  for (ii in 1:nsites) {
    
    moveProbs[1, ii, ii, ] <- plogis(mu.psi1 + eps.psi[, ii])
    moveProbs[2, ii, ii, ] <- plogis(mu.psi3 + eps.psi[, ii])
    
    for (j in 1:nsites) {
      for(it in 1:nsims) {
        if (ii != j) {
          if (ii == 1) {
            moveProbs[1, ii, j, it] <-  (1-plogis(mu.psi1[it] + eps.psi[it, ii])) * (exp(beta.D[it]*distmat[ii, j] + eps.psi[it, j])/sum(exp(beta.D[it]*distmat[ii, 2:nsites] + eps.psi[it, 2:nsites])))
          } else if (ii == nsites) {
            moveProbs[1, ii, j, it] <-  (1-plogis(mu.psi1[it] + eps.psi[it, ii])) * (exp(beta.D[it]*distmat[ii, j] + eps.psi[it, j])/sum(exp(beta.D[it]*distmat[ii, 1:(nsites-1)] + eps.psi[it, 1:(nsites-1)])))
          } else {
            moveProbs[1, ii, j, it] <-  (1-plogis(mu.psi1[it] + eps.psi[it, ii])) * (exp(beta.D[it]*distmat[ii, j] + eps.psi[it, j])/sum(exp(beta.D[it]*distmat[ii, c(1:max(ii-1, 1), (min(nsites,ii+1):nsites))] + eps.psi[it, c(1:max(ii-1, 1), (min(nsites, ii+1):nsites))]))) 
          }
        }
      }
    }
    
    for (j in 1:nsites) {
      for(it in 1:nsims) {
        if (ii != j) {
          if (ii == 1) {
            moveProbs[2, ii, j, it] <-  (1-plogis(mu.psi3[it] + eps.psi[it, ii])) * (exp(beta.D[it]*distmat[ii, j] + eps.psi[it, j])/sum(exp(beta.D[it]*distmat[ii, 2:nsites] + eps.psi[it, 2:nsites])))
          } else if (ii == nsites) {
            moveProbs[2, ii, j, it] <-  (1-plogis(mu.psi3[it] + eps.psi[it, ii])) * (exp(beta.D[it]*distmat[ii, j] + eps.psi[it, j])/sum(exp(beta.D[it]*distmat[ii, 1:(nsites-1)] + eps.psi[it, 1:(nsites-1)])))
          } else {
            moveProbs[2, ii, j, it] <-  (1-plogis(mu.psi3[it] + eps.psi[it, ii])) * (exp(beta.D[it]*distmat[ii, j] + eps.psi[it, j])/sum(exp(beta.D[it]*distmat[ii, c(1:max(ii-1, 1), (min(nsites,ii+1):nsites))] + eps.psi[it, c(1:max(ii-1, 1), (min(nsites, ii+1):nsites))]))) 
          }
        }
      }
    }
    
  }
  return(moveProbs)
}


modelMovesFN<-function(t, moveProbs, COUNT_N1M_premove, COUNT_N1F_premove, 
                       COUNT_NadM_premove, COUNT_NadF_premove, COUNT_nsites, 
                       n.future,nsims){
  COUNT_conditional_moveprobs <- array(NA, dim = c(2, 9, 9, nsims))
  COUNT_N1M_go <- array(NA, dim = c(9,9,n.future+1,nsims))
  COUNT_N1F_go <- array(NA, dim = c(9,9,n.future+1,nsims))
  COUNT_NadM_go <- array(NA, dim = c(9,9,n.future+1,nsims))
  COUNT_NadF_go <- array(NA, dim = c(9,9,n.future+1,nsims))
  for(site in 1:9){
    COUNT_conditional_moveprobs[1, site, 1,] <- moveProbs[1, site, 1,]
    COUNT_conditional_moveprobs[2, site, 1,] <- moveProbs[2, site, 1,]
    COUNT_conditional_moveprobs[1, site, 2, ] <- moveProbs[1, site, 2,] / (1-(moveProbs[1, site, 1,]))
    COUNT_conditional_moveprobs[2, site, 2, ] <- moveProbs[2, site, 2,] / (1-(moveProbs[2, site, 1,]))
    for (tosite in 3:(9-1)) { 
      COUNT_conditional_moveprobs[1, site, tosite, ] <- moveProbs[1, site, tosite,] / (1-colSums(moveProbs[1, site, 1:(tosite-1),]))
      COUNT_conditional_moveprobs[2, site, tosite, ] <- moveProbs[2, site, tosite,] / (1-colSums(moveProbs[2, site, 1:(tosite-1),]))
    }
    
    COUNT_N1M_go[site, 1,t, ] <- rbinom(nsims, COUNT_N1M_premove[site,t,], COUNT_conditional_moveprobs[1, site, 1, ])
    COUNT_N1F_go[site, 1,t, ] <- rbinom(nsims, COUNT_N1F_premove[site,t,], COUNT_conditional_moveprobs[1, site, 1, ])
    COUNT_NadM_go[site, 1,t, ] <- rbinom(nsims, COUNT_NadM_premove[site,t,], COUNT_conditional_moveprobs[1, site, 1, ])
    COUNT_NadF_go[site, 1,t, ] <- rbinom(nsims, COUNT_NadF_premove[site,t,], COUNT_conditional_moveprobs[1, site, 1, ])
    
    COUNT_N1M_go[site, 2,t,] <- rbinom(nsims, COUNT_N1M_premove[site,t,] - (COUNT_N1M_go[site, 1,t, ]), COUNT_conditional_moveprobs[1, site, 2, ])
    COUNT_N1F_go[site, 2,t,] <- rbinom(nsims, COUNT_N1F_premove[site,t,] - (COUNT_N1F_go[site, 1,t, ]), COUNT_conditional_moveprobs[1, site, 2, ])
    COUNT_NadM_go[site, 2,t,] <- rbinom(nsims, COUNT_NadM_premove[site,t,] - (COUNT_NadM_go[site, 1,t, ]), COUNT_conditional_moveprobs[1, site, 2, ])
    COUNT_NadF_go[site, 2,t,] <- rbinom(nsims, COUNT_NadF_premove[site,t,] - (COUNT_NadF_go[site, 1,t, ]), COUNT_conditional_moveprobs[1, site, 2, ])
    
    for (tosite in 3:(COUNT_nsites-1)) { 
      COUNT_N1M_go[site, tosite,t,] <- rbinom(nsims, COUNT_N1M_premove[site,t,] - colSums(COUNT_N1M_go[site, 1:(tosite-1),t, ]), COUNT_conditional_moveprobs[1, site, tosite, ])
      COUNT_N1F_go[site, tosite,t,] <- rbinom(nsims, COUNT_N1F_premove[site,t,] - colSums(COUNT_N1F_go[site, 1:(tosite-1),t, ]), COUNT_conditional_moveprobs[1, site, tosite, ])
      COUNT_NadM_go[site, tosite,t,] <- rbinom(nsims, COUNT_NadM_premove[site,t,] - colSums(COUNT_NadM_go[site, 1:(tosite-1),t, ]), COUNT_conditional_moveprobs[2, site, tosite, ])
      COUNT_NadF_go[site, tosite,t,] <- rbinom(nsims, COUNT_NadF_premove[site,t,] - colSums(COUNT_NadF_go[site, 1:(tosite-1),t, ]), COUNT_conditional_moveprobs[2, site, tosite, ])
    }
    
    COUNT_N1M_go[site, 9,t,] <- COUNT_N1M_premove[site,t,] - colSums(COUNT_N1M_go[site, 1:(COUNT_nsites-1),t, ])
    COUNT_N1F_go[site, 9,t,] <- COUNT_N1F_premove[site,t,] - colSums(COUNT_N1F_go[site, 1:(COUNT_nsites-1),t, ])
    COUNT_NadM_go[site, 9,t,] <- COUNT_NadM_premove[site,t,] - colSums(COUNT_NadM_go[site, 1:(COUNT_nsites-1),t, ])
    COUNT_NadF_go[site, 9,t,] <- COUNT_NadF_premove[site,t,] - colSums(COUNT_NadF_go[site, 1:(COUNT_nsites-1),t, ])
  }
  out<-list(COUNT_conditional_moveprobs=COUNT_conditional_moveprobs,
            COUNT_N1M_go=COUNT_N1M_go, COUNT_N1F_go=COUNT_N1F_go,
            COUNT_NadM_go=COUNT_NadM_go, COUNT_NadF_go=COUNT_NadF_go)
  out
}

rbetamix<-function(alpha, beta, num_ex){
  
  ex<-rcat(1, rep(1/num_ex, num_ex))
  x=rbeta(1, alpha[ex], beta[ex])
  
  return(x)
  
}




rgammamix<-function(alpha, beta, num_ex){
  
  ex<-rcat(1, rep(1/num_ex, num_ex))
  x=rgamma(1, alpha[ex], rate=beta[ex])
  
  return(x)
  
}

rbetamixTemp<-function(alpha, beta, num_ex){
  ex<-rcat(1, rep(1/num_ex,num_ex))
  alpha_ex<-alpha[ex]
  beta_ex<-beta[ex]
  outx<-rbeta(1, alpha_ex, beta_ex)
  out<-list(alpha_ex=alpha_ex, beta_ex=beta_ex, outx=outx)
  return(out)
}

rgammamixTemp<-function(alpha, beta, num_ex){
  
  ex<-rcat(1, rep(1/num_ex, num_ex))
  alpha_ex<-alpha[ex]
  beta_ex<-beta[ex]
  outx<-rgamma(1,alpha[ex],rate=beta[ex])
  out<-list(alpha_ex=alpha_ex, beta_ex=beta_ex, outx=outx)
  return(out)
  
}

temporalBeta<-function(param, nsims, n.future){
  alphas<-unlist(param[1,])
  betas<-unlist(param[2,])
  initial<-unlist(param[3,])
  mu<-alphas/(alphas+betas)
  #variance of the parameter rate
  var<-(alphas*betas)/(((alphas+betas)^2)*(alphas+betas+1))
  cv<-((var)/mu)*0.2 #
  #cv
  #empty matrix and vectors
  varout<-alpha<-beta<-numeric(length(nsims))
  survout<-matrix(nrow=nsims, ncol=(n.future+1))
  #simulate mean survival rate
  #surv<-rbeta(nsims,alpha_el, beta_el)
  
  #varout<-rnorm(nsims, var,0.00001) #or use cv
  #varout<-rnorm(nsims, var,cv)
  for(i in 1:nsims){
    varout[i]<-abs(rnorm(1, var[i], cv[i]))
  }
  #recalculate alpha and betas
  alpha<-abs(initial*((initial*(1-initial)/varout)-1))
  beta<-abs((1-initial)*((initial*(1-initial)/varout)-1))
  for(i in 1:nsims){
    for(t in 1:(n.future+1)){
    survout[i,t]<-rbeta(1, alpha[i], beta[i])
    }
  }
  #simulate for a year
  #survout<-rbeta(nsims, alpha, beta)
  survout[is.na(survout)]<-0
  return(survout)
  
}

temporalGamma<-function(param, nsims, n.future){
  alphas<-unlist(param[1,])
  betas<-unlist(param[2,])
  initial<-unlist(param[3,])
  mu<-alphas/betas
  #variance of the survival rate
  var<-(alphas)/(betas^2)
  cv<-((var)/mu)*0.2 #
  #empty matrix and vectors
  varout<-alpha<-beta<-numeric(length(nsims))
  survout<-matrix(nrow=nsims, ncol=(n.future+1))
  #simulate mean survival rate
  #surv<-rbeta(nsims,alpha_el, beta_el)
  
  #varout<-rnorm(nsims, var,0.00001) #or use cv
  for(i in 1:nsims){
    varout[i]<-abs(rnorm(1, var[i],cv[i]))
  }
  
  #recalculate alpha and betas
  # alpha<-(surv^2)/varout
  # beta<-surv/varout
  alpha<-abs((initial^2)/varout)
  beta<-abs(initial/varout)
  # alpha<-initial*((initial*(1-initial)/varout)-1)
  # beta<-(1-initial)*((initial*(1-initial)/varout)-1)
  for(i in 1:nsims){
  for(t in 1:(n.future+1)){
    survout[i,t]<-rgamma(1, alpha[i], rate=beta[i])
   }
  }
  #simulate for a year
  #survout<-rbeta(nsims, alpha, beta)
  survout[is.na(survout)]<-0
  return(survout)
  
}

elicitedparamsSite<-function(rel_site, nsims, n.future){
  #elicitation parameters a site
  phiad_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Adult Survival", 
                                    SHLAParams$Alternative=="All", SHLAParams$Site==rel_site)
  phiad<-replicate(nsims, rbetamixTemp(alpha=phiad_temp$alphas, beta=phiad_temp$betas, num_ex=4))
  phiadMat<-temporalBeta(param=phiad, nsims=nsims, n.future=n.future)
  
  
  phij_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Juvenile Survival", 
                                   SHLAParams$Alternative=="All", SHLAParams$Site==rel_site)
  phij<-replicate(nsims, rbetamixTemp(alpha=phij_temp$alphas, beta=phij_temp$betas, num_ex=4))
  phijMat<-temporalBeta(param=phij, nsims=nsims, n.future=n.future)
  
  nestsuccess_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Nest Success", 
                                          SHLAParams$Alternative=="All", SHLAParams$Site==rel_site)
  nestsuccess<-replicate(nsims, rbetamixTemp(alpha=nestsuccess_temp$alphas, 
                                         beta=nestsuccess_temp$betas, num_ex=4))
  nestsuccessMat<-temporalBeta(param=nestsuccess, nsims=nsims, n.future=n.future)
  ####
  nestppair_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Nests per pair", 
                                        SHLAParams$Alternative=="All", SHLAParams$Site==rel_site)
  nestppair<-replicate(nsims, rgammamixTemp(alpha=nestppair_temp$alphas, 
                                        beta=nestppair_temp$betas, num_ex=4))
  nestppairMat<-temporalGamma(param=nestppair, nsims=nsims, n.future=n.future)
  
  
  fledglingspnest_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Fledglings per nest", 
                                              SHLAParams$Alternative=="All", SHLAParams$Site==rel_site)
  fledglingspnest<-replicate(nsims, rgammamixTemp(alpha=fledglingspnest_temp$alphas, 
                                              beta=fledglingspnest_temp$betas, num_ex=4))
  
  fledglingspnestMat<-temporalGamma(param=fledglingspnest, nsims=nsims, n.future=n.future)
  
  fec<-(nestsuccessMat*nestppairMat*fledglingspnestMat)/2
  paramslist<-list(phiad=phiadMat, phij=phijMat, fec=fec)
  return(paramslist)
}


#WRONG FIX
# elicitedoutsFN<-function(rel_site, alternative, nsims){
#   #elicitation parameters a site
#   phiad_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Adult Survival", 
#                                     SHLAParams$Alternative=="All", SHLAParams$Site==rel_site)
#   phiad<-replicate(nsims, rbetamix(alpha=phiad_temp$alphas, beta=phiad_temp$betas, num_ex=4))
#   
#   phij_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Juvenile Survival", 
#                                    SHLAParams$Alternative=="All", SHLAParams$Site==rel_site)
#   phij<-replicate(nsims, rbetamix(alpha=phiad_temp$alphas, beta=phiad_temp$betas, num_ex=4))
#   
#   nestsuccess_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Nest Success", 
#                                           SHLAParams$Alternative=="All", SHLAParams$Site==rel_site)
#   nestsuccess<-replicate(nsims, rbetamix(alpha=nestsuccess_temp$alphas, 
#                                          beta=nestsuccess_temp$betas, num_ex=4))
#   nestppair_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Nests per pair", 
#                                         SHLAParams$Alternative=="All", SHLAParams$Site==rel_site)
#   nestppair<-replicate(nsims, rgammamix(alpha=nestppair_temp$alphas, 
#                                         beta=nestppair_temp$betas, num_ex=4))
#   fledglingspnest_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Fledglings per nest", 
#                                               SHLAParams$Alternative=="All", SHLAParams$Site==rel_site)
#   fledglingspnest<-replicate(nsims, rgammamix(alpha=fledglingspnest_temp$alphas, 
#                                               beta=fledglingspnest_temp$betas, num_ex=4))
#   fec<-(nestsuccess*nestppair*fledglingspnest)/2
#   
#   out<-list(phi1=phij, phiad=phiad, fec=fec)
#   out
# }

#new version:
source(here("scripts/Simulation/ReleaseComboFunctions.R"))
#pull in alternative specific functions using here:
#old versions
# source(here("scripts", "Simulation_updated","Alternative1to3_updated.R")) 
# source(here("scripts", "Simulation_updated", "Alternative4to7_updated.R"))
# source(here("scripts", "Simulation_updated", "Alternative8to11_updated.R"))
# source(here("scripts", "Simulation_updated", "Alternative12_updated.R"))



sourcesite_removalA1to3<-function(t,alternative,
                                  COUNT_NadF_premove, COUNT_NadM_premove,
                                  COUNT_N1F_premove, COUNT_N1M_premove,
                                  COUNT_NfyF, COUNT_NfyM, 
                                  ADmales, ADfemales,
                                  INDVcounter, maxINDV){
  #need to add in a maxAD variable to this function and the 
  #overal function - here its 50
  # if(INDVcounter<maxINDV){
  #   ADmalesvect<-ADmales
  #   ADfemalesvect<-ADfemales
  # }else if(INDVcounter>=maxINDV){
  #   ADfemalesvect<-0
  #   ADmalesvect<-0
  # }
  # ADmalesvect<-ADfemalesvect<-numeric(length(INDVcounter))
  # for(i in 1:length(INDVcounter)){
  #   if((INDVcounter[i])<maxINDV){
  #     ADmalesvect[i]<-ADmales
  #     ADfemalesvect[i]<-ADfemales
  #   } else if (INDVcounter[i]>=maxINDV){
  #     ADmalesvect[i]<-0#ceiling(abs(ADcounter[i]-maxINDV)/2)*ifelse(ADmales>0,1,0)*ifelse(INDVcounter[i]>maxINDV,0,1)
  #     ADfemalesvect[i]<-0#ceiling(abs(ADcounter[i]-maxINDV)/2)*ifelse(ADfemales>0,1,0)*ifelse(INDVcounter[i]>maxINDV,0,1)
  #   } 
  # }
  # ADmalesvect<-ADfemalesvect<-numeric(length(ADcounter))
  # for(i in 1:length(ADcounter)){
  #   if((INDVcounter[i]+ADmales+ADfemales)<=maxINDV){
  #     ADmalesvect[i]<-ADmales
  #     ADfemalesvect[i]<-ADfemales
  #   } else if ((ADcounter[i]+ADmales+ADfemales)>=maxINDV){
  #     ADmalesvect[i]<-ceiling(abs(ADcounter[i]-maxINDV)/2)*ifelse(ADmales>0,1,0)*ifelse(INDVcounter[i]>maxINDV,0,1)
  #     ADfemalesvect[i]<-ceiling(abs(ADcounter[i]-maxINDV)/2)*ifelse(ADfemales>0,1,0)*ifelse(INDVcounter[i]>maxINDV,0,1)
  #   } 
  # }
  
  airports<-c(2,3)
  
  #figure out which site has more adults
  s_site<-airports[apply((COUNT_NadF_premove[airports,t,]+COUNT_NadM_premove[airports,t,]), 2,which.max)]
  
  #take 7 adults M/F
  for(i in 1:length(s_site)){
    COUNT_NadF_premove[s_site[i],t,i]<-max((COUNT_NadF_premove[s_site[i],t,i]+COUNT_NfyF[s_site[i],t,i])-ADfemales,0)
    COUNT_NadM_premove[s_site[i],t,i]<-max((COUNT_NadM_premove[s_site[i],t,i]+COUNT_NfyM[s_site[i],t,i])-ADmales,0)
  }
  # s_site<-0
  # #nrel<-c(ADfemales,ADmales,FYfemales,FYmales)
  # s_site1<-airports[apply(COUNT_NfyF[airports,t,]+COUNT_NfyM[airports,t,]+
  #                           COUNT_NadF_premove[airports,t,]+COUNT_NadM_premove[airports,t,], 2, which.max)]
  # #s_sitead<-airports[apply(COUNT_NadF_premove[airports,t,]+COUNT_NadM_premove[airports,t,],2,which.max)]
  # for(i in 1:length(s_site1)){
  #   COUNT_NadF_premove[s_site1[i],t,i]<-max(COUNT_NadF_premove[s_site1[i],t,i]-ADfemalesvect[i], 0)
  #   COUNT_NadM_premove[s_site1[i],t,i]<-max(COUNT_NadM_premove[s_site1[i],t,i]-ADmalesvect[i],0)
  # }
  
  for(site in 1:9){
    COUNT_NadM_premove[site,t,] <- COUNT_NadM_premove[site,t,]+COUNT_NfyM[site,t,]
    COUNT_NadF_premove[site,t,] <- COUNT_NadF_premove[site,t,]+COUNT_NfyF[site,t,]
  }
  
  out<-list( COUNT_NadF_premove=COUNT_NadF_premove, 
             COUNT_NadM_premove=COUNT_NadM_premove,
             COUNT_NfyF=COUNT_NfyF,
             COUNT_NfyM=COUNT_NfyM, s_site=s_site,
             ADmales=ADmales, ADfemales=ADfemales)
  out
}

sourcesite_removalA4to7<-function(t,alternative,
                                  COUNT_NadF_premove, COUNT_NadM_premove,
                                  COUNT_N1F_premove, COUNT_N1M_premove,
                                  COUNT_NfyF, COUNT_NfyM, 
                                  ADmales, ADfemales, FYfemales, FYmales,
                                  INDVcounter, maxINDV){
  #need to add in a maxAD variable to this function and the 
  #overal function - here its 50
  # if(INDVcounter<maxINDV){
  #   ADmalesvect<-ADmales
  #   ADfemalesvect<-ADfemales
  #   FYfemalesvect<-FYfemales
  #   FYmalesvect<-FYmales
  # }else if(INDVcounter>=maxINDV){
  #   ADmalesvect<-0
  #   ADfemalesvect<-0
  #   FYfemalesvect<-0
  #   FYmalesvect<-0
  # }
  
  # ADmalesvect<-ADfemalesvect<-FYfemalesvect<-FYmalesvect<-numeric(length(INDVcounter))
  # for(i in 1:length(INDVcounter)){
  #   if(INDVcounter[i]<maxINDV){
  #     ADmalesvect[i]<-ADmales
  #     ADfemalesvect[i]<-ADfemales
  #     FYfemalesvect[i]<-FYfemales
  #     FYmalesvect[i]<-FYmales
  #   } else if (INDVcounter[i]>=maxINDV){
  #     ADmalesvect[i]<-0#ceiling(abs(ADcounter[i]-maxAD)/2)*ifelse(ADmales>0,1,0)*ifelse(ADcounter[i]>maxAD,0,1)
  #     ADfemalesvect[i]<-0#ceiling(abs(ADcounter[i]-maxAD)/2)*ifelse(ADfemales>0,1,0)*ifelse(ADcounter[i]>maxAD,0,1)
  #     FYfemalesvect[i]<-0#ceiling(abs(ADcounter[i]-maxAD)/2)*ifelse(FYfemales>0,1,0)*ifelse(ADcounter[i]>maxAD,0,1)
  #     FYmalesvect[i]<-0#ceiling(abs(ADcounter[i]-maxAD)/2)*ifelse(FYmales>0,1,0)*ifelse(ADcounter[i]>maxAD,0,1)
  #   } 
  # }
  
  airports<-c(2,3)
  if(alternative %in% c("Alternative 4", "Alternative 5", "Alternative 7")){
    
    #figure out which site has more adults
    s_site<-airports[apply((COUNT_NadF_premove[airports,t,]+COUNT_NadM_premove[airports,t,]), 2,which.max)]
    
    #take 7 adults M/F
    for(i in 1:length(s_site)){
      COUNT_NadF_premove[s_site[i],t,i]<-max((COUNT_NadF_premove[s_site[i],t,i]+COUNT_NfyF[s_site[i],t,i])-ADfemales,0)
      COUNT_NadM_premove[s_site[i],t,i]<-max((COUNT_NadM_premove[s_site[i],t,i]+COUNT_NfyM[s_site[i],t,i])-ADmales,0)
    }
  }else if(alternative=="Alternative 6"){
    #s_site<-0
    #nrel<-c(ADfemales,ADmales,FYfemales,FYmales)
    s_site<-airports[apply(COUNT_NfyF[airports,t,]+COUNT_NfyM[airports,t,]+
                             COUNT_NadF_premove[airports,t,]+COUNT_NadM_premove[airports,t,], 2, which.max)]
    #s_sitead<-airports[apply(COUNT_NadF_premove[airports,t,]+COUNT_NadM_premove[airports,t,],2,which.max)]
    for(i in 1:length(s_site)){
      COUNT_NadF_premove[s_site[i],t,i]<-max(COUNT_NadF_premove[s_site[i],t,i]-ADfemalesvect, 0)
      COUNT_NadM_premove[s_site[i],t,i]<-max(COUNT_NadM_premove[s_site[i],t,i]-ADmalesvect,0)
      COUNT_NfyF[s_site[i],t,i]<-max(COUNT_N1F_premove[s_site[i],t,i]-FYfemalesvect,0)
      COUNT_NfyM[s_site[i],t,i]<-max(COUNT_N1M_premove[s_site[i],t,i]-FYmalesvect,0)
    }
  }
  for(site in 1:9){
    COUNT_NadM_premove[site,t,] <- COUNT_NadM_premove[site,t,]+COUNT_NfyM[site,t,]
    COUNT_NadF_premove[site,t,] <- COUNT_NadF_premove[site,t,]+COUNT_NfyF[site,t,]
  }
  
  out<-list( COUNT_NadF_premove=COUNT_NadF_premove, 
             COUNT_NadM_premove=COUNT_NadM_premove,
             COUNT_NfyF=COUNT_NfyF,
             COUNT_NfyM=COUNT_NfyM, s_site=s_site,
             ADmales=ADmales, ADfemales=ADfemales, 
             FYfemales=FYfemales, FYmales=FYmales)
  out
}

sourcesite_removalA8to12<-function(t, alternative, 
                                   COUNT_NindF, COUNT_NindM,
                                   COUNT_N1F,COUNT_N1M, phiHY,
                                   COUNT_NadF, COUNT_NadM, 
                                   COUNT_NtotF, COUNT_NtotM, 
                                   Indfemales, Indmales, #ADmales, ADfemales,
                                   INDVcounter, maxINDV, nsims){
  # if(INDVcounter<maxINDV){
  #   Indfemalesvect<-Indfemales
  #   Indmalesvect<-Indmales
  #   #ADmalesvect<-ADmalesvect
  #   #ADfemalesvect<-ADfemalesvect
  # }else if(INDVcounter>=maxINDV){
  #   Indfemalesvect<-0
  #   Indmalesvect<-0
  #   #ADmalesvect<-0
  #   #ADfemalesvect<-0
  # }
  #ADmalesvect<-ADfemalesvect<-
  #   Indfemalesvect<-Indmalesvect<-numeric(length(INDVcounter))
  # for(i in 1:length(INDVcounter)){
  #   if(INDVcounter[i]<maxINDV){
  #     #ADmalesvect[i]<-ADmales
  #     #ADfemalesvect[i]<-ADfemales
  #     Indfemalesvect[i]<-Indfemales
  #     Indmalesvect[i]<-Indmales
  #   } else if (INDVcounter[i]>=maxINDV){
  #     #ADmalesvect[i]<-0#ceiling(abs(ADcounter[i]-maxAD)/2)*ifelse(ADmales>0,1,0)*ifelse(ADcounter[i]>maxAD,0,1)
  #     #ADfemalesvect[i]<-0#ceiling(abs(ADcounter[i]-maxAD)/2)*ifelse(ADfemales>0,1,0)*ifelse(ADcounter[i]>maxAD,0,1)
  #     Indfemalesvect[i]<-0#ceiling(abs(ADcounter[i]-maxAD)/2)*ifelse(Indfemales>0,1,0)*ifelse(ADcounter[i]>maxAD,0,1)
  #     Indmalesvect[i]<-0#ceiling(abs(ADcounter[i]-maxAD)/2)*ifelse(Indmales>0,1,0)*ifelse(ADcounter[i]>maxAD,0,1)
  #   } 
  # }
  airports<-c(2,3)
  
  #if(alternative %in% c("Alternative 8", "Alternative 9", "Alternative 10","Alternative 11")){
    for(i in 1:length(airports)){
      COUNT_NindF[airports[i],t,]<-rbinom(nsims, COUNT_N1F[airports[i],t,], phiHY[,airports[i]])
      COUNT_NindM[airports[i],t,]<-rbinom(nsims, COUNT_N1M[airports[i],t,], phiHY[,airports[i]])
    }
    
    s_site<-airports[unlist(apply(COUNT_NindF[airports,t,]+ COUNT_NindM[airports,t,], 2, which.max))]
    for(i in 1:length(s_site)){
      COUNT_N1F[s_site[i],t,i]<-max(COUNT_NindF[s_site[i],t,i]-Indfemales,0)
      COUNT_N1M[s_site[i],t,i]<-max(COUNT_NindM[s_site[i],t,i]-Indmales,0)
    }
  #} else if(alternative=="Alternative 12"){
  #  for(i in 1:length(airports)){
   #   COUNT_NindF[airports[i],t,]<-rbinom(nsims, COUNT_N1F[airports[i],t,], phiHY[,airports[i]])
    #  COUNT_NindM[airports[i],t,]<-rbinom(nsims, COUNT_N1M[airports[i],t,], phiHY[,airports[i]])
  #  }
    # s_site<-airports[unlist(apply(COUNT_NindF[airports,t,]+ COUNT_NindM[airports,t,]+
    #                                 COUNT_NadF[airports,t,]+ COUNT_NadM[airports,t,], 2, which.max))]
    # s_siteAD12<-airports[unlist(apply(COUNT_NadF[airports,t,]+ COUNT_NadM[airports,t,], 2, which.max))]
    #nrel<-c(Indfemales,Indmales, ADfemales, ADmales)
  #   for(i in 1:length(s_site)){
  #     COUNT_N1F[s_site[i],t,i]<-max(COUNT_NindF[s_site[i],t,i]-Indfemalesvect[i],0)
  #     COUNT_N1M[s_site[i],t,i]<-max(COUNT_NindM[s_site[i],t,i]-Indmalesvect[i],0)
  #     COUNT_NadF[s_site[i],t,i]<-max(COUNT_NadF[s_site[i],t,i]-ADfemalesvect[i],0)
  #     COUNT_NadM[s_site[i],t,i]<-max(COUNT_NadM[s_site[i],t,i]-ADmalesvect[i],0)
  #   }
  # }
  
  for(i in 1:length(airports)){
    COUNT_NtotM[airports[i],t,]<-COUNT_NadM[airports[i],t,]+COUNT_N1M[airports[i],t,]
    COUNT_NtotF[airports[i],t,]<-COUNT_NadF[airports[i],t,]+COUNT_N1F[airports[i],t,]
  }
  out<-list(COUNT_NindF=COUNT_NindF, COUNT_NindM=COUNT_NindM,
            COUNT_N1F=COUNT_N1F,COUNT_N1M=COUNT_N1M, 
            COUNT_NadF=COUNT_NadF, COUNT_NadM=COUNT_NadM, 
            COUNT_NtotF=COUNT_NtotF, COUNT_NtotM=COUNT_NtotM,
            s_site=s_site,
            #ADmales=ADmales, ADfemales=ADfemales)
            Indmales=Indmales, Indfemales=Indfemales)
  out
}

SimReleaseStrat<-function(alternativeABP, alternativeADY,alternativeIND, 
                          siteR, SourceABP, SourceADY, SourceIND, 
                          nsims, relStrat, fec, t, 
                          phiadR, phijR, fecR){
  if(relStrat %in% c("ABPonly","ADYonly","INDonly")){
    if(alternativeABP %in% c("Alternative 4","Alternative 5",
                             "Alternative 6","Alternative 7")){
      a<-ABP_onlyRY_to_t2(rel_site=siteR, ADmales=SourceABP[[t]]$ADmales, 
                          ADfemales=SourceABP[[t]]$ADfemales,
                          FYmales=SourceABP[[t]]$FYmales,
                          FYfemales=SourceABP[[t]]$FYfemales,
                          alternative=alternativeABP,nsims=nsims, 
                          phiadR=phiadR, phijR=phijR, fecR=fecR)
    }else{}
    if(alternativeADY %in% c("Alternative 1", "Alternative 2",
                             "Alternative 3")){
      fec_source<-numeric(nsims)
      for(i in 1:length(fec_source)){
        fec_source[i]<-fec[i,SourceADY[[t]]$s_site[i]]
      }
      a<-ADY_onlyRY_to_t2(rel_site=siteR, ADmales=SourceADY[[t]]$ADmales,
                          ADfemales=SourceADY[[t]]$ADfemales,
                          alternative=alternativeADY, nsims=nsims,
                          fec_source=fec_source,
                          phiadR=phiadR, phijR=phijR, fecR=fecR)
    }else{}
    if(alternativeIND %in% c("Alternative 8","Alternative 9", "Alternative 10",
                             "Alternative 11")){
      a<-IND_onlyRY_to_t2(rel_site=siteR, Indmales=SourceIND[[t]]$Indmales,
                          Indfemales=SourceIND[[t]]$Indfemales, 
                          alternative=alternativeIND, nsims=nsims,
                          phiadR=phiadR, phijR=phijR, fecR=fecR)
    }else{}
  }else if(relStrat %in% c("ABP+IND","ADY+IND")){
    if(relStrat=="ABP+IND"){
      a<-ABPandIND_comboRY_to_t2(rel_site=siteR, alternativeABP=alternativeABP,
                                 alternativeIND=alternativeIND, ABPmales=SourceABP[[t]]$ADmales,
                                 ABPfemales=SourceABP[[t]]$ADfemales, 
                                 ABPFYmales=SourceABP[[t]]$FYmales,
                                 ABPFYfemales=SourceABP[[t]]$FYfemales,
                                 Indmales=SourceIND[[t]]$Indmales,
                                 Indfemales=SourceIND[[t]]$Indfemales, 
                                 nsims=nsims,
                                 phiadR=phiadR, phijR=phijR, fecR=fecR)
      
    }else if(relStrat=="ADY+IND"){
      fec_source<-numeric(nsims)
      for(i in 1:length(fec_source)){
        fec_source[i]<-fec[i,SourceADY[[t]]$s_site[i]]
      }
      a<-ADYandIND_comboRY_to_t2(rel_site=siteR, alternativeADY=alternativeADY, 
                                 alternativeIND=alternativeIND, 
                                 ADYmales=SourceADY[[t]]$ADmales,
                                 ADYfemales=SourceADY[[t]]$ADfemales,
                                 fec_source=fec_source, 
                                 Indmales=SourceIND[[t]]$Indmales,
                                 Indfemales=SourceIND[[t]]$Indfemales, 
                                 nsims=nsims,
                                 phiadR=phiadR, phijR=phijR, fecR=fecR)
    }
    
  }else if(relStrat %in% c("ABP+ADY","ABP+ADY+IND")){
    if(relStrat=="ABP+ADY" && t==2){
      #for the initial year, only do ADY for this one
      fec_source<-numeric(nsims)
      for(i in 1:length(fec_source)){
        fec_source[i]<-fec[i,SourceADY[[t]]$s_site[i]]
      }
      a<-ADY_onlyRY_to_t2(rel_site=siteR, ADmales=SourceADY[[t]]$ADmales,
                          ADfemales=SourceADY[[t]]$ADfemales,
                          alternative=alternativeADY, nsims=nsims,
                          fec_source=fec_source,
                          phiadR=phiadR, phijR=phijR, fecR=fecR)
    }else if(relStrat=="ABP+ADY+IND" && t==2){
      #only do ADY+IND for this one
      fec_source<-numeric(nsims)
      for(i in 1:length(fec_source)){
        fec_source[i]<-fec[i,SourceADY[[t]]$s_site[i]]
      }
      a<-ADYandIND_comboRY_to_t2(rel_site=siteR, alternativeADY=alternativeADY, 
                                 alternativeIND=alternativeIND, 
                                 #7 pairs for ADY in initial year
                                 ADYmales=SourceADY[[t]]$ADmales,#+SourceABP[[t]]$ADmales,
                                 ADYfemales=SourceADY[[t]]$ADfemales,#+SourceABP[[t]]$ADfemales,
                                 fec_source=fec_source, 
                                 Indmales=SourceIND[[t]]$Indmales,
                                 Indfemales=SourceIND[[t]]$Indfemales, 
                                 nsims=nsims,
                                 phiadR=phiadR, phijR=phijR, fecR=fecR)
    }else if(relStrat=="ABP+ADY" && t>2){
      fec_source<-numeric(nsims)
      for(i in 1:length(fec_source)){
        fec_source[i]<-fec[i,SourceADY[[t]]$s_site[i]]
      }
      a<-ABPandADY_comboRY_to_t2(rel_site=siteR, alternativeABP=alternativeABP,
                                 alternativeADY=alternativeADY,
                                 ABPmales=SourceABP[[t]]$ADmales,
                                 ABPfemales=SourceABP[[t]]$ADfemales, 
                                 ABPFYmales=SourceABP[[t]]$FYmales,
                                 ABPFYfemales=SourceABP[[t]]$FYfemales,
                                 ADYmales=SourceADY[[t]]$ADmales,
                                 ADYfemales=SourceADY[[t]]$ADfemales,
                                 fec_source=fec_source, nsims=nsims,
                                 phiadR=phiadR, phijR=phijR, fecR=fecR)
    }else if(relStrat=="ABP+ADY+IND" && t>2){
      fec_source<-numeric(nsims)
      for(i in 1:length(fec_source)){
        fec_source[i]<-fec[i,SourceADY[[t]]$s_site[i]]
      }
      a<-ABPandADYandIND_comboRY_to_t2(rel_site=siteR, alternativeABP=alternativeABP,
                                       alternativeADY=alternativeADY,
                                       alternativeIND=alternativeIND,
                                       ABPmales=SourceABP[[t]]$ADmales,
                                       ABPfemales=SourceABP[[t]]$ADfemales, 
                                       ABPFYmales=SourceABP[[t]]$FYmales,
                                       ABPFYfemales=SourceABP[[t]]$FYfemales,
                                       ADYmales=SourceADY[[t]]$ADmales,
                                       ADYfemales=SourceADY[[t]]$ADfemales,
                                       Indmales=SourceIND[[t]]$Indmales,
                                       Indfemales=SourceIND[[t]]$Indfemales,
                                       fec_source=fec_source, nsims=nsims,
                                       phiadR=phiadR, phijR=phijR, fecR=fecR)
    }
  }
  return(a)
}

# 
# SimReleaseAs<-function(alternative, siteR, source_site, 
#                        ADmales, ADfemales, FYmales, FYfemales, 
#                        Indmales, Indfemales, nsims, fec){
#   if(alternative=="Alternative 1" | alternative =="Alternative 2" |alternative=="Alternative 3"){
#     fec_source<-numeric(nsims)
#     for(i in 1:length(fec_source)){
#       fec_source[i]<-fec[i,source_site[i]]
#     }
#     a<-Alternative1to3RY_to_t2(rel_site=siteR, 
#                                ADmales=ADmales, ADfemales=ADfemales, 
#                                fec_source=fec_source,
#                                alternative=alternative,
#                                nsims=nsims)
#   } else if(alternative=="Alternative 4" | alternative =="Alternative 5" |alternative=="Alternative 6" |
#             alternative=="Alternative 7"){
#     a<-Alternative4to7RY_to_t2(rel_site=siteR, 
#                                ADmales=ADmales, ADfemales=ADfemales, #nrel
#                                FYmales=FYmales, FYfemales=FYfemales,
#                                alternative=alternative,
#                                nsims=nsims)
#   } else if(alternative=="Alternative 8" | alternative =="Alternative 9" |alternative=="Alternative 10" |
#             alternative=="Alternative 11"){
#     a<-Alternative8to11RY_to_t2(rel_site=siteR, 
#                                 Indmales=Indmales, Indfemales=Indmales, #nrel #this is the phiHY, later season surv
#                                 alternative=alternative,
#                                 nsims=nsims)
#   }else if (alternative=="Alternative 12"){
#     a<-Alternative12RY_to_t2(rel_site=siteR, 
#                              ADmales=ADmales, ADfemales=ADfemales, #nrel
#                              Indmales=Indmales, Indfemales=Indfemales, #same as above
#                              alternative=alternative,
#                              nsims=nsims)
#   }
#   a
# }
# 
# 
# 
# 
# 
