#pre-breeding adults
#A6 with at least 1 first year in the pair
#number of males=number females
Alternative4to7RY_to_t2_COMBO<-function(rel_site,ADmales,ADfemales, 
                                  FYmales, FYfemales,
                                  alternative, nsims,
                                  siteParams, relParams){
  #elicitation parameters a site
  phiad<-siteParams$phiad
  phij<-siteParams$phij
  
  fec<-siteParams$fec
  #elicitation parameters, for each alternative

  dispersalA<-relParams$dispersalA
  dispersalC1<-relParams$dispersalC1
  dispersalC2<-relParams$dispersalC2
  adsuvA<-relParams$adsuvA
  adsuvB<-relParams$adsuvB
  fecA<-relParams$fecA
  fecC<-relParams$fecC
  
  count_n1F<-count_n1M<-count_nadF<-count_nadM<-numeric(length(nsims))#counter<-
  for(s in 1:nsims){
    #Release year adult array:
    #1: Adults
    #2: NA
    #3: did the adults survive the first month
    #4: second month
    #5: number of chicks produced
    #6: did they leave the release site prior to the end of the breeding season
    #7: are they dead?
    
    #young produced in release year:
    #1: young
    #2: NA
    #3: did the young survive the first month
    #4: second month
    #5: NA
    #6: did they leave the release site prior to the end of the breeding season
    #7: are they dead?
    
    maxind<-ADmales*ADfemales+FYmales+FYfemales+50
    
    Find<-array(dim=c(7,2,maxind))
    Mind<-array(dim=c(7,2,maxind))
    #states, ages= c(adults, young),ind
    
    #add in description
    Find[1,1,1:ADfemales]<-1
    Mind[1,1,1:ADmales]<-1
    if(FYmales>0){
      Mind[1,1,(ADmales+1):(ADmales+FYmales)]<-1
    }
    if(FYfemales>0){
      Find[1,1,(ADfemales+1):(ADfemales+FYfemales)]<-1
    }
    
    
    inpop<-array(dim=c(2,2))#females/males, adults/young
    inpop[1,1]<-ADfemales+FYfemales
    inpop[2,1]<-ADmales+FYmales
    
    #randomly draw whether they may leave or reproduce again first
    br<-sample(2:3,1,replace=T)
    for(i in 1:inpop[1,1]){
      #did they survive the 1st month?
      Find[3,1,i]<-rbinom(1,1,phiad[s]*adsuvA[s])
      #did they survive the 2nd month?
      Find[4,1,i]<-ifelse(Find[3,1,i]==1, rbinom(1, Find[3,1,i], phiad[s]*adsuvB[s]), NA)
      #did they survive the 1st month?
      Mind[3,1,i]<-rbinom(1,1,phiad[s]*adsuvA[s])
      #did they survive the 2nd month?
      Mind[4,1,i]<-ifelse(Mind[3,1,i]==1, rbinom(1, Mind[3,1,i], phiad[s]*adsuvB[s]), NA)
      #are they dead at during initial year?
      Find[7,1,i]<-ifelse(Find[4,1,i]==0 | Find[3,1,i]==0, 1, NA)
      Mind[7,1,i]<-ifelse(Mind[4,1,i]==0 | Mind[3,1,i]==0, 1, NA)
      
      if(br==2){
        #do they reproduce?
        Find[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecA[s]), NA)
        Mind[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecA[s]), NA)
        #do they disperse prior to end of breeding season?
        if(Find[3,1,i]==0 | Find[4,1,i]==0){
          Find[6,1,i]<-NA
        } else if (Find[4,1,i]==1){
          Find[6,1,i]<-rbinom(1,Find[4,1,i], 1-dispersalA[s])
        }
        if(Mind[3,1,i]==0 | Mind[4,1,i]==0){
          Mind[6,1,i]<-NA
        } else if (Mind[4,1,i]==1){
          Mind[6,1,i]<-rbinom(1,Mind[4,1,i], 1-dispersalA[s])
        }
      }
      if(br==3){
        #do they disperse prior to end of breeding season?
        if(Find[3,1,i]==0 | Find[4,1,i]==0){
          Find[6,1,i]<-NA
        } else if (Find[4,1,i]==1){
          Find[6,1,i]<-rbinom(1,Find[4,1,i], 1-dispersalA[s])
        }
        if(Mind[3,1,i]==0 | Mind[4,1,i]==0){
          Mind[6,1,i]<-NA
        } else if (Mind[4,1,i]==1){
          Mind[6,1,i]<-rbinom(1,Mind[4,1,i], 1-dispersalA[s])
        }
        #do they reproduce?
        Find[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecA[s]), NA)
        Mind[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecA[s]), NA)
      }
    }
    
    inpopsub<-array(dim=c(2,2)) #females/males, breeding attempt at release site
    
    inpopsub[1,1]<-sum(Find[5,1,1:inpop[1,1]], na.rm=T)
    inpopsub[2,1]<-sum(Mind[5,1,1:inpop[1,1]], na.rm=T)
    
    Find[1,2,1:inpopsub[1,1]]<-ifelse(inpopsub[1,1]>0, rep(1,inpopsub[1,1]), NA)
    Mind[1,2,1:inpopsub[2,1]]<-ifelse(inpopsub[2,1]>0, rep(1,inpopsub[2,1]), NA)
    
    if(inpopsub[1,1]>0){
      for(i in 1:inpopsub[1,1]){
        #do they survive their first month?
        Find[3,2,i]<-rbinom(1,1,phij[s])
        #do they survive their second month?
        Find[4,2,i]<-Find[3,2,i]#ifelse(Find[3,2,i]==1, rbinom(1,Find[3,2,i], phij[s]*juv_suvB[s]), NA)
        #are they dead?
        Find[7,2,i]<-ifelse(Find[3,2,i]==0 | Find[4,2,i]==0, 1, NA)
        #do they leave the release site prior to the end of the breeding season?
        # if(Find[3,2,i]==0 | Find[4,2,i]==0){
        #   Find[6,2,i]<-NA
        # }else if (Find[4,2,i]==1){
        #   Find[6,2,i]<-rbinom(1, Find[4,2,i],rbeta(1,1,1))
        # }
      }
    }
    
    
    if(inpopsub[2,1]>0){
      for(i in 1:inpopsub[2,1]){
        #do they survive their first month?
        Mind[3,2,i]<-rbinom(1,1,phij[s])
        #do they survive their second month?
        Mind[4,2,i]<-Mind[3,2,i]#ifelse(Mind[3,2,i]==1, rbinom(1,Mind[3,2,i], rbeta(1,1,1)), NA)
        #are they dead?
        Mind[7,2,i]<-ifelse(Mind[3,2,i]==0 | Mind[4,2,i]==0, 1, NA)
        #do they leave the release site prior to the end of the breeding season?
        # if(Mind[3,2,i]==0 | Mind[4,2,i]==0){
        #   Mind[6,2,i]<-NA
        # }else if (Mind[4,2,i]==1){
        #   Mind[6,2,i]<-rbinom(1, Mind[4,2,i],rbeta(1,1,1))
        # }
      }
    }
    
    
    inpop[1,2]<-inpop[1,1]+sum(inpopsub[1,], na.rm=T)
    inpop[2,2]<-inpop[2,1]+sum(Mind[1,2,], na.rm=T)
    #end of t=1
    #Find[,1,(inpop[1,1]+1):inpop[1,2]]<-Find[,2,1:sum(inpopsub[1,], na.rm=T)]
    #Mind[,1,(inpop[2,1]+1):inpop[2,2]]<-Mind[,2,1:sum(inpopsub[2,], na.rm=T)]
    
    #Second year array combines adults and young from RY in the next year:
    #1 return as adults
    #if they returned and are not dead
    #2 number of chicks produced
    #3 young of the year
    #4 are they dead
    # Find2<-array(dim=c(4,maxind))
    # Mind2<-array(dim=c(4,maxind))
    #first year and adult arrays
    #1 is alive, where 0 is did not return
    #2 is dead
    
    #this is for the year after the release year
    Fad<-array(dim=c(2, maxind)) 
    Mad<-array(dim=c(2, maxind))
    F1y<-array(dim=c(2, maxind))
    M1y<-array(dim=c(2, maxind))
    tempind<-array(dim=c(2,2, maxind)) #females/males, adults/first years
    
    for(i in 1:inpop[1,1]){
      tempind[1,1,i]<-which(Find[c(4,7),1,i]==1)
      if(tempind[1,1,i]==1){
        tempsurv<-rbinom(1, 1, phiad[s])
        if(Find[6,1,i]==1){ #if they stayed, do they come back?
          Fad[1,i]<-rbinom(1,tempsurv,dispersalC2[s])
        }else if (Find[6,1,i]==0){ #if they left, do they come back?
          Fad[1,i]<-rbinom(1,tempsurv,dispersalC1[s])
        }
      }else if(tempind[1,1,i]==2){ #if they are dead, stay dead
        Fad[2,i]<-1
        Fad[1,i]<-NA
      }
    }
    
    for(i in 1:inpop[2,1]){
      tempind[2,1,i]<-which(Mind[c(4,7), 1, i]==1)
      if(tempind[2,1,i]==1){
        tempsurv<-rbinom(1,1,phiad[s])
        if(Mind[6,1,i]==1){
          Mad[1,i]<-rbinom(1,tempsurv, dispersalC2[s])
        }else if (Mind[6,1,i]==0){
          Mad[1,i]<-rbinom(1, tempsurv, dispersalC1[s])
        }
      }else if (tempind[2,1,i]==2){
        Mad[2,i]<-1
        Mad[1,i]<-NA
      }
    }
    
    #first years
    if(inpopsub[1,1]>0){
      for(i in 1:inpopsub[1,1]){
        tempind[1,2,i]<-which(Find[c(4,7),2,i]==1)
        if(tempind[1,2,i]==1){
          F1y[1,i]<-rbinom(1,1,phiad[s])
        }else if(tempind[1,2,i]==2){
          F1y[2,i]<-1
          F1y[1,i]<-0
        }
      }
    }
    
    if(inpopsub[2,1]>0){
      for(i in 1:inpopsub[2,1]){
        tempind[2,2,i]<-which(Mind[c(4,7),2,i]==1)
        if(tempind[2,2,i]==1){
          M1y[1,i]<-rbinom(1,1,phiad[s])
        }else if(tempind[2,2,i]==2){
          M1y[2,i]<-1
          M1y[1,i]<-0
        }
      }
    }
    count_n1F[s]<-sum(F1y[1,], na.rm=T)
    count_n1M[s]<-sum(M1y[1,], na.rm=T)
    count_nadF[s]<-sum(Fad[1,], na.rm=T)
    count_nadM[s]<-sum(Mad[1,], na.rm=T)
    #counter[s]<-ADmales[s]+ADfemales[s]+FYmales[s]+FYfemales[s]
  }
  counter<-ADmales+ADfemales+FYmales+FYfemales
  out<-list(count_n1F=count_n1F, count_n1M=count_n1M,
            count_nadF=count_nadF,count_nadM=count_nadM, 
            fecC=fecC, fec=fec, phiad=phiad, phij=phij, 
            counter=counter)
}
#adults with dependent young
#males=females
Alternative1to3RY_to_t2_COMBO<-function(rel_site,ADmales,ADfemales,
                                  #source_site,
                                  alternative, nsims, fec_source,
                                  siteParams, relParams){
  
  #elicitation parameters a site
  phiad<-siteParams$phiad
  phij<-siteParams$phij
  fec<-siteParams$fec
  
  dispersalA<-relParams$dispersalA
  dispersalB<-relParams$dispersalB
  dispersalC1<-relParams$dispersalC1
  dispersalC2<-relParams$dispersalC2
  dispersalD<-relParams$dispersalD
  adsuvA<-relParams$adsuvA
  adsuvB<-relParams$adsuvB
  juv_suvA<-relParams$juv_suvA
  juv_suvB<-relParams$juv_suvB
  fecB<-relParams$fecB
  fecC<-relParams$fecC
  
  
  #Release year adult array:
  #1: Adults
  #2: number of chicks produced
  #3: did the adults survive the first month
  #4: second month
  #5: did they reproduce again, number of chicks
  #6: did they leave the release site prior to the end of the breeding season
  #7: are they dead?
  
  #release year young array:
  #1: young
  #2: NA
  #3: did the young survive the first month
  #4: second month
  #5: NA
  #6: did they leave the release site prior to the end of the breeding season
  #7: are they dead?
  #outs<-matrix(nrow=nsims, ncol=4)
  count_n1F<-count_n1M<-count_nadF<-count_nadM<-numeric(length(nsims))#counter<-
  for(s in 1:nsims){
    if(ADmales==0 && ADfemales==0){
      count_n1F[s]<-0
      count_n1M[s]<-0
      count_nadF[s]<-0
      count_nadM[s]<-0
      #outs<-matrix(nrow=nsims, ncol=4)
      #outs[s,]<-c(count_n1F, count_n1M, count_nadF, count_nadM)
      
      #add in counter of number adults released, including nestlings
      #that became adults, whether they stayed at the site or not
      #would be after they survived from t to t+1, doesnt matter if they stayed
      #wouldnt include the young produced at the site
      #so could be something like:
      #counter[s]<-0
    } else {
      maxind<-ADmales*ADfemales+50
      
      Find<-array(dim=c(7,2,maxind))
      Mind<-array(dim=c(7,2,maxind))
      #states, ages= c(adults, young),ind
      
      
      Find[1,1,1:ADfemales]<-1
      Mind[1,1,1:ADmales]<-1
      
      inpop<-array(dim=c(2,2))#females/males, adults/young
      inpop[1,1]<-ADfemales
      inpop[2,1]<-ADmales
      
      
      #randomly draw whether they may leave or reproduce again first
      br<-sample(2:3,1,replace=T)
      
      for(i in 1:inpop[1,1]){
        Find[2,1,i]<-rpois(1,fec_source[s])#fec[s,source_site[s]])
        Mind[2,1,i]<-rpois(1,fec_source[s])#fec[s,source_site[s]])
        #make sure each pair has at least one dep young
        if(Mind[2,1,i]==1 & Find[2,1,i]==0){
          if(rbinom(1,1,0.5)==1){
            Mind[2,1,i]<-1
          }else{
            Find[2,1,i]<-1
          }
        }
        #did they survive the 1st month?
        Find[3,1,i]<-rbinom(1,1,phiad[s]*adsuvA[s])
        #did they survive the 2nd month?
        Find[4,1,i]<-ifelse(Find[3,1,i]==1, rbinom(1, Find[3,1,i], phiad[s]*adsuvB[s]), NA)
        #did they survive the 1st month?
        Mind[3,1,i]<-rbinom(1,1,phiad[s]*adsuvA[s])
        #did they survive the 2nd month?
        Mind[4,1,i]<-ifelse(Mind[3,1,i]==1, rbinom(1, Mind[3,1,i], phiad[s]*adsuvB[s]), NA)
        #are they dead at during initial year?
        Find[7,1,i]<-ifelse(Find[4,1,i]==0 | Find[3,1,i]==0, 1, NA)
        Mind[7,1,i]<-ifelse(Mind[4,1,i]==0 | Mind[3,1,i]==0, 1, NA)
        
        if(br==2){
          #do they reproduce again?
          Find[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecB[s]), NA)
          Mind[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecB[s]), NA)
          #do they disperse prior to end of breeding season?
          if(Find[3,1,i]==0 | Find[4,1,i]==0){
            Find[6,1,i]<-NA
          } else if (Find[4,1,i]==1){
            Find[6,1,i]<-rbinom(1,Find[4,1,i], 1-dispersalA[s])
          }
          if(Mind[3,1,i]==0 | Mind[4,1,i]==0){
            Mind[6,1,i]<-NA
          } else if (Mind[4,1,i]==1){
            Mind[6,1,i]<-rbinom(1,Mind[4,1,i], 1-dispersalA[s])
          }
        }
        if(br==3){
          #do they disperse prior to end of breeding season?
          if(Find[3,1,i]==0 | Find[4,1,i]==0){
            Find[6,1,i]<-NA
          } else if (Find[4,1,i]==1){
            Find[6,1,i]<-rbinom(1,Find[4,1,i], 1-dispersalA[s])
          }
          if(Mind[3,1,i]==0 | Mind[4,1,i]==0){
            Mind[6,1,i]<-NA
          } else if (Mind[4,1,i]==1){
            Mind[6,1,i]<-rbinom(1,Mind[4,1,i], 1-dispersalA[s])
          }
          #do they reproduce again?
          Find[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecB[s]), NA)
          Mind[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecB[s]), NA)
        }
      }
      
      inpopsub<-array(dim=c(2,2)) #females/males, release young/second breeding attempt at release site
      
      inpopsub[1,1]<-sum(Find[2,1,1:inpop[1,1]], na.rm=T)
      inpopsub[1,2]<-sum(Find[5,1,1:inpop[1,1]], na.rm=T)
      inpopsub[2,1]<-sum(Mind[2,1,1:inpop[1,1]], na.rm=T)
      inpopsub[2,2]<-sum(Mind[5,1,1:inpop[1,1]], na.rm=T)
      
      Find[1,2,1:inpopsub[1,1]]<-ifelse(inpopsub[1,1]>0, rep(1,inpopsub[1,1]), NA)
      Mind[1,2,1:inpopsub[2,1]]<-ifelse(inpopsub[2,1]>0, rep(1,inpopsub[2,1]), NA)
      Find[1,2,(inpopsub[1,1]+1):(inpopsub[1,1]+inpopsub[1,2])]<-ifelse(inpopsub[1,2]>0, rep(1,inpopsub[1,2]), NA)
      Mind[1,2,(inpopsub[2,1]+1):(inpopsub[2,1]+inpopsub[2,2])]<-ifelse(inpopsub[2,2]>0, rep(1,inpopsub[2,2]), NA)
      
      if(inpopsub[1,1]>0){
        for(i in 1:inpopsub[1,1]){
          #do they survive their first month?
          Find[3,2,i]<-rbinom(1,1,phij[s]*juv_suvA[s])
          #do they survive their second month?
          Find[4,2,i]<-ifelse(Find[3,2,i]==1, rbinom(1,Find[3,2,i], phij[s]*juv_suvB[s]), NA)
          #are they dead?
          Find[7,2,i]<-ifelse(Find[3,2,i]==0 | Find[4,2,i]==0, 1, NA)
          #do they leave the release site prior to the end of the breeding season?
          if(Find[3,2,i]==0 | Find[4,2,i]==0){
            Find[6,2,i]<-NA
          }else if (Find[4,2,i]==1){
            Find[6,2,i]<-rbinom(1, Find[4,2,i],1-dispersalB[s])
          }
        }
      }
      #split up because rates are different if you are born there
      if(inpopsub[1,2]>0){
        for(i in (inpopsub[1,1]+1):(inpopsub[1,1]+inpopsub[1,2])){
          #do they survive their first month?
          Find[3,2,i]<-rbinom(1,1,phij[s])
          #do they survive their second month? 
          #TODO: I think they just survive as juveniles - no PR effects?
          Find[4,2,i]<-Find[3,2,i]#ifelse(Find[3,2,i]==1, rbinom(1,Find[3,2,i], phij*juv_suvB), NA)
          #are they dead?
          Find[7,2,i]<-ifelse(Find[3,2,i]==0 | Find[4,2,i]==0, 1, NA)
          #do they leave the release site prior to the end of the breeding season?
          if(Find[3,2,i]==0 | Find[4,2,i]==0){
            Find[6,2,i]<-NA
          }else if (Find[4,2,i]==1){
            Find[6,2,i]<-rbinom(1, Find[4,2,i],1-dispersalB[s])
          }
        }
      }
      
      if(inpopsub[2,1]>0){
        for(i in 1:inpopsub[2,1]){
          #do they survive their first month?
          Mind[3,2,i]<-rbinom(1,1,phij[s]*juv_suvA[s])
          #do they survive their second month?
          Mind[4,2,i]<-ifelse(Mind[3,2,i]==1, rbinom(1,Mind[3,2,i], phij[s]*juv_suvB[s]), NA)
          #are they dead?
          Mind[7,2,i]<-ifelse(Mind[3,2,i]==0 | Mind[4,2,i]==0, 1, NA)
          #do they leave the release site prior to the end of the breeding season?
          if(Mind[3,2,i]==0 | Mind[4,2,i]==0){
            Mind[6,2,i]<-NA
          }else if (Mind[4,2,i]==1){
            Mind[6,2,i]<-rbinom(1, Mind[4,2,i],1-dispersalB[s])
          }
        }
      }
      if(inpopsub[2,2]>0){
        for(i in (inpopsub[2,1]+1):(inpopsub[2,1]+inpopsub[2,2])){
          #do they survive their first month?
          Mind[3,2,i]<-rbinom(1,1,phij[s])
          #do they survive their second month?
          Mind[4,2,i]<-Mind[3,2,i]#ifelse(Mind[3,2,i]==1, rbinom(1,Mind[3,2,i], phij*juv_suvB), NA)
          #are they dead?
          Mind[7,2,i]<-ifelse(Mind[3,2,i]==0 | Mind[4,2,i]==0, 1, NA)
          #do they leave the release site prior to the end of the breeding season?
          if(Mind[3,2,i]==0 | Mind[4,2,i]==0){
            Mind[6,2,i]<-NA
          }else if (Mind[4,2,i]==1){
            Mind[6,2,i]<-rbinom(1, Mind[4,2,i],1-dispersalB[s])
          }
        }
      }
      
      #end of year 1, release year
      #need an array of adults that returned and 1st years that returned
      
      
      
      inpop[1,2]<-inpop[1,1]+sum(inpopsub[1,], na.rm=T)
      inpop[2,2]<-inpop[2,1]+sum(Mind[1,2,], na.rm=T)
      
      #Find[,1,(inpop[1,1]+1):inpop[1,2]]<-Find[,2,1:sum(inpopsub[1,], na.rm=T)]
      #Mind[,1,(inpop[2,1]+1):inpop[2,2]]<-Mind[,2,1:sum(inpopsub[2,], na.rm=T)]
      
      
      #Change this to arrays for 1st years and one for adults
      Fad<-array(dim=c(2, maxind))
      Mad<-array(dim=c(2, maxind))
      F1y<-array(dim=c(2, maxind))
      M1y<-array(dim=c(2, maxind))
      #Second year array combines adults and young from RY in the next year:
      #1 return as adults
      #2 return as first years
      #if they returned and are not dead
      # #3 are they dead
      # Find2<-array(dim=c(3,maxind))
      # Mind2<-array(dim=c(3,maxind))
      tempind<-array(dim=c(2,2,maxind)) #females/males, adults/1st years
      
      #in order to comeback from last year, they need to survive and 
      #return
      #phiad*dispersalC or phiad*DispersalD (for 1st years)
      
      for(i in 1:inpop[1,1]){
        tempind[1,1,i]<-which(Find[c(4,7),1,i]==1)
        if(tempind[1,1,i]==1){
          #did they survive?
          tempsurv<-rbinom(1,1,phiad[s])
          if(Find[6,1,i]==1){ 
            #if they stayed, do they come back?
            Fad[1,i]<-rbinom(1,tempsurv,dispersalC2[s])
          }else if (Find[6,1,i]==0){ #if they left, do they come back?
            Fad[1,i]<-rbinom(1,tempsurv,dispersalC1[s]) #TODO: change these
          }
        }else if(tempind[1,1,i]==2){ #if they are dead, stay dead
          Fad[2,i]<-1
          Fad[1,i]<-NA
        }
      }
      
      for(i in 1:inpop[2,1]){
        tempind[2,1,i]<-which(Mind[c(4,7),1,i]==1)
        if(tempind[2,1,i]==1){
          tempsurv<-rbinom(1,1,phiad[s])
          if(Mind[6,1,i]==1){ #if they stayed, do they come back?
            Mad[1,i]<-rbinom(1,tempsurv,dispersalC2[s])
          }else if (Mind[6,1,i]==0){ #if they left, do they come back?
            Mad[1,i]<-rbinom(1,tempsurv,dispersalC1[s]) #TODO: change this
          }
        }else if(tempind[2,1,i]==2){ #if they are dead, stay dead
          Mad[2,i]<-1
          Mad[1,i]<-NA
        }
      }
      FYcounter<-matrix(nrow=2, ncol=maxind) #females/males in row
      #first-years
      if(inpopsub[1,1]>0){
        for(i in 1:inpopsub[1,1]){
          tempind[1,2,i]<-which(Find[c(4,7),2,i]==1)
          if(tempind[1,2,i]==1){
            #did they survive?
            tempsurv<-rbinom(1,1,phiad[s])
            FYcounter[1,i]<-tempsurv
            if(Find[6,2,i]==1){ 
              #if they stayed, do they come back?
              F1y[1,i]<-rbinom(1,tempsurv,dispersalD[s])
            }else if (Find[6,2,i]==0){ #if they left, do they come back?
              F1y[1,i]<-rbinom(1,tempsurv,dispersalD[s]) #TODO: change these
            }
          }else if(tempind[1,2,i]==2){ #if they are dead, stay dead
            F1y[2,i]<-1
            F1y[1,i]<-NA
          }
        }
      }
      if(inpopsub[2,1]>0){
        for(i in 1:inpopsub[2,1]){
          tempind[2,2,i]<-which(Mind[c(4,7),2,i]==1)
          if(tempind[2,2,i]==1){
            #did they survive?
            tempsurv<-rbinom(1,1,phiad[s])
            FYcounter[2,i]<-tempsurv
            if(Mind[6,2,i]==1){ 
              #if they stayed, do they come back?
              M1y[1,i]<-rbinom(1,tempsurv,dispersalD[s])
            }else if (Mind[6,2,i]==0){ #if they left, do they come back?
              M1y[1,i]<-rbinom(1,tempsurv,dispersalD[s]) #TODO: change these
            }
          }else if(tempind[2,2,i]==2){ #if they are dead, stay dead
            M1y[2,i]<-1
            M1y[1,i]<-NA
          }
        }
      }
      #first years that were born at the site
      if(inpopsub[1,2]>0){
        for(i in (inpopsub[1,1]+1):(inpopsub[1,1]+inpopsub[1,2])){
          tempind[1,2,i]<-which(Find[c(4,7),2,i]==1)
          if(tempind[1,2,i]==1){
            #did they survive?
            tempsurv<-rbinom(1,1,phiad[s])
            if(Find[6,2,i]==1){ 
              #if they stayed, do they come back?
              F1y[1,i]<-rbinom(1,1,phiad[s])
              #F1y[1,i]<-rbinom(1,tempsurv,dispersalD)
            }else if (Find[6,2,i]==0){ #if they left, do they come back?
              F1y[1,i]<-rbinom(1,1,phiad[s])
              #F1y[1,i]<-rbinom(1,tempsurv,dispersalD) #TODO: change these
            }
          }else if(tempind[1,2,i]==2){ #if they are dead, stay dead
            F1y[2,i]<-1
            F1y[1,i]<-NA
          }
        }
      }
      #first years that were born at the site
      if(inpopsub[2,2]>0){
        for(i in (inpopsub[2,1]+1):(inpopsub[2,1]+inpopsub[2,2])){
          tempind[2,2,i]<-which(Mind[c(4,7),2,i]==1)
          if(tempind[2,2,i]==1){
            #did they survive?
            tempsurv<-rbinom(1,1,phiad[s])
            if(Mind[6,2,i]==1){ 
              #if they stayed, do they come back?
              M1y[1,i]<-rbinom(1,1,phiad[s])
              #F1y[1,i]<-rbinom(1,tempsurv,dispersalD)
            }else if (Mind[6,2,i]==0){ #if they left, do they come back?
              M1y[1,i]<-rbinom(1,1,phiad[s])
              #F1y[1,i]<-rbinom(1,tempsurv,dispersalD) #TODO: change these
            }
          }else if(tempind[2,2,i]==2){ #if they are dead, stay dead
            M1y[2,i]<-1
            M1y[1,i]<-NA
          }
        }
      }
      count_n1F[s]<-sum(F1y[1,], na.rm=T)
      count_n1M[s]<-sum(M1y[1,], na.rm=T)
      count_nadF[s]<-sum(Fad[1,], na.rm=T)
      count_nadM[s]<-sum(Mad[1,], na.rm=T)
      #outs<-matrix(nrow=nsims, ncol=4)
      #outs[s,]<-c(count_n1F, count_n1M, count_nadF, count_nadM)
      
      #add in counter of number adults released, including nestlings
      #that became adults, whether they stayed at the site or not
      #would be after they survived from t to t+1, doesnt matter if they stayed
      #wouldnt include the young produced at the site
      #so could be something like:
      #counter[s]<-ADmales[s]+ADfemales[s]#+sum(FYcounter[1,], na.rm=T)+sum(FYcounter[2,], na.rm=T)
      
    }
  }
  counter<-ADmales+ADfemales
  out<-list(count_n1F=count_n1F, count_n1M=count_n1M,
            count_nadF=count_nadF,count_nadM=count_nadM, 
            fecC=fecC, fec=fec, phiad=phiad, phij=phij, counter=counter)
}
#independent young
#note: males do not = females
Alternative8to11RY_to_t2_COMBO<-function(rel_site,Indmales,Indfemales, 
                                   alternative, nsims, siteParams, relParams){
  
  #elicitation parameters a site
  phiad<-siteParams$phiad
  phij<-siteParams$phij
  fec<-siteParams$fec
  #elicitation parameters, for each alternative
  dispersalB<-relParams$dispersalB
  dispersalD<-relParams$dispersalD
  juv_suvA<-relParams$juv_suvA
  juv_suvB<-relParams$juv_suvB
  fecB<-relParams$fecB
  fecC<-relParams$fecC
  
  
  #Release year young array - Find, Mind:
  #1: independent young
  #2: NA
  #3: did the young survive the first month
  #4: second month
  #5: NA
  #6: did they leave the release site prior to the end of the breeding season
  #7: are they dead?
  count_n1F<-count_n1M<-count_nadF<-count_nadM<-numeric(length(nsims))#counter<-
  #1:7 in array above: ind yound release, first month survival, second month survival
  # did they stay at the release site, did they die, did they survive to adults
  for(s in 1:nsims){
    maxind<-Indmales+Indfemales+10
    
    Find<-array(dim=c(7,maxind))
    Mind<-array(dim=c(7,maxind))
    #states, ind
    
    Find[1,1:Indfemales]<-1
    Mind[1,1:Indmales]<-1
    
    inpop<-array(dim=c(2,2))#females/males
    inpop[1,1]<-Indfemales
    inpop[2,1]<-Indmales
    
    if(inpop[1,1]>0){
      for(i in 1:inpop[1,1]){
        #did they survive the 1st month?
        Find[3,i]<-rbinom(1,1,phij[s]*juv_suvA[s])
        #did they survive the 2nd month?
        Find[4,i]<-ifelse(Find[3,i]==1, rbinom(1, Find[3,i], phij[s]*juv_suvB[s]), NA)
        #are they dead at during initial year?
        Find[7,i]<-ifelse(Find[4,i]==0 | Find[3,i]==0, 1, NA)
        #do they disperse prior to end of breeding season?
        if(Find[3,i]==0 | Find[4,i]==0){
          Find[6,i]<-NA
        } else if (Find[4,i]==1){
          Find[6,i]<-rbinom(1,Find[4,i], 1-dispersalB[s])
        }
      }
    }
    if(inpop[2,1]>0){
      for(i in 1:inpop[2,1]){
        #did they survive the 1st month?
        Mind[3,i]<-rbinom(1,1,phij[s]*juv_suvA[s])
        #did they survive the 2nd month?
        Mind[4,i]<-ifelse(Mind[3,i]==1, rbinom(1, Mind[3,i], phij[s]*juv_suvB[s]), NA)
        #are they dead at during initial year?
        Mind[7,i]<-ifelse(Mind[4,i]==0 | Mind[3,i]==0, 1, NA)
        #do they disperse prior to end of breeding season?
        if(Mind[3,i]==0 | Mind[4,i]==0){
          Mind[6,i]<-NA
        } else if (Mind[4,i]==1){
          Mind[6,i]<-rbinom(1,Mind[4,i], 1-dispersalB[s])
        }
      }
    }

    
    #end year 1
    F1y<-array(dim=c(2, maxind))
    M1y<-array(dim=c(2,maxind))
    FYcounter<-matrix(nrow=2, ncol=maxind) #females/males
    tempind<-array(dim=c(2, maxind)) #females/males
    if(inpop[1,1]>0){
      for(i in 1:inpop[1,1]){
        tempind[1,i]<-which(Find[c(4,7),i]==1)
        if(tempind[1,i]==1){
          tempsurv<-rbinom(1,1,phiad[s])
          FYcounter[1,i]<-tempsurv
          if(Find[6,i]==1){
            F1y[1,i]<-rbinom(1, tempsurv, dispersalD[s])
          }else if(Find[6,i]==0){
            F1y[1,i]<-rbinom(1,tempsurv, dispersalD[s])
          }
        }else if (tempind[1,i]==2){
          F1y[2,i]<-1
          F1y[1,i]<-NA
        }
      }
    }
    if(inpop[2,1]>0){
      for(i in 1:inpop[2,1]){
        tempind[2,i]<-which(Mind[c(4,7),i]==1)
        if(tempind[2,i]==1){
          tempsurv<-rbinom(1,1,phiad[s])
          FYcounter[2,i]<-tempsurv
          if(Mind[6,i]==1){
            M1y[1,i]<-rbinom(1, tempsurv, dispersalD[s])
          }else if(Mind[6,i]==0){
            M1y[1,i]<-rbinom(1,tempsurv, dispersalD[s])
          }
        }else if (tempind[2,i]==2){
          M1y[2,i]<-1
          M1y[1,i]<-NA
        }
      }
    }
    

    count_n1F[s]<-sum(F1y[1,], na.rm=T)
    count_n1M[s]<-sum(M1y[1,], na.rm=T)
    #counter[s]<-Indmales[s]+Indfemales[s]#sum(FYcounter[1,], na.rm=T)+sum(FYcounter[2,], na.rm=T)
  }
  counter<-Indmales+Indfemales
  out<-list(count_n1F=count_n1F, count_n1M=count_n1M,
            count_nadF=count_nadF,count_nadM=count_nadM, 
            fecC=fecC, fec=fec, phiad=phiad, phij=phij, 
            counter=counter)
}
# elicitedparamsSite<-function(rel_site, nsims){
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
#   
#   fec<-(nestsuccess*nestppair*fledglingspnest)/2
#   paramslist<-list(phiad=phiad, phij=phij, fec=fec)
#   return(paramslist)
# }
elicitedparamsRelease<-function(alternative, nsims){
  if(alternative %in% c("Alternative 1", "Alternative 2", "Alternative 3")){
    #elicitation parameters, for each alternative
    dispersalA_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Dispersal (a)",
                                           SHLAParams$Alternative==alternative,
                                           SHLAParams$Site=="All")
    dispersalA<-replicate(nsims, rbetamix(alpha=dispersalA_temp$alphas, 
                                          beta=dispersalA_temp$betas, num_ex=3))
    dispersalB_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Dispersal (b)",
                                           SHLAParams$Alternative==alternative,
                                           SHLAParams$Site=="All")
    dispersalB<-replicate(nsims, rbetamix(alpha=dispersalB_temp$alphas, 
                                          beta=dispersalB_temp$betas, num_ex=3))
    dispersalC1_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Dispersal (c1)",
                                            SHLAParams$Alternative==alternative,
                                            SHLAParams$Site=="All")
    dispersalC1<-replicate(nsims, rbetamix(alpha=dispersalC1_temp$alphas, 
                                           beta=dispersalC1_temp$betas, num_ex=3))
    dispersalC2_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Dispersal (c2)",
                                            SHLAParams$Alternative==alternative,
                                            SHLAParams$Site=="All")
    dispersalC2<-replicate(nsims, rbetamix(alpha=dispersalC2_temp$alphas, 
                                           beta=dispersalC2_temp$betas, num_ex=3))
    dispersalD_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Dispersal (d)",
                                           SHLAParams$Alternative==alternative,
                                           SHLAParams$Site=="All")
    dispersalD<-replicate(nsims, rbetamix(alpha=dispersalD_temp$alphas, 
                                          beta=dispersalD_temp$betas, num_ex=3))
    adsuvA_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Adult Survival (a)",
                                       SHLAParams$Alternative==alternative,
                                       SHLAParams$Site=="All")
    adsuvA<-replicate(nsims, rbetamix(alpha=adsuvA_temp$alphas, 
                                      beta=adsuvA_temp$betas, num_ex=3))
    adsuvB_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Adult Survival (b)",
                                       SHLAParams$Alternative==alternative,
                                       SHLAParams$Site=="All")
    adsuvB<-replicate(nsims, rbetamix(alpha=adsuvB_temp$alphas, 
                                      beta=adsuvB_temp$betas, num_ex=3))
    juv_suvA_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Hatch-year Survival (a)",
                                         SHLAParams$Alternative==alternative,
                                         SHLAParams$Site=="All")
    juv_suvA<-replicate(nsims, rbetamix(alpha=juv_suvA_temp$alphas, 
                                        beta=juv_suvA_temp$betas, num_ex=3))
    juv_suvB_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Hatch-year Survival (b)",
                                         SHLAParams$Alternative==alternative,
                                         SHLAParams$Site=="All")
    juv_suvB<-replicate(nsims, rbetamix(alpha=juv_suvB_temp$alphas, 
                                        beta=juv_suvB_temp$betas, num_ex=3))
    
    fecB_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Fecundity (b)",
                                     SHLAParams$Alternative==alternative,
                                     SHLAParams$Site=="All")
    fecB<-replicate(nsims, rbetamix(alpha=fecB_temp$alphas, 
                                    beta=fecB_temp$betas, num_ex=3))
    fecC_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Fecundity (c)",
                                     SHLAParams$Alternative==alternative,
                                     SHLAParams$Site=="All")
    fecC<-replicate(nsims, rbetamix(alpha=fecC_temp$alphas, 
                                    beta=fecC_temp$betas, num_ex=3))
    paramslist<-list(dispersalA=dispersalA, dispersalB=dispersalB, 
                     dispersalC1=dispersalC1, dispersalC2=dispersalC2, 
                     dispersalD=dispersalD, adsuvA=adsuvA, adsuvB=adsuvB,
                     juv_suvA=juv_suvA, juv_suvB=juv_suvB,
                     fecB=fecB,fecC=fecC)
  }else if(alternative %in% c("Alternative 4", "Alternative 5", "Alternative 6", "Alternative 7")){
    #elicitation parameters, for each alternative
    dispersalA_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Dispersal (a)",
                                           SHLAParams$Alternative==alternative,
                                           SHLAParams$Site=="All")
    dispersalA<-replicate(nsims, rbetamix(alpha=dispersalA_temp$alphas, 
                                          beta=dispersalA_temp$betas, num_ex=3))
    dispersalC1_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Dispersal (c1)",
                                            SHLAParams$Alternative==alternative,
                                            SHLAParams$Site=="All")
    dispersalC1<-replicate(nsims, rbetamix(alpha=dispersalC1_temp$alphas, 
                                           beta=dispersalC1_temp$betas, num_ex=3))
    dispersalC2_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Dispersal (c2)",
                                            SHLAParams$Alternative==alternative,
                                            SHLAParams$Site=="All")
    dispersalC2<-replicate(nsims, rbetamix(alpha=dispersalC2_temp$alphas, 
                                           beta=dispersalC2_temp$betas, num_ex=3))
    adsuvA_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Adult Survival (a)",
                                       SHLAParams$Alternative==alternative,
                                       SHLAParams$Site=="All")
    adsuvA<-replicate(nsims, rbetamix(alpha=adsuvA_temp$alphas, 
                                      beta=adsuvA_temp$betas, num_ex=3))
    adsuvB_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Adult Survival (b)",
                                       SHLAParams$Alternative==alternative,
                                       SHLAParams$Site=="All")
    adsuvB<-replicate(nsims, rbetamix(alpha=adsuvB_temp$alphas, 
                                      beta=adsuvB_temp$betas, num_ex=3))
    fecA_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Fecundity (a)",
                                     SHLAParams$Alternative==alternative,
                                     SHLAParams$Site=="All")
    fecA<-replicate(nsims, rbetamix(alpha=fecA_temp$alphas, 
                                    beta=fecA_temp$betas, num_ex=3))
    fecC_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Fecundity (c)",
                                     SHLAParams$Alternative==alternative,
                                     SHLAParams$Site=="All")
    fecC<-replicate(nsims, rbetamix(alpha=fecC_temp$alphas, 
                                    beta=fecC_temp$betas, num_ex=3))
    paramslist<-list(dispersalA=dispersalA,
                     dispersalC1=dispersalC1, dispersalC2=dispersalC2, 
                    adsuvA=adsuvA, adsuvB=adsuvB,
                     fecA=fecA,fecC=fecC)
  }else if(alternative %in% c("Alternative 8", "Alternative 9", "Alternative 10", "Alternative 11")){
    dispersalB_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Dispersal (b)",
                                           SHLAParams$Alternative==alternative,
                                           SHLAParams$Site=="All")
    dispersalB<-replicate(nsims, rbetamix(alpha=dispersalB_temp$alphas, 
                                          beta=dispersalB_temp$betas, num_ex=3))
    dispersalD_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Dispersal (d)",
                                           SHLAParams$Alternative==alternative,
                                           SHLAParams$Site=="All")
    dispersalD<-replicate(nsims, rbetamix(alpha=dispersalD_temp$alphas, 
                                          beta=dispersalD_temp$betas, num_ex=3))
    juv_suvA_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Hatch-year Survival (a)",
                                         SHLAParams$Alternative==alternative,
                                         SHLAParams$Site=="All")
    juv_suvA<-replicate(nsims, rbetamix(alpha=juv_suvA_temp$alphas, 
                                        beta=juv_suvA_temp$betas, num_ex=3))
    juv_suvB_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Hatch-year Survival (b)",
                                         SHLAParams$Alternative==alternative,
                                         SHLAParams$Site=="All")
    juv_suvB<-replicate(nsims, rbetamix(alpha=juv_suvB_temp$alphas, 
                                        beta=juv_suvB_temp$betas, num_ex=3))
    fecC_temp<-SHLAParams %>% filter(SHLAParams$Parameter=="Fecundity (c)",
                                     SHLAParams$Alternative==alternative,
                                     SHLAParams$Site=="All")
    fecC<-replicate(nsims, rbetamix(alpha=fecC_temp$alphas, 
                                    beta=fecC_temp$betas, num_ex=3))
    paramslist<-list(dispersalB=dispersalB, dispersalD=dispersalD, 
                      juv_suvA=juv_suvA, juv_suvB=juv_suvB, 
                      fecC=fecC)
  }
  return(paramslist)
}
ABPandADY_comboRY_to_t2<-function(rel_site, alternativeABP, alternativeADY, 
                                  ABPmales, ABPfemales, #may need FY
                                  ABPFYfemales, ABPFYmales,
                                  ADYmales, ADYfemales, 
                                  nsims, fec_source,
                                  phiadR=phiadR, phijR=phijR, fecR=fecR){

  #siteParams<-elicitedparamsSite(rel_site, nsims)
  siteParams<-list(phiad=phiadR, phij=phijR, fec=fecR)
  ABP_releaseParams<-elicitedparamsRelease(alternativeABP, nsims)
  ADY_releaseParams<-elicitedparamsRelease(alternativeADY, nsims)

  ABP<-Alternative4to7RY_to_t2_COMBO(rel_site=rel_site, ADmales=ABPmales, 
                                     ADfemales=ABPfemales, FYfemales=ABPFYfemales, 
                                     FYmales=ABPFYmales, alternative=alternativeABP, 
                                     nsims=nsims, siteParams=siteParams, 
                                     relParams=ABP_releaseParams)
  ADY<-Alternative1to3RY_to_t2_COMBO(rel_site=rel_site, ADmales=ADYmales, 
                                     ADfemales=ADYfemales, alternative=alternativeADY, 
                                     nsims=nsims, siteParams=siteParams, 
                                     relParams=ADY_releaseParams, 
                                     fec_source=fec_source)

  lambdaABP<-(ABP$fec*ABP$fecC*ABP$count_n1F + ABP$fec*ABP$fecC*ABP$count_nadF)*ABP$phij
  lambdaADY<-(ADY$fec*ADY$fecC*ADY$count_n1F + ADY$fec*ADY$fecC*ADY$count_nadF)*ADY$phij
  COUNT_N1M_premove<-rpois(nsims, lambdaABP)+rpois(nsims, lambdaADY)
  COUNT_N1F_premove<-rpois(nsims, lambdaABP)+rpois(nsims, lambdaADY)

  out<-list(count_n1F=ABP$count_n1F+ADY$count_n1F, 
            count_n1M=ABP$count_n1M+ADY$count_n1M, 
            count_nadF=ABP$count_nadF+ADY$count_nadF, 
            count_nadM=ABP$count_nadM+ADY$count_nadM,
            fec=siteParams$fec, phiad=siteParams$phiad, phij=siteParams$phij, 
            counter=ABP$counter+ABP$counter, 
            COUNT_N1M_premove=COUNT_N1M_premove,
            COUNT_N1F_premove=COUNT_N1F_premove)
  return(out)
}
ABPandIND_comboRY_to_t2<-function(rel_site, alternativeABP, alternativeIND, 
                                  ABPmales, ABPfemales, ABPFYfemales, ABPFYmales, 
                                  Indmales,Indfemales, nsims,
                                  phiadR, phijR, fecR){
  
  #siteParams<-elicitedparamsSite(rel_site, nsims)
  siteParams<-list(phiad=phiadR, phij=phijR, fec=fecR)
  ABP_releaseParams<-elicitedparamsRelease(alternative=alternativeABP, nsims)
  IND_releaseParams<-elicitedparamsRelease(alternative=alternativeIND, nsims)
  
  ABP<-Alternative4to7RY_to_t2_COMBO(rel_site=rel_site, ADmales=ABPmales, 
                                     ADfemales=ABPfemales, FYfemales=ABPFYfemales, 
                                     FYmales=ABPFYmales, alternative=alternativeABP, 
                                     nsims=nsims, siteParams=siteParams, 
                                     relParams=ABP_releaseParams)
  IND<-Alternative8to11RY_to_t2_COMBO(rel_site=rel_site, 
                                      Indmales=Indmales,Indfemales=Indfemales, 
                                     alternative=alternativeIND, 
                                     nsims=nsims, siteParams=siteParams, 
                                     relParams=IND_releaseParams)
  
  lambdaABP<-(ABP$fec*ABP$fecC*ABP$count_n1F + ABP$fec*ABP$fecC*ABP$count_nadF)*ABP$phij
  lambdaIND<-(IND$fec*IND$fecC*IND$count_n1F + IND$fec*IND$fecC*IND$count_nadF)*IND$phij
  COUNT_N1M_premove<-rpois(nsims, lambdaABP)+rpois(nsims, lambdaIND)
  COUNT_N1F_premove<-rpois(nsims, lambdaABP)+rpois(nsims, lambdaIND)
  
  out<-list(count_n1F=ABP$count_n1F+IND$count_n1F, 
            count_n1M=ABP$count_n1M+IND$count_n1M, 
            count_nadF=ABP$count_nadF+IND$count_nadF, 
            count_nadM=ABP$count_nadM+IND$count_nadM,
            fec=siteParams$fec, phiad=siteParams$phiad, phij=siteParams$phij, 
            counter=ABP$counter+IND$counter, 
            COUNT_N1M_premove=COUNT_N1M_premove,
            COUNT_N1F_premove=COUNT_N1F_premove)
  return(out)
  
}
ADYandIND_comboRY_to_t2<-function(rel_site, alternativeADY, alternativeIND, 
                                  ADYmales, ADYfemales, fec_source, 
                                  Indmales,Indfemales, nsims, 
                                  phiadR, phijR, fecR){
  
  #siteParams<-elicitedparamsSite(rel_site, nsims)
  siteParams<-list(phiad=phiadR, phij=phijR, fec=fecR)
  ADY_releaseParams<-elicitedparamsRelease(alternative=alternativeADY, nsims)
  IND_releaseParams<-elicitedparamsRelease(alternative=alternativeIND, nsims)
  
  ADY<-Alternative1to3RY_to_t2_COMBO(rel_site=rel_site, ADmales=ADYmales, 
                                     ADfemales=ADYfemales, alternative=alternativeADY, 
                                     nsims=nsims, siteParams=siteParams, 
                                     relParams=ADY_releaseParams, 
                                     fec_source=fec_source)
  IND<-Alternative8to11RY_to_t2_COMBO(rel_site=rel_site, 
                                      Indmales=Indmales,Indfemales=Indfemales, 
                                      alternative=alternativeIND, 
                                      nsims=nsims, siteParams=siteParams, 
                                      relParams=IND_releaseParams)
  
  lambdaADY<-(ADY$fec*ADY$fecC*ADY$count_n1F + ADY$fec*ADY$fecC*ADY$count_nadF)*ADY$phij
  lambdaIND<-(IND$fec*IND$fecC*IND$count_n1F + IND$fec*IND$fecC*IND$count_nadF)*IND$phij
  COUNT_N1M_premove<-rpois(nsims, lambdaADY)+rpois(nsims, lambdaIND)
  COUNT_N1F_premove<-rpois(nsims, lambdaADY)+rpois(nsims, lambdaIND)
  
  out<-list(count_n1F=ADY$count_n1F+IND$count_n1F, 
            count_n1M=ADY$count_n1M+IND$count_n1M, 
            count_nadF=ADY$count_nadF+IND$count_nadF, 
            count_nadM=ADY$count_nadM+IND$count_nadM,
            fec=siteParams$fec, phiad=siteParams$phiad, phij=siteParams$phij, 
            counter=ADY$counter+IND$counter, 
            COUNT_N1M_premove=COUNT_N1M_premove,
            COUNT_N1F_premove=COUNT_N1F_premove)
  return(out)
  
}
ABPandADYandIND_comboRY_to_t2<-function(rel_site, 
                                        alternativeABP, alternativeADY, 
                                        alternativeIND,
                                  ABPmales, ABPfemales, #may need FY
                                  ABPFYfemales, ABPFYmales,
                                  ADYmales, ADYfemales, 
                                  Indmales,Indfemales,
                                  nsims, fec_source,
                                  phiadR, phijR, fecR){
  
  siteParams<-list(phiad=phiadR, phij=phijR, fec=fecR)
  #siteParams<-elicitedparamsSite(rel_site, nsims)
  ABP_releaseParams<-elicitedparamsRelease(alternativeABP, nsims)
  ADY_releaseParams<-elicitedparamsRelease(alternativeADY, nsims)
  IND_releaseParams<-elicitedparamsRelease(alternative=alternativeIND, nsims)
  
  ABP<-Alternative4to7RY_to_t2_COMBO(rel_site=rel_site, ADmales=ABPmales, 
                                     ADfemales=ABPfemales, FYfemales=ABPFYfemales, 
                                     FYmales=ABPFYmales, alternative=alternativeABP, 
                                     nsims=nsims, siteParams=siteParams, 
                                     relParams=ABP_releaseParams)
  ADY<-Alternative1to3RY_to_t2_COMBO(rel_site=rel_site, ADmales=ADYmales, 
                                     ADfemales=ADYfemales, alternative=alternativeADY, 
                                     nsims=nsims, siteParams=siteParams, 
                                     relParams=ADY_releaseParams, 
                                     fec_source=fec_source)
  IND<-Alternative8to11RY_to_t2_COMBO(rel_site=rel_site, 
                                      Indmales=Indmales,Indfemales=Indfemales, 
                                      alternative=alternativeIND, 
                                      nsims=nsims, siteParams=siteParams, 
                                      relParams=IND_releaseParams)
  
  lambdaABP<-(ABP$fec*ABP$fecC*ABP$count_n1F + ABP$fec*ABP$fecC*ABP$count_nadF)*ABP$phij
  lambdaADY<-(ADY$fec*ADY$fecC*ADY$count_n1F + ADY$fec*ADY$fecC*ADY$count_nadF)*ADY$phij
  lambdaIND<-(IND$fec*IND$fecC*IND$count_n1F + IND$fec*IND$fecC*IND$count_nadF)*IND$phij
  
  COUNT_N1M_premove<-rpois(nsims, lambdaABP)+rpois(nsims, lambdaADY)+rpois(nsims, lambdaIND)
  COUNT_N1F_premove<-rpois(nsims, lambdaABP)+rpois(nsims, lambdaADY)+rpois(nsims, lambdaIND)
  
  out<-list(count_n1F=ABP$count_n1F+ADY$count_n1F+IND$count_n1F, 
            count_n1M=ABP$count_n1M+ADY$count_n1M+IND$count_n1M, 
            count_nadF=ABP$count_nadF+ADY$count_nadF+IND$count_nadF, 
            count_nadM=ABP$count_nadM+ADY$count_nadM+IND$count_nadM,
            fec=siteParams$fec, phiad=siteParams$phiad, phij=siteParams$phij, 
            counter=ABP$counter+ADY$counter+IND$counter, 
            COUNT_N1M_premove=COUNT_N1M_premove,
            COUNT_N1F_premove=COUNT_N1F_premove)
  return(out)
}
ABP_onlyRY_to_t2<-function(rel_site,ADmales,ADfemales, 
                           FYmales, FYfemales,
                           alternative, nsims, 
                           phiadR, phijR, fecR){
  #elicitation parameters a site
  siteParams<-list(phiad=phiadR, phij=phijR, fec=fecR)
  #siteParams<-elicitedparamsSite(rel_site=rel_site, nsims=nsims)
  relParams<-elicitedparamsRelease(alternative=alternative, nsims=nsims)
  phiad<-siteParams$phiad
  phij<-siteParams$phij
  
  fec<-siteParams$fec
  #elicitation parameters, for each alternative
  
  dispersalA<-relParams$dispersalA
  dispersalC1<-relParams$dispersalC1
  dispersalC2<-relParams$dispersalC2
  adsuvA<-relParams$adsuvA
  adsuvB<-relParams$adsuvB
  fecA<-relParams$fecA
  fecC<-relParams$fecC
  
  count_n1F<-count_n1M<-count_nadF<-count_nadM<-numeric(length(nsims))#counter<-
  for(s in 1:nsims){
    #Release year adult array:
    #1: Adults
    #2: NA
    #3: did the adults survive the first month
    #4: second month
    #5: number of chicks produced
    #6: did they leave the release site prior to the end of the breeding season
    #7: are they dead?
    
    #young produced in release year:
    #1: young
    #2: NA
    #3: did the young survive the first month
    #4: second month
    #5: NA
    #6: did they leave the release site prior to the end of the breeding season
    #7: are they dead?
    
    maxind<-ADmales*ADfemales+FYmales+FYfemales+50
    
    Find<-array(dim=c(7,2,maxind))
    Mind<-array(dim=c(7,2,maxind))
    #states, ages= c(adults, young),ind
    
    #add in description
    Find[1,1,1:ADfemales]<-1
    Mind[1,1,1:ADmales]<-1
    if(FYmales>0){
      Mind[1,1,(ADmales+1):(ADmales+FYmales)]<-1
    }
    if(FYfemales>0){
      Find[1,1,(ADfemales+1):(ADfemales+FYfemales)]<-1
    }
    
    
    inpop<-array(dim=c(2,2))#females/males, adults/young
    inpop[1,1]<-ADfemales+FYfemales
    inpop[2,1]<-ADmales+FYmales
    
    #randomly draw whether they may leave or reproduce again first
    br<-sample(2:3,1,replace=T)
    for(i in 1:inpop[1,1]){
      #did they survive the 1st month?
      Find[3,1,i]<-rbinom(1,1,phiad[s]*adsuvA[s])
      #did they survive the 2nd month?
      Find[4,1,i]<-ifelse(Find[3,1,i]==1, rbinom(1, Find[3,1,i], phiad[s]*adsuvB[s]), NA)
      #did they survive the 1st month?
      Mind[3,1,i]<-rbinom(1,1,phiad[s]*adsuvA[s])
      #did they survive the 2nd month?
      Mind[4,1,i]<-ifelse(Mind[3,1,i]==1, rbinom(1, Mind[3,1,i], phiad[s]*adsuvB[s]), NA)
      #are they dead at during initial year?
      Find[7,1,i]<-ifelse(Find[4,1,i]==0 | Find[3,1,i]==0, 1, NA)
      Mind[7,1,i]<-ifelse(Mind[4,1,i]==0 | Mind[3,1,i]==0, 1, NA)
      
      if(br==2){
        #do they reproduce?
        Find[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecA[s]), NA)
        Mind[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecA[s]), NA)
        #do they disperse prior to end of breeding season?
        if(Find[3,1,i]==0 | Find[4,1,i]==0){
          Find[6,1,i]<-NA
        } else if (Find[4,1,i]==1){
          Find[6,1,i]<-rbinom(1,Find[4,1,i], 1-dispersalA[s])
        }
        if(Mind[3,1,i]==0 | Mind[4,1,i]==0){
          Mind[6,1,i]<-NA
        } else if (Mind[4,1,i]==1){
          Mind[6,1,i]<-rbinom(1,Mind[4,1,i], 1-dispersalA[s])
        }
      }
      if(br==3){
        #do they disperse prior to end of breeding season?
        if(Find[3,1,i]==0 | Find[4,1,i]==0){
          Find[6,1,i]<-NA
        } else if (Find[4,1,i]==1){
          Find[6,1,i]<-rbinom(1,Find[4,1,i], 1-dispersalA[s])
        }
        if(Mind[3,1,i]==0 | Mind[4,1,i]==0){
          Mind[6,1,i]<-NA
        } else if (Mind[4,1,i]==1){
          Mind[6,1,i]<-rbinom(1,Mind[4,1,i], 1-dispersalA[s])
        }
        #do they reproduce?
        Find[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecA[s]), NA)
        Mind[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecA[s]), NA)
      }
    }
    
    inpopsub<-array(dim=c(2,2)) #females/males, breeding attempt at release site
    
    inpopsub[1,1]<-sum(Find[5,1,1:inpop[1,1]], na.rm=T)
    inpopsub[2,1]<-sum(Mind[5,1,1:inpop[1,1]], na.rm=T)
    
    Find[1,2,1:inpopsub[1,1]]<-ifelse(inpopsub[1,1]>0, rep(1,inpopsub[1,1]), NA)
    Mind[1,2,1:inpopsub[2,1]]<-ifelse(inpopsub[2,1]>0, rep(1,inpopsub[2,1]), NA)
    
    if(inpopsub[1,1]>0){
      for(i in 1:inpopsub[1,1]){
        #do they survive their first month?
        Find[3,2,i]<-rbinom(1,1,phij[s])
        #do they survive their second month?
        Find[4,2,i]<-Find[3,2,i]#ifelse(Find[3,2,i]==1, rbinom(1,Find[3,2,i], phij[s]*juv_suvB[s]), NA)
        #are they dead?
        Find[7,2,i]<-ifelse(Find[3,2,i]==0 | Find[4,2,i]==0, 1, NA)
        #do they leave the release site prior to the end of the breeding season?
        # if(Find[3,2,i]==0 | Find[4,2,i]==0){
        #   Find[6,2,i]<-NA
        # }else if (Find[4,2,i]==1){
        #   Find[6,2,i]<-rbinom(1, Find[4,2,i],rbeta(1,1,1))
        # }
      }
    }
    
    
    if(inpopsub[2,1]>0){
      for(i in 1:inpopsub[2,1]){
        #do they survive their first month?
        Mind[3,2,i]<-rbinom(1,1,phij[s])
        #do they survive their second month?
        Mind[4,2,i]<-Mind[3,2,i]#ifelse(Mind[3,2,i]==1, rbinom(1,Mind[3,2,i], rbeta(1,1,1)), NA)
        #are they dead?
        Mind[7,2,i]<-ifelse(Mind[3,2,i]==0 | Mind[4,2,i]==0, 1, NA)
        #do they leave the release site prior to the end of the breeding season?
        # if(Mind[3,2,i]==0 | Mind[4,2,i]==0){
        #   Mind[6,2,i]<-NA
        # }else if (Mind[4,2,i]==1){
        #   Mind[6,2,i]<-rbinom(1, Mind[4,2,i],rbeta(1,1,1))
        # }
      }
    }
    
    
    inpop[1,2]<-inpop[1,1]+sum(inpopsub[1,], na.rm=T)
    inpop[2,2]<-inpop[2,1]+sum(Mind[1,2,], na.rm=T)
    #end of t=1
    #Find[,1,(inpop[1,1]+1):inpop[1,2]]<-Find[,2,1:sum(inpopsub[1,], na.rm=T)]
    #Mind[,1,(inpop[2,1]+1):inpop[2,2]]<-Mind[,2,1:sum(inpopsub[2,], na.rm=T)]
    
    #Second year array combines adults and young from RY in the next year:
    #1 return as adults
    #if they returned and are not dead
    #2 number of chicks produced
    #3 young of the year
    #4 are they dead
    # Find2<-array(dim=c(4,maxind))
    # Mind2<-array(dim=c(4,maxind))
    #first year and adult arrays
    #1 is alive, where 0 is did not return
    #2 is dead
    
    #this is for the year after the release year
    Fad<-array(dim=c(2, maxind)) 
    Mad<-array(dim=c(2, maxind))
    F1y<-array(dim=c(2, maxind))
    M1y<-array(dim=c(2, maxind))
    tempind<-array(dim=c(2,2, maxind)) #females/males, adults/first years
    
    for(i in 1:inpop[1,1]){
      tempind[1,1,i]<-which(Find[c(4,7),1,i]==1)
      if(tempind[1,1,i]==1){
        tempsurv<-rbinom(1, 1, phiad[s])
        if(Find[6,1,i]==1){ #if they stayed, do they come back?
          Fad[1,i]<-rbinom(1,tempsurv,dispersalC2[s])
        }else if (Find[6,1,i]==0){ #if they left, do they come back?
          Fad[1,i]<-rbinom(1,tempsurv,dispersalC1[s])
        }
      }else if(tempind[1,1,i]==2){ #if they are dead, stay dead
        Fad[2,i]<-1
        Fad[1,i]<-NA
      }
    }
    
    for(i in 1:inpop[2,1]){
      tempind[2,1,i]<-which(Mind[c(4,7), 1, i]==1)
      if(tempind[2,1,i]==1){
        tempsurv<-rbinom(1,1,phiad[s])
        if(Mind[6,1,i]==1){
          Mad[1,i]<-rbinom(1,tempsurv, dispersalC2[s])
        }else if (Mind[6,1,i]==0){
          Mad[1,i]<-rbinom(1, tempsurv, dispersalC1[s])
        }
      }else if (tempind[2,1,i]==2){
        Mad[2,i]<-1
        Mad[1,i]<-NA
      }
    }
    
    #first years
    if(inpopsub[1,1]>0){
      for(i in 1:inpopsub[1,1]){
        tempind[1,2,i]<-which(Find[c(4,7),2,i]==1)
        if(tempind[1,2,i]==1){
          F1y[1,i]<-rbinom(1,1,phiad[s])
        }else if(tempind[1,2,i]==2){
          F1y[2,i]<-1
          F1y[1,i]<-0
        }
      }
    }
    
    if(inpopsub[2,1]>0){
      for(i in 1:inpopsub[2,1]){
        tempind[2,2,i]<-which(Mind[c(4,7),2,i]==1)
        if(tempind[2,2,i]==1){
          M1y[1,i]<-rbinom(1,1,phiad[s])
        }else if(tempind[2,2,i]==2){
          M1y[2,i]<-1
          M1y[1,i]<-0
        }
      }
    }
    count_n1F[s]<-sum(F1y[1,], na.rm=T)
    count_n1M[s]<-sum(M1y[1,], na.rm=T)
    count_nadF[s]<-sum(Fad[1,], na.rm=T)
    count_nadM[s]<-sum(Mad[1,], na.rm=T)
    #counter[s]<-ADmales[s]+ADfemales[s]+FYmales[s]+FYfemales[s]
  }
  counter<-ADmales+ADfemales+FYfemales+FYmales
  lambda<-(fec*fecC*count_n1F + fec*fecC*count_nadF)*phij
  
  COUNT_N1M_premove<-rpois(nsims, lambda)
  COUNT_N1F_premove<-rpois(nsims, lambda)
  
  out<-list(count_n1F=count_n1F, count_n1M=count_n1M,
            count_nadF=count_nadF,count_nadM=count_nadM, 
            fecC=fecC, fec=fec, phiad=phiad, phij=phij, 
            counter=counter, COUNT_N1M_premove=COUNT_N1M_premove, 
            COUNT_N1F_premove=COUNT_N1F_premove)
}
ADY_onlyRY_to_t2<-function(rel_site,ADmales,ADfemales,
                           alternative, nsims, fec_source,
                           phiadR, phijR, fecR){
  siteParams<-list(phiad=phiadR, phij=phijR, fec=fecR)
  #siteParams<-elicitedparamsSite(rel_site=rel_site, nsims=nsims)
  relParams<-elicitedparamsRelease(alternative=alternative, nsims=nsims)
  #elicitation parameters a site
  phiad<-siteParams$phiad
  phij<-siteParams$phij
  fec<-siteParams$fec
  
  dispersalA<-relParams$dispersalA
  dispersalB<-relParams$dispersalB
  dispersalC1<-relParams$dispersalC1
  dispersalC2<-relParams$dispersalC2
  dispersalD<-relParams$dispersalD
  adsuvA<-relParams$adsuvA
  adsuvB<-relParams$adsuvB
  juv_suvA<-relParams$juv_suvA
  juv_suvB<-relParams$juv_suvB
  fecB<-relParams$fecB
  fecC<-relParams$fecC
  
  
  #Release year adult array:
  #1: Adults
  #2: number of chicks produced
  #3: did the adults survive the first month
  #4: second month
  #5: did they reproduce again, number of chicks
  #6: did they leave the release site prior to the end of the breeding season
  #7: are they dead?
  
  #release year young array:
  #1: young
  #2: NA
  #3: did the young survive the first month
  #4: second month
  #5: NA
  #6: did they leave the release site prior to the end of the breeding season
  #7: are they dead?
  #outs<-matrix(nrow=nsims, ncol=4)
  count_n1F<-count_n1M<-count_nadF<-count_nadM<-numeric(length(nsims))#counter<-
  for(s in 1:nsims){
    if(ADmales==0 && ADfemales==0){
      count_n1F<-0
      count_n1M<-0
      count_nadF<-0
      count_nadM<-0
      #outs<-matrix(nrow=nsims, ncol=4)
      #outs[s,]<-c(count_n1F, count_n1M, count_nadF, count_nadM)
      
      #add in counter of number adults released, including nestlings
      #that became adults, whether they stayed at the site or not
      #would be after they survived from t to t+1, doesnt matter if they stayed
      #wouldnt include the young produced at the site
      #so could be something like:
      counter<-0
    } else {
      maxind<-ADmales*ADfemales+50
      
      Find<-array(dim=c(7,2,maxind))
      Mind<-array(dim=c(7,2,maxind))
      #states, ages= c(adults, young),ind
      
      
      Find[1,1,1:ADfemales]<-1
      Mind[1,1,1:ADmales]<-1
      
      inpop<-array(dim=c(2,2))#females/males, adults/young
      inpop[1,1]<-ADfemales
      inpop[2,1]<-ADmales
      
      
      #randomly draw whether they may leave or reproduce again first
      br<-sample(2:3,1,replace=T)
      
      for(i in 1:inpop[1,1]){
        Find[2,1,i]<-rpois(1,fec_source[s])#fec[s,source_site[s]])
        Mind[2,1,i]<-rpois(1,fec_source[s])#fec[s,source_site[s]])
        #make sure each pair has at least one dep young
        if(Mind[2,1,i]==1 & Find[2,1,i]==0){
          if(rbinom(1,1,0.5)==1){
            Mind[2,1,i]<-1
          }else{
            Find[2,1,i]<-1
          }
        }
        #did they survive the 1st month?
        Find[3,1,i]<-rbinom(1,1,phiad[s]*adsuvA[s])
        #did they survive the 2nd month?
        Find[4,1,i]<-ifelse(Find[3,1,i]==1, rbinom(1, Find[3,1,i], phiad[s]*adsuvB[s]), NA)
        #did they survive the 1st month?
        Mind[3,1,i]<-rbinom(1,1,phiad[s]*adsuvA[s])
        #did they survive the 2nd month?
        Mind[4,1,i]<-ifelse(Mind[3,1,i]==1, rbinom(1, Mind[3,1,i], phiad[s]*adsuvB[s]), NA)
        #are they dead at during initial year?
        Find[7,1,i]<-ifelse(Find[4,1,i]==0 | Find[3,1,i]==0, 1, NA)
        Mind[7,1,i]<-ifelse(Mind[4,1,i]==0 | Mind[3,1,i]==0, 1, NA)
        
        if(br==2){
          #do they reproduce again?
          Find[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecB[s]), NA)
          Mind[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecB[s]), NA)
          #do they disperse prior to end of breeding season?
          if(Find[3,1,i]==0 | Find[4,1,i]==0){
            Find[6,1,i]<-NA
          } else if (Find[4,1,i]==1){
            Find[6,1,i]<-rbinom(1,Find[4,1,i], 1-dispersalA[s])
          }
          if(Mind[3,1,i]==0 | Mind[4,1,i]==0){
            Mind[6,1,i]<-NA
          } else if (Mind[4,1,i]==1){
            Mind[6,1,i]<-rbinom(1,Mind[4,1,i], 1-dispersalA[s])
          }
        }
        if(br==3){
          #do they disperse prior to end of breeding season?
          if(Find[3,1,i]==0 | Find[4,1,i]==0){
            Find[6,1,i]<-NA
          } else if (Find[4,1,i]==1){
            Find[6,1,i]<-rbinom(1,Find[4,1,i], 1-dispersalA[s])
          }
          if(Mind[3,1,i]==0 | Mind[4,1,i]==0){
            Mind[6,1,i]<-NA
          } else if (Mind[4,1,i]==1){
            Mind[6,1,i]<-rbinom(1,Mind[4,1,i], 1-dispersalA[s])
          }
          #do they reproduce again?
          Find[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecB[s]), NA)
          Mind[5,1,i]<-ifelse((Find[4,1,i] + Mind[4,1,i])==2, rpois(1,fec[s]*fecB[s]), NA)
        }
      }
      
      inpopsub<-array(dim=c(2,2)) #females/males, release young/second breeding attempt at release site
      
      inpopsub[1,1]<-sum(Find[2,1,1:inpop[1,1]], na.rm=T)
      inpopsub[1,2]<-sum(Find[5,1,1:inpop[1,1]], na.rm=T)
      inpopsub[2,1]<-sum(Mind[2,1,1:inpop[1,1]], na.rm=T)
      inpopsub[2,2]<-sum(Mind[5,1,1:inpop[1,1]], na.rm=T)
      
      Find[1,2,1:inpopsub[1,1]]<-ifelse(inpopsub[1,1]>0, rep(1,inpopsub[1,1]), NA)
      Mind[1,2,1:inpopsub[2,1]]<-ifelse(inpopsub[2,1]>0, rep(1,inpopsub[2,1]), NA)
      Find[1,2,(inpopsub[1,1]+1):(inpopsub[1,1]+inpopsub[1,2])]<-ifelse(inpopsub[1,2]>0, rep(1,inpopsub[1,2]), NA)
      Mind[1,2,(inpopsub[2,1]+1):(inpopsub[2,1]+inpopsub[2,2])]<-ifelse(inpopsub[2,2]>0, rep(1,inpopsub[2,2]), NA)
      
      if(inpopsub[1,1]>0){
        for(i in 1:inpopsub[1,1]){
          #do they survive their first month?
          Find[3,2,i]<-rbinom(1,1,phij[s]*juv_suvA[s])
          #do they survive their second month?
          Find[4,2,i]<-ifelse(Find[3,2,i]==1, rbinom(1,Find[3,2,i], phij[s]*juv_suvB[s]), NA)
          #are they dead?
          Find[7,2,i]<-ifelse(Find[3,2,i]==0 | Find[4,2,i]==0, 1, NA)
          #do they leave the release site prior to the end of the breeding season?
          if(Find[3,2,i]==0 | Find[4,2,i]==0){
            Find[6,2,i]<-NA
          }else if (Find[4,2,i]==1){
            Find[6,2,i]<-rbinom(1, Find[4,2,i],1-dispersalB[s])
          }
        }
      }
      #split up because rates are different if you are born there
      if(inpopsub[1,2]>0){
        for(i in (inpopsub[1,1]+1):(inpopsub[1,1]+inpopsub[1,2])){
          #do they survive their first month?
          Find[3,2,i]<-rbinom(1,1,phij[s])
          #do they survive their second month? 
          #TODO: I think they just survive as juveniles - no PR effects?
          Find[4,2,i]<-Find[3,2,i]#ifelse(Find[3,2,i]==1, rbinom(1,Find[3,2,i], phij*juv_suvB), NA)
          #are they dead?
          Find[7,2,i]<-ifelse(Find[3,2,i]==0 | Find[4,2,i]==0, 1, NA)
          #do they leave the release site prior to the end of the breeding season?
          if(Find[3,2,i]==0 | Find[4,2,i]==0){
            Find[6,2,i]<-NA
          }else if (Find[4,2,i]==1){
            Find[6,2,i]<-rbinom(1, Find[4,2,i],1-dispersalB[s])
          }
        }
      }
      
      if(inpopsub[2,1]>0){
        for(i in 1:inpopsub[2,1]){
          #do they survive their first month?
          Mind[3,2,i]<-rbinom(1,1,phij[s]*juv_suvA[s])
          #do they survive their second month?
          Mind[4,2,i]<-ifelse(Mind[3,2,i]==1, rbinom(1,Mind[3,2,i], phij[s]*juv_suvB[s]), NA)
          #are they dead?
          Mind[7,2,i]<-ifelse(Mind[3,2,i]==0 | Mind[4,2,i]==0, 1, NA)
          #do they leave the release site prior to the end of the breeding season?
          if(Mind[3,2,i]==0 | Mind[4,2,i]==0){
            Mind[6,2,i]<-NA
          }else if (Mind[4,2,i]==1){
            Mind[6,2,i]<-rbinom(1, Mind[4,2,i],1-dispersalB[s])
          }
        }
      }
      if(inpopsub[2,2]>0){
        for(i in (inpopsub[2,1]+1):(inpopsub[2,1]+inpopsub[2,2])){
          #do they survive their first month?
          Mind[3,2,i]<-rbinom(1,1,phij[s])
          #do they survive their second month?
          Mind[4,2,i]<-Mind[3,2,i]#ifelse(Mind[3,2,i]==1, rbinom(1,Mind[3,2,i], phij*juv_suvB), NA)
          #are they dead?
          Mind[7,2,i]<-ifelse(Mind[3,2,i]==0 | Mind[4,2,i]==0, 1, NA)
          #do they leave the release site prior to the end of the breeding season?
          if(Mind[3,2,i]==0 | Mind[4,2,i]==0){
            Mind[6,2,i]<-NA
          }else if (Mind[4,2,i]==1){
            Mind[6,2,i]<-rbinom(1, Mind[4,2,i],1-dispersalB[s])
          }
        }
      }
      
      #end of year 1, release year
      #need an array of adults that returned and 1st years that returned
      
      
      
      inpop[1,2]<-inpop[1,1]+sum(inpopsub[1,], na.rm=T)
      inpop[2,2]<-inpop[2,1]+sum(Mind[1,2,], na.rm=T)
      
      #Find[,1,(inpop[1,1]+1):inpop[1,2]]<-Find[,2,1:sum(inpopsub[1,], na.rm=T)]
      #Mind[,1,(inpop[2,1]+1):inpop[2,2]]<-Mind[,2,1:sum(inpopsub[2,], na.rm=T)]
      
      
      #Change this to arrays for 1st years and one for adults
      Fad<-array(dim=c(2, maxind))
      Mad<-array(dim=c(2, maxind))
      F1y<-array(dim=c(2, maxind))
      M1y<-array(dim=c(2, maxind))
      #Second year array combines adults and young from RY in the next year:
      #1 return as adults
      #2 return as first years
      #if they returned and are not dead
      # #3 are they dead
      # Find2<-array(dim=c(3,maxind))
      # Mind2<-array(dim=c(3,maxind))
      tempind<-array(dim=c(2,2,maxind)) #females/males, adults/1st years
      
      #in order to comeback from last year, they need to survive and 
      #return
      #phiad*dispersalC or phiad*DispersalD (for 1st years)
      
      for(i in 1:inpop[1,1]){
        tempind[1,1,i]<-which(Find[c(4,7),1,i]==1)
        if(tempind[1,1,i]==1){
          #did they survive?
          tempsurv<-rbinom(1,1,phiad[s])
          if(Find[6,1,i]==1){ 
            #if they stayed, do they come back?
            Fad[1,i]<-rbinom(1,tempsurv,dispersalC2[s])
          }else if (Find[6,1,i]==0){ #if they left, do they come back?
            Fad[1,i]<-rbinom(1,tempsurv,dispersalC1[s]) #TODO: change these
          }
        }else if(tempind[1,1,i]==2){ #if they are dead, stay dead
          Fad[2,i]<-1
          Fad[1,i]<-NA
        }
      }
      
      for(i in 1:inpop[2,1]){
        tempind[2,1,i]<-which(Mind[c(4,7),1,i]==1)
        if(tempind[2,1,i]==1){
          tempsurv<-rbinom(1,1,phiad[s])
          if(Mind[6,1,i]==1){ #if they stayed, do they come back?
            Mad[1,i]<-rbinom(1,tempsurv,dispersalC2[s])
          }else if (Mind[6,1,i]==0){ #if they left, do they come back?
            Mad[1,i]<-rbinom(1,tempsurv,dispersalC1[s]) #TODO: change this
          }
        }else if(tempind[2,1,i]==2){ #if they are dead, stay dead
          Mad[2,i]<-1
          Mad[1,i]<-NA
        }
      }
      FYcounter<-matrix(nrow=2, ncol=maxind) #females/males in row
      #first-years
      if(inpopsub[1,1]>0){
        for(i in 1:inpopsub[1,1]){
          tempind[1,2,i]<-which(Find[c(4,7),2,i]==1)
          if(tempind[1,2,i]==1){
            #did they survive?
            tempsurv<-rbinom(1,1,phiad[s])
            FYcounter[1,i]<-tempsurv
            if(Find[6,2,i]==1){ 
              #if they stayed, do they come back?
              F1y[1,i]<-rbinom(1,tempsurv,dispersalD[s])
            }else if (Find[6,2,i]==0){ #if they left, do they come back?
              F1y[1,i]<-rbinom(1,tempsurv,dispersalD[s]) #TODO: change these
            }
          }else if(tempind[1,2,i]==2){ #if they are dead, stay dead
            F1y[2,i]<-1
            F1y[1,i]<-NA
          }
        }
      }
      if(inpopsub[2,1]>0){
        for(i in 1:inpopsub[2,1]){
          tempind[2,2,i]<-which(Mind[c(4,7),2,i]==1)
          if(tempind[2,2,i]==1){
            #did they survive?
            tempsurv<-rbinom(1,1,phiad[s])
            FYcounter[2,i]<-tempsurv
            if(Mind[6,2,i]==1){ 
              #if they stayed, do they come back?
              M1y[1,i]<-rbinom(1,tempsurv,dispersalD[s])
            }else if (Mind[6,2,i]==0){ #if they left, do they come back?
              M1y[1,i]<-rbinom(1,tempsurv,dispersalD[s]) #TODO: change these
            }
          }else if(tempind[2,2,i]==2){ #if they are dead, stay dead
            M1y[2,i]<-1
            M1y[1,i]<-NA
          }
        }
      }
      #first years that were born at the site
      if(inpopsub[1,2]>0){
        for(i in (inpopsub[1,1]+1):(inpopsub[1,1]+inpopsub[1,2])){
          tempind[1,2,i]<-which(Find[c(4,7),2,i]==1)
          if(tempind[1,2,i]==1){
            #did they survive?
            tempsurv<-rbinom(1,1,phiad[s])
            if(Find[6,2,i]==1){ 
              #if they stayed, do they come back?
              F1y[1,i]<-rbinom(1,1,phiad[s])
              #F1y[1,i]<-rbinom(1,tempsurv,dispersalD)
            }else if (Find[6,2,i]==0){ #if they left, do they come back?
              F1y[1,i]<-rbinom(1,1,phiad[s])
              #F1y[1,i]<-rbinom(1,tempsurv,dispersalD) #TODO: change these
            }
          }else if(tempind[1,2,i]==2){ #if they are dead, stay dead
            F1y[2,i]<-1
            F1y[1,i]<-NA
          }
        }
      }
      #first years that were born at the site
      if(inpopsub[2,2]>0){
        for(i in (inpopsub[2,1]+1):(inpopsub[2,1]+inpopsub[2,2])){
          tempind[2,2,i]<-which(Mind[c(4,7),2,i]==1)
          if(tempind[2,2,i]==1){
            #did they survive?
            tempsurv<-rbinom(1,1,phiad[s])
            if(Mind[6,2,i]==1){ 
              #if they stayed, do they come back?
              M1y[1,i]<-rbinom(1,1,phiad[s])
              #F1y[1,i]<-rbinom(1,tempsurv,dispersalD)
            }else if (Mind[6,2,i]==0){ #if they left, do they come back?
              M1y[1,i]<-rbinom(1,1,phiad[s])
              #F1y[1,i]<-rbinom(1,tempsurv,dispersalD) #TODO: change these
            }
          }else if(tempind[2,2,i]==2){ #if they are dead, stay dead
            M1y[2,i]<-1
            M1y[1,i]<-NA
          }
        }
      }
      count_n1F[s]<-sum(F1y[1,], na.rm=T)
      count_n1M[s]<-sum(M1y[1,], na.rm=T)
      count_nadF[s]<-sum(Fad[1,], na.rm=T)
      count_nadM[s]<-sum(Mad[1,], na.rm=T)
      #outs<-matrix(nrow=nsims, ncol=4)
      #outs[s,]<-c(count_n1F, count_n1M, count_nadF, count_nadM)
      
      #add in counter of number adults released, including nestlings
      #that became adults, whether they stayed at the site or not
      #would be after they survived from t to t+1, doesnt matter if they stayed
      #wouldnt include the young produced at the site
      #so could be something like:
      #counter[s]<-ADmales[s]+ADfemales[s]#+sum(FYcounter[1,], na.rm=T)+sum(FYcounter[2,], na.rm=T)
      
    }
  }
  lambda<-(fec*fecC*count_n1F + fec*fecC*count_nadF)*phij
  counter<-ADmales+ADfemales
  COUNT_N1M_premove<-rpois(nsims, lambda)
  COUNT_N1F_premove<-rpois(nsims, lambda)
  
  out<-list(count_n1F=count_n1F, count_n1M=count_n1M,
            count_nadF=count_nadF,count_nadM=count_nadM, 
            fecC=fecC, fec=fec, phiad=phiad, phij=phij, 
            counter=counter, COUNT_N1M_premove=COUNT_N1M_premove, 
            COUNT_N1F_premove=COUNT_N1F_premove)
}
IND_onlyRY_to_t2<-function(rel_site,Indmales,Indfemales, 
                                         alternative, nsims,
                           phiadR, phijR, fecR){
  siteParams<-list(phiad=phiadR, phij=phijR, fec=fecR)
  #siteParams<-elicitedparamsSite(rel_site=rel_site, nsims=nsims)
  relParams<-elicitedparamsRelease(alternative=alternative, nsims=nsims)
  #elicitation parameters a site
  phiad<-siteParams$phiad
  phij<-siteParams$phij
  fec<-siteParams$fec
  #elicitation parameters, for each alternative
  dispersalB<-relParams$dispersalB
  dispersalD<-relParams$dispersalD
  juv_suvA<-relParams$juv_suvA
  juv_suvB<-relParams$juv_suvB
  fecB<-relParams$fecB
  fecC<-relParams$fecC
  
  
  #Release year young array - Find, Mind:
  #1: independent young
  #2: NA
  #3: did the young survive the first month
  #4: second month
  #5: NA
  #6: did they leave the release site prior to the end of the breeding season
  #7: are they dead?
  count_n1F<-count_n1M<-count_nadF<-count_nadM<-numeric(length(nsims))#counter<-
  #1:7 in array above: ind yound release, first month survival, second month survival
  # did they stay at the release site, did they die, did they survive to adults
  for(s in 1:nsims){
    maxind<-Indmales+Indfemales+10
    
    Find<-array(dim=c(7,maxind))
    Mind<-array(dim=c(7,maxind))
    #states, ind
    
    Find[1,1:Indfemales]<-1
    Mind[1,1:Indmales]<-1
    
    inpop<-array(dim=c(2,2))#females/males
    inpop[1,1]<-Indfemales
    inpop[2,1]<-Indmales
    
    if(inpop[1,1]>0){
      for(i in 1:inpop[1,1]){
        #did they survive the 1st month?
        Find[3,i]<-rbinom(1,1,phij[s]*juv_suvA[s])
        #did they survive the 2nd month?
        Find[4,i]<-ifelse(Find[3,i]==1, rbinom(1, Find[3,i], phij[s]*juv_suvB[s]), NA)
        #are they dead at during initial year?
        Find[7,i]<-ifelse(Find[4,i]==0 | Find[3,i]==0, 1, NA)
        #do they disperse prior to end of breeding season?
        if(Find[3,i]==0 | Find[4,i]==0){
          Find[6,i]<-NA
        } else if (Find[4,i]==1){
          Find[6,i]<-rbinom(1,Find[4,i], 1-dispersalB[s])
        }
      }
    }
    if(inpop[2,1]>0){
      for(i in 1:inpop[2,1]){
        #did they survive the 1st month?
        Mind[3,i]<-rbinom(1,1,phij[s]*juv_suvA[s])
        #did they survive the 2nd month?
        Mind[4,i]<-ifelse(Mind[3,i]==1, rbinom(1, Mind[3,i], phij[s]*juv_suvB[s]), NA)
        #are they dead at during initial year?
        Mind[7,i]<-ifelse(Mind[4,i]==0 | Mind[3,i]==0, 1, NA)
        #do they disperse prior to end of breeding season?
        if(Mind[3,i]==0 | Mind[4,i]==0){
          Mind[6,i]<-NA
        } else if (Mind[4,i]==1){
          Mind[6,i]<-rbinom(1,Mind[4,i], 1-dispersalB[s])
        }
      }
    }
    
    
    #end year 1
    F1y<-array(dim=c(2, maxind))
    M1y<-array(dim=c(2,maxind))
    FYcounter<-matrix(nrow=2, ncol=maxind) #females/males
    tempind<-array(dim=c(2, maxind)) #females/males
    if(inpop[1,1]>0){
      for(i in 1:inpop[1,1]){
        tempind[1,i]<-which(Find[c(4,7),i]==1)
        if(tempind[1,i]==1){
          tempsurv<-rbinom(1,1,phiad[s])
          FYcounter[1,i]<-tempsurv
          if(Find[6,i]==1){
            F1y[1,i]<-rbinom(1, tempsurv, dispersalD[s])
          }else if(Find[6,i]==0){
            F1y[1,i]<-rbinom(1,tempsurv, dispersalD[s])
          }
        }else if (tempind[1,i]==2){
          F1y[2,i]<-1
          F1y[1,i]<-NA
        }
      }
    }
    if(inpop[2,1]>0){
      for(i in 1:inpop[2,1]){
        tempind[2,i]<-which(Mind[c(4,7),i]==1)
        if(tempind[2,i]==1){
          tempsurv<-rbinom(1,1,phiad[s])
          FYcounter[2,i]<-tempsurv
          if(Mind[6,i]==1){
            M1y[1,i]<-rbinom(1, tempsurv, dispersalD[s])
          }else if(Mind[6,i]==0){
            M1y[1,i]<-rbinom(1,tempsurv, dispersalD[s])
          }
        }else if (tempind[2,i]==2){
          M1y[2,i]<-1
          M1y[1,i]<-NA
        }
      }
    }
    
    
    count_n1F[s]<-sum(F1y[1,], na.rm=T)
    count_n1M[s]<-sum(M1y[1,], na.rm=T)
    #counter[s]<-Indmales[s]+Indfemales[s]#sum(FYcounter[1,], na.rm=T)+sum(FYcounter[2,], na.rm=T)
  }
  counter<-Indmales+Indfemales
  lambda<-(fec*fecC*count_n1F + fec*fecC*count_nadF)*phij
  
  COUNT_N1M_premove<-rpois(nsims, lambda)
  COUNT_N1F_premove<-rpois(nsims, lambda)
  
  out<-list(count_n1F=count_n1F, count_n1M=count_n1M,
            count_nadF=count_nadF,count_nadM=count_nadM, 
            fecC=fecC, fec=fec, phiad=phiad, phij=phij, 
            counter=counter, COUNT_N1M_premove=COUNT_N1M_premove, 
            COUNT_N1F_premove=COUNT_N1F_premove)
}

# test1<-ABP_onlyRY_to_t2(rel_site="Mima Mounds", alternative="Alternative 4",
#                         ADmales=rep(7,15000), ADfemales=rep(7,15000),
#                        FYfemales=rep(0,15000), FYmales=rep(0,15000),
#                         nsims=15000)
# test11<-ADY_onlyRY_to_t2(rel_site="Mima Mounds", alternative="Alternative 1",
#                          ADmales=rep(7,15000), ADfemales=rep(7,15000),
#                          fec_source=fec_source, nsims=15000)
# # 
# test111<-IND_onlyRY_to_t2(rel_site="Mima Mounds", alternative="Alternative 8",
#                           Indfemales=rep(10,15000), Indmales=rep(10,15000),
#                           nsims=15000)
# 
# test2<-ABPandADY_comboRY_to_t2(rel_site="Mima Mounds", alternativeABP="Alternative 4", 
#                                alternativeADY="Alternative 1", 
#                                ABPmales=rep(7,15000), ABPfemales=rep(7,15000), 
#                               ABPFYfemales=rep(0,15000), ABPFYmales=rep(0,15000),
#                                ADYfemales=rep(7,15000), ADYmales=rep(7,15000), 
#                               nsims=15000, fec_source=fec_source)
# test3<-ABPandIND_comboRY_to_t2(rel_site="Mima Mounds", alternativeABP="Alternative 4", 
#                                alternativeIND="Alternative 8", ABPmales=rep(7,15000), 
#                                ABPfemales=rep(7,15000), 
#                                ABPFYfemales=rep(0,15000), ABPFYmales=rep(0,15000),
#                                Indfemales=rep(10,15000), Indmales=rep(10,15000), nsims=15000)
# test4<-ADYandIND_comboRY_to_t2(rel_site="Mima Mounds",
#                                alternativeADY="Alternative 1", alternativeIND="Alternative 8",
#                                ADYfemales=rep(7,15000), ADYmales=rep(7,15000), 
#                                nsims=15000, fec_source=fec_source,
#                                Indfemales=rep(10,15000), Indmales=rep(10,15000))
# test5<-ABPandADYandIND_comboRY_to_t2(rel_site="Mima Mounds", alternativeABP="Alternative 4",
#                                      alternativeADY="Alternative 1", alternativeIND="Alternative 8",
#                                      fec_source=fec_source,
#                                      ABPmales=rep(3,15000),
#                                      ABPfemales=rep(3,15000),
#                                      ABPFYfemales=rep(0,15000), ABPFYmales=rep(0,15000),
#                                      ADYfemales=rep(4,15000), ADYmales=rep(4,15000),
#                                      Indfemales=rep(10,15000), Indmales=rep(10,15000),
#                                      nsims=15000)
