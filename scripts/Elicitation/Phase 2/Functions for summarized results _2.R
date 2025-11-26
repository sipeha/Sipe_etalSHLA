beta.fit <- function(vect){
  vect<-c(sort(vect[1:3]), vect[4])
  min.data<-vect[1]
  ml.data<-vect[2]
  max.data<-vect[3]
  conf<-vect[4]
  calculate.mode <- function(alpha, beta) {
    return((alpha-1) / (alpha+beta-2))
  }
  if(min.data==ml.data && ml.data==max.data){
    min.data<-min.data-0.000003
    ml.data<-ml.data-0.000002
  }
  if(min.data==ml.data){
    ml.data<-ml.data+0.0001
    min.data<-min.data-0.0001
  }
  # if(ml.data==max.data){
  #   ml.data<-ml.data-0.0000001
  # }
  if(max.data==ml.data){
    ml.data<-ml.data-0.0001
  }
  #first beta.ss gets good initial values for fitting
  beta.ss <- function(par){ 
    #parameters to estimate
    alpha <- par[1]
    #get desired quantiles from confidence 
    pr1 <- (1-conf)/2 
    pr2 <- 1-(1-conf)/2
    #beta quantile function
    min.model <- qbeta(p = pr1, shape1 = alpha, shape2 = (alpha*(1-ml.data))/ml.data, lower.tail = TRUE, log = FALSE)
    max.model <- qbeta(p = pr2, shape1 = alpha, shape2 = (alpha*(1-ml.data))/ml.data, lower.tail = TRUE, log = FALSE)
    #mode.model<-alpha/(alpha+(alpha*(1-ml.data))/ml.data)
    mode.model <- (alpha-1)/(alpha+(alpha*(1-ml.data))/(ml.data)-2)
    #sum of squares
    ss <- (min.data-min.model)^2 + (max.data-max.model)^2 + (ml.data-mode.model)^2
    return(ss)
    
  }
  #run optim - use min and max as starting values 
  fit <- optim(c(1),beta.ss, method = "Brent",lower = 0, upper = 5000)
  
  alpha1 <- fit$par
  beta1 <- (alpha1*(1-ml.data))/(ml.data)
  
  #beta.ss2 fits the mode better, using beta.fit estimated alpha and beta
  beta.ss2 <- function(par2){ 
    #parameters to estimate
    alpha <- par2[1]
    beta<-par2[2]
    #get desired quantiles from confidence 
    pr1 <- (1-conf)/2 
    pr2 <- 1-(1-conf)/2
    #beta quantile function
    min.model <- qbeta(p = pr1, shape1 = alpha, shape2 = beta, lower.tail = TRUE, log = FALSE)
    max.model <- qbeta(p = pr2, shape1 = alpha, shape2 = beta, lower.tail = TRUE, log = FALSE)
    
    mode.model <- calculate.mode(alpha, beta)
    #mode.model <- calculate.mean(alpha, beta)
    
    #sum of squares
    ss <- (min.data-min.model)^2 + (max.data-max.model)^2 + (ml.data-mode.model)^2
    return(ss)
    
  }
  #run optim - use min and max as starting values 
  fit2 <- optim(par=c(alpha1,beta1),beta.ss2, method="CG")
  # method = "L-BFGS-B",
  # lower = c(0,0), upper = c(50,50))
  
  alpha.out <- fit2$par[1]
  beta.out <- fit2$par[2]
  mode.out <- (alpha.out-1) / (alpha.out+beta.out-2)
  #mode.out <- (alpha.out) / (alpha.out+beta.out)
  
  rands<-rbeta(100000, alpha.out, beta.out)
  params <- list("alpha" = alpha.out,"beta" = beta.out, "rands"=rands, 
                 ml.data=ml.data)
  return(params)
}


# beta.fit <- function(vect){ #min.data,ml.data,max.data,conf
#   
# 
#   vect<-c(sort(vect[1:3]), vect[4])
#   min.data<-vect[1]
#   ml.data<-vect[2]
#   max.data<-vect[3]
#   conf<-vect[4]
#   #function to return sum of squares for fitting pert parameters 
#   beta.ss <- function(par){ 
#     
#     #parameters to estimate
#     alpha <- par[1]
#     
#     #get desired quantiles from confidence 
#     pr1 <- (1-conf)/2 
#     pr2 <- 1-(1-conf)/2
#     
#     #beta quantile function
#     min.model <- qbeta(p = pr1, shape1 = alpha, shape2 = (alpha*(1-ml.data))/ml.data, lower.tail = TRUE, log = FALSE)
#     max.model <- qbeta(p = pr2, shape1 = alpha, shape2 = (alpha*(1-ml.data))/ml.data, lower.tail = TRUE, log = FALSE)
#     mode.model <- (alpha-1)/(alpha+((alpha*(1-ml.data))/ml.data)-2)
#     #sum of squares
#     ss <- (min.data-min.model)^2 + (max.data-max.model)^2 + (ml.data - mode.model)^2
# 
#     return(ss)
#     
#   }
#   #run optim - use min and max as starting values 
#   fit <- optim(c(1),beta.ss, method = "Brent",lower = 0, upper = 5000)
#   
#   alpha <- fit$par
#   beta <- (alpha*(1-ml.data))/(ml.data)
#   
#   rands<-rbeta(100000, alpha, beta)
#   
#   params <- list("alpha" = alpha,"beta" = beta, rands=rands)
#   return(params)
# }

#check against using rdirch as p, then 
#combining them linearly in a mix
rmixbeta<-function(alpha, beta){
  
  ex<-rcat(1, rep(1/num_ex, num_ex))
  x=rbeta(1, alpha[ex], beta[ex])
  
  return(x)
  
}

# standardizeds<-function(nqs, num_ex, datalist){
#   standardmat<-datalist
#   combined<-matrix(nrow=4, ncol=nqs)
#   E1out<-E2out<-E3out<-Cout<-alphas<-betas<-NULL
#     for(i in 1:nqs){
#       for(e in 1:num_ex){
#         for(j in 1:4){
#           if(datalist[[e]][j,i]>1){
#             datalist[[e]][j,i]<-datalist[[e]][j,i]/100
#           }else{
#             datalist[[e]][j,i]<-datalist[[e]][j,i]
#           }
#         }
#         temp<-beta.fit(datalist[[e]][1:4,i])
#         tempq<-qbeta(c(0.05,0.95), temp$alpha, temp$beta)
#         standardmat[[e]][1:4,i]<-c(tempq[1], datalist[[e]][1,i], 
#                                    tempq[2], datalist[[e]][4,i])
#       }
#       E1out[[i]]<-beta.fit(vect=standardmat[[1]][,i])
#       E2out[[i]]<-beta.fit(vect=standardmat[[2]][,i])
#       E3out[[i]]<-beta.fit(vect=standardmat[[3]][,i])
#       alphas[[i]]<-c(E1out[[i]]$alpha, E2out[[i]]$alpha, E3out[[i]]$alpha)
#       betas[[i]]<-c(E1out[[i]]$beta, E2out[[i]]$beta, E3out[[i]]$beta)
#       Cout[[i]]<-replicate(300000, rmixbeta(alphas[[i]], betas[[i]]))
#       combined[,i]<-c(as.numeric(quantile(Cout[[i]], c(0.05))),
#                       mean(Cout[[i]]),
#                       as.numeric(quantile(Cout[[i]], c(0.95))),
#                       0.9)
#     }
#     colnames(combined)<-colnames(standardmat[[1]])
#   
#   out<-list(standardmat=standardmat, E1out=E1out, E2out=E2out, E3out=E3out, combined=combined)
#   out
# }

#function to put values in order and make sure they are <1 
datacleanfn<-function(datalist, num_ex, nqs){
  out<-datalist
  for(e in 1:num_ex){
    for(i in 1:nqs){
      for(j in 1:4){
        if(datalist[[e]][j,i]>1){
          datalist[[e]][j,i]<-(datalist[[e]][j,i])/100
        }else{
          datalist[[e]][j,i]<-datalist[[e]][j,i]
        }
        out[[e]][1:4,i]<-c(datalist[[e]][2,i], datalist[[e]][1,i], datalist[[e]][3,i],
                           datalist[[e]][4,i])
      }
    }
  }
  out
}

makerands12<-function(nalts, num_ex, datalist, roundnum){
  standardmat<-datalist
  combined<-matrix(nrow=4, ncol=nalts)
  E1out<-E2out<-E3out<-Cout<-alphas<-betas<-NULL
  for(i in 1:nalts){
    for(e in 1:num_ex){
      temp<-beta.fit(as.numeric(datalist[[e]][i,5:8]))
      tempq<-quantile(temp$rands, c(0.005,0.995))
      #tempq<-qbeta(c(0.001,0.999), temp$alpha, temp$beta)
      standardmat[[e]][i,5:8]<-c(as.numeric(tempq[1]), temp$ml.data, 
                                 as.numeric(tempq[2]),datalist[[e]]$Conf[i])
      # standardmat[[e]][i,5:8]<-c(as.numeric(quantile(temp$rands, c(0.05))), temp$ml.data,#datalist[[e]]$Best[i], 
      #                            as.numeric(quantile(temp$rands, c(0.95))), datalist[[e]]$Conf[i])
    }
    E1out[[i]]<-beta.fit(vect=as.numeric(standardmat[[1]][i, 5:8]))
    E2out[[i]]<-beta.fit(vect=as.numeric(standardmat[[2]][i, 5:8]))
    E3out[[i]]<-beta.fit(vect=as.numeric(standardmat[[3]][i, 5:8]))
    alphas[[i]]<-c(E1out[[i]]$alpha, E2out[[i]]$alpha, E3out[[i]]$alpha)
    betas[[i]]<-c(E1out[[i]]$beta, E2out[[i]]$beta, E3out[[i]]$beta)
    Cout[[i]]<-replicate(300000, rmixbeta(alphas[[i]], betas[[i]]))
    combined[,i]<-c(as.numeric(quantile(Cout[[i]], c(0.05))),
                    mean(Cout[[i]]),
                    as.numeric(quantile(Cout[[i]], c(0.95))),
                    0.9)
  }
  #colnames(combined)<-colnames(standardmat[[1]])
  
  Par<-NULL
  
  # for(i in 1:nalts){
  #   Par[[i]]<-data.frame(
  #     ID = c(rep(paste0("2 - ",datalist$E1$Expert[1]), 100000),  rep(paste0("3 - ",datalist$E2$Expert[1]), 100000),
  #            rep(paste0("4 - ",datalist$E3$Expert[1]), 100000), rep(paste0("1 - ","Combined"), 300000)),
  #     value= c(E1out[[i]]$rands, E2out[[i]]$rands, E3out[[i]]$rands, Cout[[i]]),
  #     round=c(rep(paste0("Round ", roundnum), 600000))
  #   )
  # }
  for(i in 1:nalts){
    Par[[i]]<-data.frame(
      ID = c(rep(paste0("2 - Expert X/Lark A"), 100000),  
             rep(paste0("3 - ",datalist$E2$Expert[1]), 100000),
             rep(paste0("4 - Larky Lark/Blue"), 100000), 
             rep(paste0("1 - ","Combined"), 300000)),
      value= c(E1out[[i]]$rands, E2out[[i]]$rands, E3out[[i]]$rands, Cout[[i]]),
      round=c(rep(paste0("Round ", roundnum), 600000))
    )
  }
  
  #Par
  
  ParC<-NULL
  abc<-c("a","b","c","d","e","f","g","h","j","k","l","m","n","o")
  for(i in 1:nalts){
    ParC[[i]]<-data.frame(
      ID=c(rep(paste0(abc[i]," - ", datalist$E1$Alternative[i]), length(Cout[[i]]))),
      value=c(Cout[[i]]))
  }
  # out<-list(Par=Par)
  # out
  Parx<-do.call(rbind.data.frame, ParC)
  Parx
  out<-list(Par=Par, Parx=Parx)
  
}

# makerandsCom<-function(datalist, nalts, num_ex){
#   standardmat<-datalist
#   combined<-matrix(nrow=4, ncol=nalts)
#   E1out<-E2out<-E3out<-Cout<-alphas<-betas<-NULL
#   for(i in 1:nalts){
#     for(e in 1:num_ex){
#       # for(j in 5:8){
#       #   if(datalist[[e]][i,j]>1){
#       #     datalist[[e]][i,j]<-datalist[[e]][i,j]/100
#       #   }else{
#       #     datalist[[e]][i,j]<-datalist[[e]][i,j]
#       #   }
#       #}
# 
#       temp<-beta.fit(as.numeric(datalist[[e]][i,5:8]))
#       tempq<-quantile(temp$rands, c(0.005,0.995))
#       #tempq<-qbeta(c(0.001,0.999), temp$alpha, temp$beta)
#       standardmat[[e]][i,5:8]<-c(as.numeric(tempq[1]), temp$ml.data,
#                                  as.numeric(tempq[2]),datalist[[e]]$Conf[i])
#       # standardmat[[e]][i,5:8]<-c(as.numeric(quantile(temp$rands, c(0.05))), temp$ml.data,
#       #                            as.numeric(quantile(temp$rands, c(0.95))), datalist[[e]]$Conf[i])
#     }
#     E1out[[i]]<-beta.fit(vect=as.numeric(standardmat[[1]][i, 5:8]))
#     E2out[[i]]<-beta.fit(vect=as.numeric(standardmat[[2]][i, 5:8]))
#     E3out[[i]]<-beta.fit(vect=as.numeric(standardmat[[3]][i, 5:8]))
#     alphas[[i]]<-c(E1out[[i]]$alpha, E2out[[i]]$alpha, E3out[[i]]$alpha)
#     betas[[i]]<-c(E1out[[i]]$beta, E2out[[i]]$beta, E3out[[i]]$beta)
#     Cout[[i]]<-replicate(300000, rmixbeta(alphas[[i]], betas[[i]]))
#     combined[,i]<-c(as.numeric(quantile(Cout[[i]], c(0.05))),
#                     mean(Cout[[i]]),
#                     as.numeric(quantile(Cout[[i]], c(0.95))),
#                     0.9)
#   }
#   Par<-NULL
#   abc<-c("a","b","c","d","e","f","g","h","j","k","l","m","n","o")
#   for(i in 1:nalts){
#     Par[[i]]<-data.frame(
#       ID=c(rep(paste0(abc[i]," - ", datalist$E1$Alternative[i]), length(Cout[[i]]))),
#       value=c(Cout[[i]]))
#   }
#   # out<-list(Par=Par)
#   # out
#   Parx<-do.call(rbind.data.frame, Par)
#   Parx
# 
# }
# # 
# # 
