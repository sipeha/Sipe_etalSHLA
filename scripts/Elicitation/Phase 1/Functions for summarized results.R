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

rmixbeta<-function(alpha, beta){
  
  ex<-rcat(1, rep(1/num_ex, num_ex))
  x=rbeta(1, alpha[ex], beta[ex])
  
  return(x)
  
}


gamma.fit <- function(vect){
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
  #function to return sum of squares for fitting gamma parameters 
  gamma.ss <- function(par){ 
    
    #parameters to estimate
    alpha <- par[1]
    
    #get desired quantiles from confidence 
    pr1 <- (1-conf)/2 
    pr2 <- 1-(1-conf)/2
    
    #gamma quantile function
    min.model <-qgamma(p=pr1, shape = alpha, rate = (alpha/ml.data), lower.tail = T, log=F)
    max.model <-qgamma(p=pr2, shape = alpha, rate = (alpha/ml.data), lower.tail = T, log=F)
    mode.model <- (alpha-1)/(alpha/ml.data)
    #sum of squares
    ss <- (min.data-min.model)^2 + (max.data-max.model)^2 + (ml.data - mode.model)^2
    
    return(ss)
    
  }
  #run optim - use min and max as starting values 
  fit <- optim(c(2),gamma.ss, method = "Brent",lower = 0, upper = 5000)
  
  alpha1 <- fit$par
  beta1 <- alpha1/ml.data #change this to Gamma param
  gamma.ss <- function(par){ 
    
    #parameters to estimate
    alpha <- par[1]
    beta <- par[2]
    
    #get desired quantiles from confidence 
    pr1 <- (1-conf)/2 
    pr2 <- 1-(1-conf)/2
    
    #gamma quantile function
    min.model <-qgamma(p=pr1, shape = alpha, rate = beta, lower.tail = T, log=F)
    max.model <-qgamma(p=pr2, shape = alpha, rate = beta, lower.tail = T, log=F)
    mode.model <- calculate.mode(alpha, beta)
    #sum of squares
    ss <- (min.data-min.model)^2 + (max.data-max.model)^2 + (ml.data - mode.model)^2
    
    return(ss)
    
  }
  fit2 <- optim(c(alpha1, beta1),gamma.ss, method="CG")
  alpha.out<-fit2$par[1]
  beta.out<-fit2$par[2]
  mode.out<-(alpha.out-1)/beta.out
  #params <- list("alpha" = alpha.out,"beta" = beta.out, "mode"=mode.out)
  rands<-rgamma(100000, alpha.out, rate=beta.out)
  params <- list("alpha" = alpha.out,"beta" = beta.out, "rands"=rands, 
                 ml.data=ml.data)
  return(params)
}

rmixgammas<-function(alpha, beta, num_ex){
  
  ex<-rcat(1, rep(1/num_ex, num_ex))
  x=rgamma(1, alpha[ex], rate=beta[ex])
  
  return(x)
  
}


makerands12<-function(nalts, num_ex, datalist){
  standardmat<-datalist
  E1out<-E2out<-E3out<-E4out<-alphas<-betas<-NULL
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
    E4out[[i]]<-beta.fit(vect=as.numeric(standardmat[[4]][i, 5:8]))
    alphas[[i]]<-c(E1out[[i]]$alpha, E2out[[i]]$alpha, E3out[[i]]$alpha,
                   E4out[[i]]$alpha)
    betas[[i]]<-c(E1out[[i]]$beta, E2out[[i]]$beta, E3out[[i]]$beta,
                  E4out[[i]]$beta)

  }
  alphamat<-do.call(rbind.data.frame, alphas)
  colnames(alphamat)<-c("Ex1","Ex2","Ex3","Ex4")
  rownames(alphamat)<-datalist$E1$Site
  betamat<-do.call(rbind.data.frame, betas)
  colnames(betamat)<-c("Ex1","Ex2","Ex3","Ex4")
  rownames(betamat)<-datalist$E1$Site
  
  params<-list(alphamat=alphamat, betamat=betamat)
}


makerands12_gamma<-function(nalts, num_ex, datalist){
  standardmat<-datalist
  E1out<-E2out<-E3out<-E4out<-alphas<-betas<-NULL
  for(i in 1:nalts){
    for(e in 1:num_ex){
      temp<-gamma.fit(as.numeric(datalist[[e]][i,5:8]))
      tempq<-quantile(temp$rands, c(0.005,0.995))
      standardmat[[e]][i,5:8]<-c(as.numeric(tempq[1]), temp$ml.data, 
                                 as.numeric(tempq[2]),datalist[[e]]$Conf[i])

    }
    E1out[[i]]<-gamma.fit(vect=as.numeric(standardmat[[1]][i, 5:8]))
    E2out[[i]]<-gamma.fit(vect=as.numeric(standardmat[[2]][i, 5:8]))
    E3out[[i]]<-gamma.fit(vect=as.numeric(standardmat[[3]][i, 5:8]))
    E4out[[i]]<-gamma.fit(vect=as.numeric(standardmat[[4]][i, 5:8]))
    alphas[[i]]<-c(E1out[[i]]$alpha, E2out[[i]]$alpha, E3out[[i]]$alpha,E4out[[i]]$alpha)
    betas[[i]]<-c(E1out[[i]]$beta, E2out[[i]]$beta, E3out[[i]]$beta,E4out[[i]]$beta)
  }
  
  alphamat<-do.call(rbind.data.frame, alphas)
  colnames(alphamat)<-c("Ex1","Ex2","Ex3","Ex4")
  rownames(alphamat)<-datalist$E1$Site
  betamat<-do.call(rbind.data.frame, betas)
  colnames(betamat)<-c("Ex1","Ex2","Ex3","Ex4")
  rownames(betamat)<-datalist$E1$Site
  
  params<-list(alphamat=alphamat, betamat=betamat)
  params
}
