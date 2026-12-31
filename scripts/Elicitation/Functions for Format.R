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
    
    #sum of squares
    ss <- (min.data-min.model)^2 + (max.data-max.model)^2 + (ml.data-mode.model)^2
    return(ss)
    
  }
  #run optim - use min and max as starting values 
  fit2 <- optim(par=c(alpha1,beta1),beta.ss2, method="CG")
  
  alpha.out <- fit2$par[1]
  beta.out <- fit2$par[2]
  mode.out <- (alpha.out-1) / (alpha.out+beta.out-2)
  
  rands<-rbeta(100000, alpha.out, beta.out)
  params <- list("alpha" = alpha.out,"beta" = beta.out, "rands"=rands, 
                 ml.data=ml.data)
  return(params)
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
  beta1 <- alpha1/ml.data 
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
  rands<-rgamma(100000, alpha.out, rate=beta.out)
  params <- list("alpha" = alpha.out,"beta" = beta.out, "rands"=rands, 
                 ml.data=ml.data)
  return(params)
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


datacleanfn<-function(datalist, num_ex, nqs, prob){
  out<-datalist
  if(prob==T){
    for(e in 1:num_ex){
      for(i in 1:nqs){
        for(j in 1:4){
          if(datalist[[e]][i,j]>1){
            datalist[[e]][i,j]<-datalist[[e]][i,j]/100
          }else{
            datalist[[e]][i,j]<-datalist[[e]][i,j]
          }
          out[[e]][i,1:4]<-c(datalist[[e]][i,2], datalist[[e]][i,1], datalist[[e]][i,3],
                             datalist[[e]][i,4])
        }
      }
    }
  }else{
    for(e in 1:num_ex){
      for(i in 1:nqs){
        if(datalist[[e]][i,4]>1){
          datalist[[e]][i,4]<-datalist[[e]][i,4]/100
        }else{
          datalist[[e]][i,4]<-datalist[[e]][i,4]
        }
        out[[e]][i,1:4]<-c(datalist[[e]][i,2], datalist[[e]][i,1], datalist[[e]][i,3],
                           datalist[[e]][i,4])
      }
    }
  }
  out
}




getparams<-function(prob, paramvect){
  if(prob==T){
    temp1<-beta.fit(paramvect)
    tempq<-quantile(temp1$rands, c(0.005,0.995))
    standardvect<-c(as.numeric(tempq[1]), temp1$ml.data, 
                    as.numeric(tempq[2]),0.99)
    out<-beta.fit(standardvect)
  } else{
    temp1<-gamma.fit(paramvect)
    tempq<-quantile(temp1$rands, c(0.005,0.995))
    standardvect<-c(as.numeric(tempq[1]), temp1$ml.data, 
                    as.numeric(tempq[2]),0.99)
    out<-gamma.fit(standardvect)
  }
  return(out)
}


