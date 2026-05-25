pkgs <- c('doParallel', 'foreach', 'magrittr', 'tidyr', 'deSolve', 'ggplot2', 'cowplot')
lapply(pkgs, require, character.only = T)
############################################
## Stochastic SEIR Model
rm(list=ls())

#Workload based on Prevalence Rate
seeiir_func_PRWL <- function(R0,
                             latent_period,
                             infectious_period,
                             p, # Detection ratio
                             m, # workload capacity
                             N, # total local population
                             U, # initial local cases
                             sim_time,seed){
  
  # specify model parameters
  # beta=R0/infectious period
  beta <- R0/infectious_period
  # sigma=1/latent period (5.2)
  sigma_1 <- 2/latent_period
  sigma_2 <- 2/latent_period
  
  # gamma=1/infectious period (7.68)
  gamma_1 <- 1/infectious_period
  gamma_WL <- 1/1
  
  # isolated cases leaving rate
  rho=1/7
  
  # time period in days
  
  X = rep(0,7)  # numbers in each compartment
  # X[1:7]=S, E1, E2, I1, I2, V, R
  
  a = rep(0,7)  # rate of each event
  X_df<-NULL
  
  # set the seed
  set.seed(seed)
  
  # initialise states' population
  X[4]=U
  X[1]=N-U
  Z_local = c(rep(0,U))  # times of local transmissions
  Z_undetected = c(rep(0,U))  # times of undetected infectious
  Z_detected = NULL    # times of detected infectious
  
  
  # initialise workload
  workload = 0 
  t = 0 
  
  while (TRUE){  
    #print(t)
    
    # if workload is less than capacity
    # maintain average duration of I2 compartment=1 day
    # otherwise increase average duration of I2 compartment
    if (workload < m){
      gamma_WL<-1/1
    }else if (((1.2^(workload/m))+0.5*(workload/m-1))<infectious_period){
      gamma_WL<-1/((1.2^(workload/m))+0.5*(workload/m-1))
    }else{
      gamma_WL<-1/infectious_period
    }
    
    while(TRUE){
      # local transmission
      a[1] = beta*(X[4]+X[5])*X[1]/N
      # E1->E2
      a[2] = sigma_1*X[2] 
      # E2->I1 no detection
      a[3] = sigma_2*(1-p)*X[3] 
      # E2->I2 detected.
      a[4] = sigma_2*p*X[3] 
      # I2 detected -> V
      a[5] = gamma_WL*X[5]
      # leave isolation
      a[6] = rho*X[6]
      # I1->R 
      a[7] = gamma_1*X[4] 
      
      # choose a time and event.
      a0 = sum(a, na.rm =TRUE ) 
      
      if(a0 !=0){
        t = t -log(runif(1))/a0
        break
      }else{
        t=t+0.5
        if (t >= sim_time){
          # stop the simulation. 
          break
        }
      }
    }
    
    
    if (t >= sim_time){
      # stop the simulation. 
      break
    }
    
    
    # sample event
    r1 = runif(1) 
    index = 0 
    tot<- 0 
    while (r1*a0 > tot){
      tot = tot +a[index+1]
      index = index +1 
    }
    
    if (index==1){
      # local transmission
      X[1] = X[1] - 1 
      X[2] = X[2] + 1
      Z_local[length(Z_local)+1] = t 
    } else if (index==2){
      X[2] = X[2] - 1
      X[3] = X[3] + 1
    } else if (index==3){
      # missed individuals.
      X[3] = X[3] - 1
      X[4] = X[4] + 1
      Z_undetected[length(Z_undetected)+1] = t 
    } else if (index==4){
      # detected cases
      X[3] = X[3] - 1
      X[5] = X[5] + 1
      Z_detected[length(Z_detected)+1] = t 
    } else if (index==5){
      # case isolation
      X[5] = X[5] - 1 
      X[6] = X[6] + 1 
    } else if (index==6){
      # recovery from isolation
      X[6] = X[6] - 1 
      X[7] = X[7] + 1
    } else if (index==7){
      # natural recovery
      X[4] = X[4] - 1
      X[7] = X[7] + 1
    }
    X_df1<- c(t,workload,X)
    X_df=rbind(X_df, X_df1)
    if (t > 1){
      FlowtoI2<-length(Z_detected[Z_detected>=(floor(t)-1) & Z_detected<floor(t)])
      workload = FlowtoI2 + X[6]
    } else {
      workload = X[6]
    }
    
  } 
  
  
  df=data.frame(Time=c(0:(sim_time-1)))
  
  #add cumulative ZLocal
  if(!is.null(Z_local)){
    Z_local_f <-floor(Z_local)
    adf<-as.data.frame(table(Z_local_f))
    ti<-match(adf$Z_local_f, df$Time)
    df$Z_local<-NA
    df$Z_local[ti]<-cumsum(adf$Freq)
    df$local_indices<-NA
    df$local_indices[ti]<-adf$Freq
  }else{
    df$Z_local<-0
    df$local_indices<-0
  }
  
  #add cumulative Z_undetected
  if(!is.null(Z_undetected)){
    Z_undetected_f <-floor(Z_undetected)
    adf<-as.data.frame(table(Z_undetected_f))
    ti<-match(adf$Z_undetected_f, df$Time)
    df$Z_undetected<-NA
    df$Z_undetected[ti]<-cumsum(adf$Freq)
    df$undetected_indices<-NA
    df$undetected_indices[ti]<-adf$Freq
  }else{
    df$Z_undetected<-0
    df$undetected_indices<-0
  }
  
  #add cumulative Z_detected
  if(!is.null(Z_detected)){
    Z_detected_f <-floor(Z_detected)
    adf<-as.data.frame(table(Z_detected_f))
    ti<-match(adf$Z_detected_f, df$Time)
    df$Z_detected<-NA
    df$Z_detected[ti]<-cumsum(adf$Freq)
    df$detected_indices<-NA
    df$detected_indices[ti]<-adf$Freq
  }else{
    df$Z_detected<-0
    df$detected_indices<-0
  }
  
  #add workload, p Detection ratio and State Variables
  df$workload<-0
  if(!is.null(X_df)){
    df1<-data.frame(X_df)
    colnames(df1)<-c("t", "WL", "X1", "X2", "X3", "X4", "X5", "X6", "X7")
    df1 <- df1[order(df1$t, decreasing=TRUE),]
    df1$t<-floor(df1$t)
    df1<-df1[!duplicated(df1$t),]
    df1 <- df1[order(df1$t, decreasing=FALSE),]
    ti<-match(df1$t, df$Time)
    df$p<-p
    df[,c(10:16)]<-NA
    colnames(df)[10:16]<-c("S","E1", "E2", "I1", "I2", "V", "R")
    df$workload[ti]<-df1$WL
    df[ti,c(10:16)]<-df1[,c(3:9)]
    
  }else{
    df$p<-p
    df[,10]<-X[1]
    df[,11:12]<-0
    df[,13]<-X[4]
    df[,14:16]<-0
    colnames(df)[10:16]<-c("S","E1", "E2", "I1", "I2", "V", "R")
  }
  
  
  df<-df %>% 
    fill(Z_local,Z_undetected,Z_detected,p,S,E1,E2,I1,I2,V,R) %>% #default direction down
    fill(Z_local,Z_undetected,Z_detected,p,S,E1,E2,I1,I2,V,R, .direction = "down")
  
  
  # When the first simulation time is greater than 1, 
  # it will result in the first few rows having no data.
  # In this case, need to fill in blank rows with initial states' population
  df[is.na(df[,10]),10:16]<-rep(c(N-U,0,0,U,0,0,0),
                                each=sum(is.na(df[,10])))
  
  # # fill the blank local_indices,undetected_indices,detected_indices with 0
  df[is.na(df)]<-0
  
  
  return(df)
}


#Workload based on Incidence Rate
seeiir_func_IRWL <- function(R0,
                             latent_period,
                             infectious_period,
                             p, # Detection ratio
                             m, # workload capacity
                             N, # total local population
                             U, # initial local cases
                             sim_time,seed){
  
  # specify model parameters
  # beta=R0/infectious period
  beta <- R0/infectious_period
  # sigma=1/latent period (5.2)
  sigma_1 <- 2/latent_period
  sigma_2 <- 2/latent_period
  
  # gamma=1/infectious period (7.68)
  gamma_1 <- 1/infectious_period
  gamma_WL <- 1/1
  
  # isolated cases leaving rate
  rho=1/7
  
  # time period in days
  
  X = rep(0,7)  # numbers in each compartment
  # X[1:7]=S, E1, E2, I1, I2, V, R
  
  a = rep(0,7)  # rate of each event
  X_df<-NULL
  
  # set the seed
  set.seed(seed)
  
  # initialise states' population
  X[4]=U
  X[1]=N-U
  Z_local = c(rep(0,U))  # times of local transmissions
  Z_undetected = c(rep(0,U))  # times of undetected infectious
  Z_detected = NULL    # times of detected infectious
  
  
  # initialise workload
  workload = 0 
  t = 0 
  
  while (TRUE){  
    #print(t)
    
    # if workload is less than capacity
    # maintain average duration of I2 compartment=1 day
    # otherwise increase average duration of I2 compartment
    if (workload < m){
      gamma_WL<-1/1
    }else if (((1.2^(workload/m))+0.5*(workload/m-1))<infectious_period){
      gamma_WL<-1/((1.2^(workload/m))+0.5*(workload/m-1))
    }else{
      gamma_WL<-1/infectious_period
    }
    
    while(TRUE){
      # local transmission
      a[1] = beta*(X[4]+X[5])*X[1]/N
      # E1->E2
      a[2] = sigma_1*X[2] 
      # E2->I1 no detection
      a[3] = sigma_2*(1-p)*X[3] 
      # E2->I2 detected.
      a[4] = sigma_2*p*X[3] 
      # I2 detected -> V
      a[5] = gamma_WL*X[5]
      # leave isolation
      a[6] = rho*X[6]
      # I1->R 
      a[7] = gamma_1*X[4] 
      
      # choose a time and event.
      a0 = sum(a, na.rm =TRUE ) 
      
      if(a0 !=0){
        t = t -log(runif(1))/a0
        break
      }else{
        t=t+0.5
        if (t >= sim_time){
          # stop the simulation. 
          break
        }
      }
    }
    
    
    if (t >= sim_time){
      # stop the simulation. 
      break
    }
    
    
    # sample event
    r1 = runif(1) 
    index = 0 
    tot<- 0 
    while (r1*a0 > tot){
      tot = tot +a[index+1]
      index = index +1 
    }
    
    if (index==1){
      # local transmission
      X[1] = X[1] - 1 
      X[2] = X[2] + 1
      Z_local[length(Z_local)+1] = t 
    } else if (index==2){
      X[2] = X[2] - 1
      X[3] = X[3] + 1
    } else if (index==3){
      # missed individuals.
      X[3] = X[3] - 1
      X[4] = X[4] + 1
      Z_undetected[length(Z_undetected)+1] = t 
    } else if (index==4){
      # detected cases
      X[3] = X[3] - 1
      X[5] = X[5] + 1
      Z_detected[length(Z_detected)+1] = t 
    } else if (index==5){
      # case isolation
      X[5] = X[5] - 1 
      X[6] = X[6] + 1 
    } else if (index==6){
      # recovery from isolation
      X[6] = X[6] - 1 
      X[7] = X[7] + 1
    } else if (index==7){
      # natural recovery
      X[4] = X[4] - 1
      X[7] = X[7] + 1
    }
    # currently setting the workload as just the number of E2. 
    if (t > 1){
      workload<-length(Z_detected[Z_detected>=(floor(t)-1) & Z_detected<floor(t)])
    }
    X_df1<- c(t,workload,X)
    X_df=rbind(X_df, X_df1)
  } 
  
  
  df=data.frame(Time=c(0:(sim_time-1)))
  
  #add cumulative ZLocal
  if(!is.null(Z_local)){
    Z_local_f <-floor(Z_local)
    adf<-as.data.frame(table(Z_local_f))
    ti<-match(adf$Z_local_f, df$Time)
    df$Z_local<-NA
    df$Z_local[ti]<-cumsum(adf$Freq)
    df$local_indices<-NA
    df$local_indices[ti]<-adf$Freq
  }else{
    df$Z_local<-0
    df$local_indices<-0
  }
  
  #add cumulative Z_undetected
  if(!is.null(Z_undetected)){
    Z_undetected_f <-floor(Z_undetected)
    adf<-as.data.frame(table(Z_undetected_f))
    ti<-match(adf$Z_undetected_f, df$Time)
    df$Z_undetected<-NA
    df$Z_undetected[ti]<-cumsum(adf$Freq)
    df$undetected_indices<-NA
    df$undetected_indices[ti]<-adf$Freq
  }else{
    df$Z_undetected<-0
    df$undetected_indices<-0
  }
  
  #add cumulative Z_detected
  if(!is.null(Z_detected)){
    Z_detected_f <-floor(Z_detected)
    adf<-as.data.frame(table(Z_detected_f))
    ti<-match(adf$Z_detected_f, df$Time)
    df$Z_detected<-NA
    df$Z_detected[ti]<-cumsum(adf$Freq)
    df$detected_indices<-NA
    df$detected_indices[ti]<-adf$Freq
  }else{
    df$Z_detected<-0
    df$detected_indices<-0
  }
  
  #add workload, p Detection ratio and State Variables
  df$workload<-0
  if(!is.null(X_df)){
    df1<-data.frame(X_df)
    colnames(df1)<-c("t", "WL", "X1", "X2", "X3", "X4", "X5", "X6", "X7")
    df1 <- df1[order(df1$t, decreasing=TRUE),]
    df1$t<-floor(df1$t)
    df1<-df1[!duplicated(df1$t),]
    df1 <- df1[order(df1$t, decreasing=FALSE),]
    ti<-match(df1$t, df$Time)
    df$p<-p
    df[,c(10:16)]<-NA
    colnames(df)[10:16]<-c("S","E1", "E2", "I1", "I2", "V", "R")
    df$workload[ti]<-df1$WL
    df[ti,c(10:16)]<-df1[,c(3:9)]
    
  }else{
    df$p<-p
    df[,10]<-X[1]
    df[,11:12]<-0
    df[,13]<-X[4]
    df[,14:16]<-0
    colnames(df)[10:16]<-c("S","E1", "E2", "I1", "I2", "V", "R")
  }
  
  
  df<-df %>% 
    fill(Z_local,Z_undetected,Z_detected,p,S,E1,E2,I1,I2,V,R) %>% #default direction down
    fill(Z_local,Z_undetected,Z_detected,p,S,E1,E2,I1,I2,V,R, .direction = "down")
  
  
  # When the first simulation time is greater than 1, 
  # it will result in the first few rows having no data.
  # In this case, need to fill in blank rows with initial states' population
  df[is.na(df[,10]),10:16]<-rep(c(N-U,0,0,U,0,0,0),
                                each=sum(is.na(df[,10])))
  
  # # fill the blank local_indices,undetected_indices,detected_indices with 0
  df[is.na(df)]<-0
  
  
  return(df)
}

seeiir_func_NOWL <- function(R0,
                             latent_period,
                             infectious_period,
                             p, # Detection ratio
                             m, # workload capacity
                             N, # total local population
                             U, # initial local cases
                             sim_time,seed){
  
  # specify model parameters
  # beta=R0/infectious period
  beta <- R0/infectious_period
  # sigma=1/latent period (5.2)
  sigma_1 <- 2/latent_period
  sigma_2 <- 2/latent_period
  
  # gamma=1/infectious period (7.68)
  gamma_1 <- 1/infectious_period
  gamma_WL <- 1/1
  
  # isolated cases leaving rate
  rho=1/7
  
  # time period in days
  
  X = rep(0,7)  # numbers in each compartment
  # X[1:7]=S, E1, E2, I1, I2, V, R
  
  a = rep(0,7)  # rate of each event
  X_df<-NULL
  
  # set the seed
  set.seed(seed)
  
  # initialise states' population
  X[4]=U
  X[1]=N-U
  Z_local = c(rep(0,U))  # times of local transmissions
  Z_undetected = c(rep(0,U))  # times of undetected infectious
  Z_detected = NULL    # times of detected infectious
  
  
  # initialise workload
  workload = 0 
  t = 0 
  
  while (TRUE){  
    #print(t)
    
    while(TRUE){
      # local transmission
      a[1] = beta*(X[4]+X[5])*X[1]/N
      # E1->E2
      a[2] = sigma_1*X[2] 
      # E2->I1 no detection
      a[3] = sigma_2*(1-p)*X[3] 
      # E2->I2 detected.
      a[4] = sigma_2*p*X[3] 
      # I2 detected -> V
      a[5] = gamma_WL*X[5]
      # leave isolation
      a[6] = rho*X[6]
      # I1->R 
      a[7] = gamma_1*X[4] 
      
      # choose a time and event.
      a0 = sum(a, na.rm =TRUE ) 
      
      if(a0 !=0){
        t = t -log(runif(1))/a0
        break
      }else{
        t=t+0.5
        if (t >= sim_time){
          # stop the simulation. 
          break
        }
      }
    }
    
    
    if (t >= sim_time){
      # stop the simulation. 
      break
    }
    
    
    # sample event
    r1 = runif(1) 
    index = 0 
    tot<- 0 
    while (r1*a0 > tot){
      tot = tot +a[index+1]
      index = index +1 
    }
    
    if (index==1){
      # local transmission
      X[1] = X[1] - 1 
      X[2] = X[2] + 1
      Z_local[length(Z_local)+1] = t 
    } else if (index==2){
      X[2] = X[2] - 1
      X[3] = X[3] + 1
    } else if (index==3){
      # missed individuals.
      X[3] = X[3] - 1
      X[4] = X[4] + 1
      Z_undetected[length(Z_undetected)+1] = t 
    } else if (index==4){
      # detected cases
      X[3] = X[3] - 1
      X[5] = X[5] + 1
      Z_detected[length(Z_detected)+1] = t 
    } else if (index==5){
      # case isolation
      X[5] = X[5] - 1 
      X[6] = X[6] + 1 
    } else if (index==6){
      # recovery from isolation
      X[6] = X[6] - 1 
      X[7] = X[7] + 1
    } else if (index==7){
      # natural recovery
      X[4] = X[4] - 1
      X[7] = X[7] + 1
    }
    X_df1<- c(t,workload,X)
    X_df=rbind(X_df, X_df1)
    workload = sum(X[5], X[6])
  } 
  
  
  df=data.frame(Time=c(0:(sim_time-1)))
  
  #add cumulative ZLocal
  if(!is.null(Z_local)){
    Z_local_f <-floor(Z_local)
    adf<-as.data.frame(table(Z_local_f))
    ti<-match(adf$Z_local_f, df$Time)
    df$Z_local<-NA
    df$Z_local[ti]<-cumsum(adf$Freq)
    df$local_indices<-NA
    df$local_indices[ti]<-adf$Freq
  }else{
    df$Z_local<-0
    df$local_indices<-0
  }
  
  #add cumulative Z_undetected
  if(!is.null(Z_undetected)){
    Z_undetected_f <-floor(Z_undetected)
    adf<-as.data.frame(table(Z_undetected_f))
    ti<-match(adf$Z_undetected_f, df$Time)
    df$Z_undetected<-NA
    df$Z_undetected[ti]<-cumsum(adf$Freq)
    df$undetected_indices<-NA
    df$undetected_indices[ti]<-adf$Freq
  }else{
    df$Z_undetected<-0
    df$undetected_indices<-0
  }
  
  #add cumulative Z_detected
  if(!is.null(Z_detected)){
    Z_detected_f <-floor(Z_detected)
    adf<-as.data.frame(table(Z_detected_f))
    ti<-match(adf$Z_detected_f, df$Time)
    df$Z_detected<-NA
    df$Z_detected[ti]<-cumsum(adf$Freq)
    df$detected_indices<-NA
    df$detected_indices[ti]<-adf$Freq
  }else{
    df$Z_detected<-0
    df$detected_indices<-0
  }
  
  #add workload, p Detection ratio and State Variables
  df$workload<-0
  if(!is.null(X_df)){
    df1<-data.frame(X_df)
    colnames(df1)<-c("t", "WL", "X1", "X2", "X3", "X4", "X5", "X6", "X7")
    df1 <- df1[order(df1$t, decreasing=TRUE),]
    df1$t<-floor(df1$t)
    df1<-df1[!duplicated(df1$t),]
    df1 <- df1[order(df1$t, decreasing=FALSE),]
    ti<-match(df1$t, df$Time)
    df$p<-p
    df[,c(10:16)]<-NA
    colnames(df)[10:16]<-c("S","E1", "E2", "I1", "I2", "V", "R")
    df$workload[ti]<-df1$WL
    df[ti,c(10:16)]<-df1[,c(3:9)]
    
  }else{
    df$p<-p
    df[,10]<-X[1]
    df[,11:12]<-0
    df[,13]<-X[4]
    df[,14:16]<-0
    colnames(df)[10:16]<-c("S","E1", "E2", "I1", "I2", "V", "R")
  }
  
  
  df<-df %>% 
    fill(Z_local,Z_undetected,Z_detected,p,S,E1,E2,I1,I2,V,R) %>% #default direction down
    fill(Z_local,Z_undetected,Z_detected,p,S,E1,E2,I1,I2,V,R, .direction = "down")
  
  
  # When the first simulation time is greater than 1, 
  # it will result in the first few rows having no data.
  # In this case, need to fill in blank rows with initial states' population
  df[is.na(df[,10]),10:16]<-rep(c(N-U,0,0,U,0,0,0),
                                each=sum(is.na(df[,10])))
  
  # # fill the blank local_indices,undetected_indices,detected_indices with 0
  df[is.na(df)]<-0
  
  
  return(df)
}
set.seed(20210705)
seedlist<-round(runif(n=100, max=1)*1000)


R0<-2.68
latent_period<-5.2
infectious_period<-7.68
U=5
m=10
N=1000
sim_time=200
p=0.5
Parameter<-c(5,10,15,20,25,30,35)

Sim_Infectious<-matrix(nrow = sim_time, ncol = 100)
Sim_Workload<-matrix(nrow = sim_time, ncol = 100)
Infectious_all100<-matrix(nrow = sim_time, ncol = 3)
Workload_all100<-matrix(nrow = sim_time, ncol = 3)
Max_workload<-matrix(nrow = 100, ncol = length(Parameter)*2)
Notification_Delay<-matrix(nrow = 100, ncol = length(Parameter)*2)
Periodexceedm1<-matrix(nrow = 100, ncol = length(Parameter)*2)
Timeexceedm1<-matrix(nrow = 100, ncol = length(Parameter)*2)
Final_size<-matrix(nrow = 100, ncol = length(Parameter)*2+1)
Trajectory<-matrix(nrow = sim_time, ncol = length(Parameter)*2+1)
Workload_traj<-matrix(nrow = sim_time, ncol = length(Parameter)*2+1)
wL_underarea<-matrix(nrow = 100, ncol = length(Parameter)*2+1)
wL_rectangle<-matrix(nrow = 100, ncol = length(Parameter)*2+1)
wL_inactive<-matrix(nrow = 100, ncol = length(Parameter)*2+1)


Infectious_plot<-NULL
Trajectory_plot<-NULL
Workload_traj_plot<-NULL
Workload_all_plot<-NULL



################################No isolation#########
for (j in 1:100) {
  seed<-seedlist[j]
  print(paste0("cycle=",1,"Seed",j,"=",seed))
  Sim_data<-seeiir_func_IRWL(R0=R0, latent_period=latent_period,
                             infectious_period=infectious_period,
                             p=0, m=m, N=N, U=U, sim_time=sim_time, seed=seed)
  Sim_data$Infectious<-Sim_data$I1+Sim_data$I2
  rownames(Sim_data)<-1:sim_time
  Sim_Infectious[,j]<-Sim_data$Infectious
  Sim_Workload[,j]<-Sim_data$workload
  Final_size[j,1]<-max(Sim_data$Z_local)
  Sim_data$WLindeedhave<-Sim_data$workload
  Sim_data$WLindeedhave[Sim_data$workload > m]<-m
  wL_underarea[j,1]<-sum(Sim_data$WLindeedhave)
  if (sum(Sim_data$workload>0)==0){
    wL_rectangle[j,1]<-0
  }else{
    wL_rectangle[j,1]<-(max(Sim_data$Time[Sim_data$workload>0])-min(Sim_data$Time[Sim_data$workload>0])+1)*m
  }
  wL_inactive[j,1]<-wL_rectangle[j,1]-wL_underarea[j,1]
}

ID<-1:100
Trajectory[,1]<-Sim_Infectious[,ID[Final_size[,1]==quantile(Final_size[,1],0.49,type = 3)][1]]
Workload_traj[,1]<-Sim_Workload[,ID[Final_size[,1]==quantile(Final_size[,1],0.49,type = 3)][1]]


for (i in 1:sim_time) {
  Infectious_all100[i,1] <- median(Sim_Infectious[i,], na.rm = TRUE)
  Infectious_all100[i,2] <- as.numeric(quantile(Sim_Infectious[i,],probs = 0.25 ,na.rm = TRUE))
  Infectious_all100[i,3] <- as.numeric(quantile(Sim_Infectious[i,],probs = 0.75 ,na.rm = TRUE))
  
  Workload_all100[i,1] <- median(Sim_Workload[i,], na.rm = TRUE)
  Workload_all100[i,2] <- as.numeric(quantile(Sim_Workload[i,],probs = 0.25 ,na.rm = TRUE))
  Workload_all100[i,3] <- as.numeric(quantile(Sim_Workload[i,],probs = 0.75 ,na.rm = TRUE))
}

Infectious_plot<-rbind(Infectious_plot,
                       cbind(Infectious_all100,seq(1:sim_time),rep(paste0("WL capacity=",0),sim_time)))

Trajectory_plot<-rbind(Trajectory_plot,
                       cbind(Trajectory[,1],seq(1:sim_time),rep(paste0("WL capacity=",0),sim_time)))

Workload_traj_plot<-rbind(Workload_traj_plot,
                          cbind(Workload_traj[,1],seq(1:sim_time),rep(paste0("WL capacity=",0),sim_time)))

Workload_all_plot<-rbind(Workload_all_plot,
                         cbind(Workload_all100,seq(1:sim_time),rep(paste0("WL capacity=",0),sim_time)))



################################Incidence-based#######
for (k in 1:length(Parameter)) {
  m<-Parameter[k]
  for (j in 1:100) {
    seed<-seedlist[j]
    print(paste0("cycle=",k+1,"Seed",j,"=",seed))
    Sim_data<-seeiir_func_IRWL(R0=R0, latent_period=latent_period,
                               infectious_period=infectious_period,
                               p=p, m=m, N=N, U=U, sim_time=sim_time, seed=seed)
    Sim_data$Infectious<-Sim_data$I1+Sim_data$I2
    Periodexceedm1[j,k]<-sum(Sim_data$workload>m)
    rownames(Sim_data)<-1:sim_time
    Timeexceedm1[j,k]<-as.numeric(rownames(Sim_data)[Sim_data$workload>m][1])
    if (is.na(Timeexceedm1[j,k])){
      Timeexceedm1[j,k]<-0
    }
    Sim_Infectious[,j]<-Sim_data$Infectious
    Sim_Workload[,j]<-Sim_data$workload
    Max_workload[j,k]<-max(Sim_data$workload)
    Final_size[j,k+1]<-max(Sim_data$Z_local)
    Sim_data$WLindeedhave<-Sim_data$workload
    Sim_data$WLindeedhave[Sim_data$workload > m]<-m
    wL_underarea[j,k+1]<-sum(Sim_data$WLindeedhave)
    if (sum(Sim_data$workload>0)==0){
      wL_rectangle[j,k+1]<-0
    }else{
      wL_rectangle[j,k+1]<-(max(Sim_data$Time[Sim_data$workload>0])-min(Sim_data$Time[Sim_data$workload>0])+1)*m
    }
    wL_inactive[j,k+1]<-wL_rectangle[j,k+1]-wL_underarea[j,k+1]
    
    Sim_data$delay<-NULL
    Sim_data$delay[Sim_data$workload < m]<-1
    Sim_data$delay[Sim_data$workload >= m]<-(1.2^(Sim_data$workload[Sim_data$workload >= m]/m))+0.5*(Sim_data$workload[Sim_data$workload >= m]/m-1)
    Sim_data$delay[Sim_data$delay > infectious_period]<-infectious_period
    Notification_Delay[j,k]<-mean(Sim_data$delay)
  }
  
  ID<-1:100
  Trajectory[,k+1]<-Sim_Infectious[,ID[Final_size[,k+1]==quantile(Final_size[,k+1],0.49,type = 3)][1]]
  Workload_traj[,k+1]<-Sim_Workload[,ID[Final_size[,k+1]==quantile(Final_size[,k+1],0.49,type = 3)][1]]
  
  
  for (i in 1:sim_time) {
    Infectious_all100[i,1] <- median(Sim_Infectious[i,], na.rm = TRUE)
    Infectious_all100[i,2] <- as.numeric(quantile(Sim_Infectious[i,],probs = 0.25 ,na.rm = TRUE))
    Infectious_all100[i,3] <- as.numeric(quantile(Sim_Infectious[i,],probs = 0.75 ,na.rm = TRUE))
    
    Workload_all100[i,1] <- median(Sim_Workload[i,], na.rm = TRUE)
    Workload_all100[i,2] <- as.numeric(quantile(Sim_Workload[i,],probs = 0.25 ,na.rm = TRUE))
    Workload_all100[i,3] <- as.numeric(quantile(Sim_Workload[i,],probs = 0.75 ,na.rm = TRUE))
  }
  
  Infectious_plot<-rbind(Infectious_plot,
                         cbind(Infectious_all100,seq(1:sim_time),rep(paste0("WL capacity=",m),sim_time)))
  
  Trajectory_plot<-rbind(Trajectory_plot,
                         cbind(Trajectory[,k+1],seq(1:sim_time),rep(paste0("WL capacity=",m),sim_time)))
  
  Workload_traj_plot<-rbind(Workload_traj_plot,
                            cbind(Workload_traj[,k+1],seq(1:sim_time),rep(paste0("WL capacity=",m),sim_time)))
  
  Workload_all_plot<-rbind(Workload_all_plot,
                           cbind(Workload_all100,seq(1:sim_time),rep(paste0("WL capacity=",m),sim_time)))
}


Infectious_plot<-rbind(Infectious_plot,Infectious_plot[1:sim_time,])

Trajectory_plot<-rbind(Trajectory_plot,Trajectory_plot[1:sim_time,])

Workload_traj_plot<-rbind(Workload_traj_plot,Workload_traj_plot[1:sim_time,])

Workload_all_plot<-rbind(Workload_all_plot,Workload_all_plot[1:sim_time,])



################################Prevalence-based#######
for (k in (length(Parameter)+1):(length(Parameter)*2)) {
  m<-Parameter[(k-length(Parameter))]
  for (j in 1:100) {
    seed<-seedlist[j]
    print(paste0("cycle=",k+1,"Seed",j,"=",seed))
    Sim_data<-seeiir_func_PRWL(R0=R0, latent_period=latent_period,
                               infectious_period=infectious_period,
                               p=p, m=m, N=1000, U=U, sim_time=sim_time, seed=seed)
    Sim_data$Infectious<-Sim_data$I1+Sim_data$I2
    Periodexceedm1[j,k]<-sum(Sim_data$workload>m)
    rownames(Sim_data)<-1:sim_time
    Timeexceedm1[j,k]<-as.numeric(rownames(Sim_data)[Sim_data$workload>m][1])
    if (is.na(Timeexceedm1[j,k])){
      Timeexceedm1[j,k]<-0
    }
    Sim_Infectious[,j]<-Sim_data$Infectious
    Sim_Workload[,j]<-Sim_data$workload
    Max_workload[j,k]<-max(Sim_data$workload)
    Final_size[j,k+1]<-max(Sim_data$Z_local)
    Sim_data$WLindeedhave<-Sim_data$workload
    Sim_data$WLindeedhave[Sim_data$workload > m]<-m
    wL_underarea[j,k+1]<-sum(Sim_data$WLindeedhave)
    if (sum(Sim_data$workload>0)==0){
      wL_rectangle[j,k+1]<-0
    }else{
      wL_rectangle[j,k+1]<-(max(Sim_data$Time[Sim_data$workload>0])-min(Sim_data$Time[Sim_data$workload>0])+1)*m
    }
    wL_inactive[j,k+1]<-wL_rectangle[j,k+1]-wL_underarea[j,k+1]
    
    Sim_data$delay<-NULL
    Sim_data$delay[Sim_data$workload < m]<-1
    Sim_data$delay[Sim_data$workload >= m]<-(1.2^(Sim_data$workload[Sim_data$workload >= m]/m))+0.5*(Sim_data$workload[Sim_data$workload >= m]/m-1)
    Sim_data$delay[Sim_data$delay > infectious_period]<-infectious_period
    Notification_Delay[j,k]<-mean(Sim_data$delay)
  }
  
  ID<-1:100
  Trajectory[,k+1]<-Sim_Infectious[,ID[Final_size[,k+1]==quantile(Final_size[,k+1],0.49,type = 3)][1]]
  Workload_traj[,k+1]<-Sim_Workload[,ID[Final_size[,k+1]==quantile(Final_size[,k+1],0.49,type = 3)][1]]
  
  
  for (i in 1:sim_time) {
    Infectious_all100[i,1] <- median(Sim_Infectious[i,], na.rm = TRUE)
    Infectious_all100[i,2] <- as.numeric(quantile(Sim_Infectious[i,],probs = 0.25 ,na.rm = TRUE))
    Infectious_all100[i,3] <- as.numeric(quantile(Sim_Infectious[i,],probs = 0.75 ,na.rm = TRUE))
    
    Workload_all100[i,1] <- median(Sim_Workload[i,], na.rm = TRUE)
    Workload_all100[i,2] <- as.numeric(quantile(Sim_Workload[i,],probs = 0.25 ,na.rm = TRUE))
    Workload_all100[i,3] <- as.numeric(quantile(Sim_Workload[i,],probs = 0.75 ,na.rm = TRUE))
  }
  
  Infectious_plot<-rbind(Infectious_plot,
                         cbind(Infectious_all100,seq(1:sim_time),rep(paste0("WL capacity=",m),sim_time)))
  
  Trajectory_plot<-rbind(Trajectory_plot,
                         cbind(Trajectory[,k+1],seq(1:sim_time),rep(paste0("WL capacity=",m),sim_time)))
  
  Workload_traj_plot<-rbind(Workload_traj_plot,
                            cbind(Workload_traj[,k+1],seq(1:sim_time),rep(paste0("WL capacity=",m),sim_time)))
  
  Workload_all_plot<-rbind(Workload_all_plot,
                           cbind(Workload_all100,seq(1:sim_time),rep(paste0("WL capacity=",m),sim_time)))
}





Workload_all_plot<-as.data.frame(Workload_all_plot)
colnames(Workload_all_plot)<-c("Median","Q1", "Q3","Time","Group")
Workload_all_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy"),each=sim_time*(length(Parameter)+1))
Workload_all_plot$WL<-factor(Workload_all_plot$WL,
                             levels=c("Incidence-based strategy","Prevalence-based strategy"))
Workload_all_plot$Median<-as.numeric(Workload_all_plot$Median)
Workload_all_plot$Q1<-as.numeric(Workload_all_plot$Q1)
Workload_all_plot$Q3<-as.numeric(Workload_all_plot$Q3)
Workload_all_plot$Time<-as.numeric(Workload_all_plot$Time)
Workload_all_plot<-Workload_all_plot[Workload_all_plot$Group!="WL capacity=0",]
Workload_all_plot$Group<-factor(Workload_all_plot$Group,
                                levels=c("WL capacity=5","WL capacity=10","WL capacity=15",
                                         "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"),
                                labels = c("Capacity = 5","Capacity = 10","Capacity = 15","Capacity = 20",
                                           "Capacity = 25","Capacity = 30","Capacity = 35"))
str(Workload_all_plot)


Workload_traj_plot<-as.data.frame(Workload_traj_plot)
colnames(Workload_traj_plot)<-c("Median","Time","Group")
Workload_traj_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy"),each=sim_time*(length(Parameter)+1))
Workload_traj_plot$WL<-factor(Workload_traj_plot$WL,
                              levels=c("Incidence-based strategy","Prevalence-based strategy"))
Workload_traj_plot$Median<-as.numeric(Workload_traj_plot$Median)
Workload_traj_plot$Time<-as.numeric(Workload_traj_plot$Time)
Workload_traj_plot<-Workload_traj_plot[Workload_traj_plot$Group!="WL capacity=0",]
Workload_traj_plot$Group<-factor(Workload_traj_plot$Group,
                                 levels=c("WL capacity=5","WL capacity=10","WL capacity=15",
                                          "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"),
                                 labels = c("Capacity = 5","Capacity = 10","Capacity = 15","Capacity = 20",
                                            "Capacity = 25","Capacity = 30","Capacity = 35"))
str(Workload_traj_plot)


WL_capacity_plot<-NULL
for (k in 1:length(Parameter)) {
  WL_capacity_plot<-rbind(WL_capacity_plot,cbind(Parameter[k],paste0("WL capacity=",Parameter[k])))
}
WL_capacity_plot<-as.data.frame(WL_capacity_plot)
colnames(WL_capacity_plot)<-c("Value","Group")
WL_capacity_plot$Value<-as.numeric(WL_capacity_plot$Value)
WL_capacity_plot$Group<-factor(WL_capacity_plot$Group,
                               levels=c("WL capacity=5","WL capacity=10","WL capacity=15",
                                        "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"),
                               labels = c("Capacity = 5","Capacity = 10","Capacity = 15","Capacity = 20",
                                          "Capacity = 25","Capacity = 30","Capacity = 35"))
str(WL_capacity_plot)

Parameter_2time<-rep(Parameter,2)
Finalsize_plot<-NULL
for (k in 2:(length(Parameter)*2+1)) {
  
  Finalsize_plot<-rbind(Finalsize_plot,cbind((Final_size[,k]),rep(paste0("WL capacity=",Parameter_2time[k-1]),100)))
}

for (k in 1:7) {
  Finalsize_plot<-rbind(Finalsize_plot,cbind((Final_size[,1]),rep(paste0("WL capacity=",Parameter_2time[k]),100)))
  
}

Finalsize_plot<-as.data.frame(Finalsize_plot)
colnames(Finalsize_plot)<-c("Size", "Group")
Finalsize_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy","Baseline (no isolation)"),each=100*length(Parameter))
Finalsize_plot$WL<-factor(Finalsize_plot$WL,
                          levels=c("Incidence-based strategy","Prevalence-based strategy","Baseline (no isolation)"))
Finalsize_plot$Size<-as.numeric(Finalsize_plot$Size)
Finalsize_plot$Group<-factor(Finalsize_plot$Group,
                             levels=c("WL capacity=5","WL capacity=10","WL capacity=15",
                                      "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"),
                             labels = c("Capacity = 5","Capacity = 10","Capacity = 15","Capacity = 20",
                                        "Capacity = 25","Capacity = 30","Capacity = 35"))

str(Finalsize_plot)


Vars <- c("Daily workload capacity"="dotted")

Infectious_plot<-as.data.frame(Infectious_plot)
colnames(Infectious_plot)<-c("Median","Q1", "Q3","Time","Group")
Infectious_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy"),each=sim_time*(length(Parameter)+1))
Infectious_plot$WL<-factor(Infectious_plot$WL,
                           levels=c("Incidence-based strategy","Prevalence-based strategy"))
Infectious_plot$Median<-as.numeric(Infectious_plot$Median)
Infectious_plot$Q1<-as.numeric(Infectious_plot$Q1)
Infectious_plot$Q3<-as.numeric(Infectious_plot$Q3)
Infectious_plot$Time<-as.numeric(Infectious_plot$Time)
Infectious_plot$Group<-factor(Infectious_plot$Group,
                              levels=c("WL capacity=0","WL capacity=5","WL capacity=10","WL capacity=15",
                                       "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"))
str(Infectious_plot)


Trajectory_plot<-as.data.frame(Trajectory_plot)
colnames(Trajectory_plot)<-c("Median","Time","Group")
Trajectory_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy"),each=sim_time*(length(Parameter)+1))
Trajectory_plot$WL<-factor(Trajectory_plot$WL,
                           levels=c("Incidence-based strategy","Prevalence-based strategy"))
Trajectory_plot$Median<-as.numeric(Trajectory_plot$Median)
Trajectory_plot$Time<-as.numeric(Trajectory_plot$Time)
str(Trajectory_plot)
Trajectory_plot$Group<-factor(Trajectory_plot$Group,
                              levels=c("WL capacity=0","WL capacity=5","WL capacity=10","WL capacity=15",
                                       "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"))

Workload_area_plot<-NULL
for (k in 2:(length(Parameter)*2+1)) {
  
  Workload_area_plot<-rbind(Workload_area_plot,cbind(wL_underarea[,k],rep(paste0("WL capacity=",Parameter_2time[k-1]),100)))
}
Workload_area_plot<-as.data.frame(Workload_area_plot)
colnames(Workload_area_plot)<-c("Size", "Group")
Workload_area_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy"),each=100*length(Parameter))
Workload_area_plot$WL<-factor(Workload_area_plot$WL,
                              levels=c("Incidence-based strategy","Prevalence-based strategy"))
Workload_area_plot$Size<-as.numeric(Workload_area_plot$Size)
Workload_area_plot$Group<-factor(Workload_area_plot$Group,
                                 levels=c("WL capacity=5","WL capacity=10","WL capacity=15",
                                          "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"))
str(Workload_area_plot)


##Difference in Final size
# high capacity-no capacity (no isolation)
Finalsize_Diff_vsno_plot<-NULL
for (k in 2:(length(Parameter)*2+1)) {
  
  Finalsize_Diff_vsno_plot<-rbind(Finalsize_Diff_vsno_plot,cbind((Final_size[,k]-Final_size[,1]),rep(paste0("WL capacity=",Parameter_2time[k-1]),100)))
}

Finalsize_Diff_vsno_plot<-as.data.frame(Finalsize_Diff_vsno_plot)
colnames(Finalsize_Diff_vsno_plot)<-c("Size", "Group")
Finalsize_Diff_vsno_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy"),each=100*length(Parameter))
Finalsize_Diff_vsno_plot$WL<-factor(Finalsize_Diff_vsno_plot$WL,
                                    levels=c("Incidence-based strategy","Prevalence-based strategy"))
Finalsize_Diff_vsno_plot$Size<-as.numeric(Finalsize_Diff_vsno_plot$Size)
Finalsize_Diff_vsno_plot$Group<-factor(Finalsize_Diff_vsno_plot$Group,
                                       levels=c("WL capacity=5","WL capacity=10","WL capacity=15",
                                                "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"))
str(Finalsize_Diff_vsno_plot)




##Difference in available workload
# high capacity-no capacity (no isolation)
# active WL
WLAreaUnder_Diff_vsno_plot<-NULL
for (k in 2:(length(Parameter)*2+1)) {
  
  WLAreaUnder_Diff_vsno_plot<-rbind(WLAreaUnder_Diff_vsno_plot,cbind((wL_underarea[,k]-wL_underarea[,1]),rep(paste0("WL capacity=",Parameter_2time[k-1]),100)))
}

WLAreaUnder_Diff_vsno_plot<-as.data.frame(WLAreaUnder_Diff_vsno_plot)
colnames(WLAreaUnder_Diff_vsno_plot)<-c("Size", "Group")
WLAreaUnder_Diff_vsno_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy"),each=100*length(Parameter))
WLAreaUnder_Diff_vsno_plot$WL<-factor(WLAreaUnder_Diff_vsno_plot$WL,
                                      levels=c("Incidence-based strategy","Prevalence-based strategy"))
WLAreaUnder_Diff_vsno_plot$Size<-as.numeric(WLAreaUnder_Diff_vsno_plot$Size)
WLAreaUnder_Diff_vsno_plot$Group<-factor(WLAreaUnder_Diff_vsno_plot$Group,
                                         levels=c("WL capacity=5","WL capacity=10","WL capacity=15",
                                                  "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"))
str(WLAreaUnder_Diff_vsno_plot)
WLAreaUnder_Diff_vsno_plot$Size[WLAreaUnder_Diff_vsno_plot$Size==0]<-1

# active WL + inactive WL =(wL_rectangle)
WLrectangle_Diff_vsno_plot<-NULL
for (k in 2:(length(Parameter)*2+1)) {
  
  WLrectangle_Diff_vsno_plot<-rbind(WLrectangle_Diff_vsno_plot,cbind((wL_rectangle[,k]-wL_rectangle[,1]),rep(paste0("WL capacity=",Parameter_2time[k-1]),100)))
}

WLrectangle_Diff_vsno_plot<-as.data.frame(WLrectangle_Diff_vsno_plot)
colnames(WLrectangle_Diff_vsno_plot)<-c("Size", "Group")
WLrectangle_Diff_vsno_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy"),each=100*length(Parameter))
WLrectangle_Diff_vsno_plot$WL<-factor(WLrectangle_Diff_vsno_plot$WL,
                                      levels=c("Incidence-based strategy","Prevalence-based strategy"))
WLrectangle_Diff_vsno_plot$Size<-as.numeric(WLrectangle_Diff_vsno_plot$Size)
WLrectangle_Diff_vsno_plot$Group<-factor(WLrectangle_Diff_vsno_plot$Group,
                                         levels=c("WL capacity=5","WL capacity=10","WL capacity=15",
                                                  "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"))
str(WLrectangle_Diff_vsno_plot)
WLrectangle_Diff_vsno_plot$Size[WLrectangle_Diff_vsno_plot$Size==0]<-1

# overall
WLoverall_vsno_plot<-rbind(WLAreaUnder_Diff_vsno_plot,WLrectangle_Diff_vsno_plot)

inactive_total<-WLoverall_vsno_plot$Size[1401:2800]-WLoverall_vsno_plot$Size[1:1400]
inactive_total_data<-as.data.frame(cbind(inactive_total,WLoverall_vsno_plot[1:1400,2:3]))
colnames(inactive_total_data)<-colnames(WLoverall_vsno_plot)

WLoverall_vsno_plot<-rbind(WLoverall_vsno_plot, inactive_total_data)


WLoverall_vsno_plot$System<-rep(c("Active workload","Both active and inactive workload", "Inactive workload"),each=length(Parameter)*100*2)
WLoverall_vsno_plot$System<-factor(WLoverall_vsno_plot$System,
                                   levels=c("Active workload","Inactive workload", "Both active and inactive workload"))
str(WLoverall_vsno_plot)


##Slope: delta_final_size / delta_available_workload
# high capacity-no capacity (no isolation)
# active WL
Slope_vsno_plot<-Finalsize_Diff_vsno_plot[,1]/WLAreaUnder_Diff_vsno_plot[,1]

Slope_vsno_plot<-as.data.frame(Slope_vsno_plot)
colnames(Slope_vsno_plot)<-"Size"
Slope_vsno_plot$Group<- Finalsize_Diff_vsno_plot[,2]

Slope_vsno_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy"),each=length(Parameter)*100)
Slope_vsno_plot$WL<-factor(Slope_vsno_plot$WL,
                           levels=c("Incidence-based strategy","Prevalence-based strategy"))
Slope_vsno_plot$Size<-as.numeric(Slope_vsno_plot$Size)
Slope_vsno_plot$Group<-factor(Slope_vsno_plot$Group,
                              levels=c("WL capacity=5","WL capacity=10","WL capacity=15",
                                       "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"))
str(Slope_vsno_plot)

# active WL + inactive WL =(wL_rectangle)
Slope_rectangle_vsno_plot<-Finalsize_Diff_vsno_plot[,1]/WLrectangle_Diff_vsno_plot[,1]

Slope_rectangle_vsno_plot<-as.data.frame(Slope_rectangle_vsno_plot)
colnames(Slope_rectangle_vsno_plot)<-"Size"
Slope_rectangle_vsno_plot$Group<- Finalsize_Diff_vsno_plot[,2]

Slope_rectangle_vsno_plot$WL<-rep(c("Incidence-based strategy","Prevalence-based strategy"),each=length(Parameter)*100)
Slope_rectangle_vsno_plot$WL<-factor(Slope_rectangle_vsno_plot$WL,
                                     levels=c("Incidence-based strategy","Prevalence-based strategy"))
Slope_rectangle_vsno_plot$Size<-as.numeric(Slope_rectangle_vsno_plot$Size)
Slope_rectangle_vsno_plot$Group<-factor(Slope_rectangle_vsno_plot$Group,
                                        levels=c("WL capacity=5","WL capacity=10","WL capacity=15",
                                                 "WL capacity=20","WL capacity=25","WL capacity=30","WL capacity=35"))
str(Slope_rectangle_vsno_plot)

#overall
Slopeoverall_vsno_plot<-rbind(Slope_vsno_plot,Slope_rectangle_vsno_plot)
Slopeoverall_vsno_plot$System<-rep(c("Active workload only","Both the active and inactive workload"),each=length(Parameter)*100*2)
Slopeoverall_vsno_plot$System<-factor(Slopeoverall_vsno_plot$System,
                                      levels=c("Active workload only","Both the active and inactive workload"))
str(Slopeoverall_vsno_plot)



(p1<-ggplot()+
    facet_grid(~Group)+
    geom_line(data=Workload_traj_plot[Workload_traj_plot$Group=="Capacity = 5"|
                                        Workload_traj_plot$Group=="Capacity = 15"|
                                        Workload_traj_plot$Group=="Capacity = 25"|
                                        Workload_traj_plot$Group=="Capacity = 35",],
              aes(x=Time, y=Median, group=WL, colour=WL))+
    geom_ribbon(data=Workload_all_plot[Workload_all_plot$Group=="Capacity = 5"|
                                         Workload_all_plot$Group=="Capacity = 15"|
                                         Workload_all_plot$Group=="Capacity = 25"|
                                         Workload_all_plot$Group=="Capacity = 35",], 
                aes(x=Time, ymin=Q1, ymax=Q3, group=WL,fill=WL),
                alpha=0.3)+       #transparency
    geom_hline(data=WL_capacity_plot[WL_capacity_plot$Group=="Capacity = 5"|
                                       WL_capacity_plot$Group=="Capacity = 15"|
                                       WL_capacity_plot$Group=="Capacity = 25"|
                                       WL_capacity_plot$Group=="Capacity = 35",],
               aes(yintercept=Value, linetype="Daily workload capacity"), color = "#e7298a",size=2)+
    scale_linetype_manual(name="", values = Vars)+
    ylab("Daily required workload")+
    scale_fill_brewer(palette="Dark2")+
    scale_color_brewer(palette="Dark2")+
    theme_classic()+
    theme(legend.title=element_blank(),
          legend.position="top"
          ,
          text = element_text(size = 25),
          legend.text = element_text(size = 25),
          axis.text = element_text(size = 15),
          strip.text.x = element_text(size = 25)
    ))


my_colors <-RColorBrewer::brewer.pal(8,"Set1")[c(1,6)]
my_colors[1]<-"#b30000"



Finalsize_Diff_vsno_plot$Size<-Finalsize_Diff_vsno_plot$Size*(-1)
(p6<-ggplot(data = Finalsize_Diff_vsno_plot[Finalsize_Diff_vsno_plot$Group=="WL capacity=5"|
                                              Finalsize_Diff_vsno_plot$Group=="WL capacity=15"|
                                              Finalsize_Diff_vsno_plot$Group=="WL capacity=25"|
                                              Finalsize_Diff_vsno_plot$Group=="WL capacity=35",],
            aes(x=Group,y=Size, fill=WL)) + 
    geom_boxplot(outlier.shape = NA, alpha=0.5)+
    ylab(expression(atop("Reduction in final epidemic size",
                         "(compared to baseline scenario)")))+  xlab("Daily workload capacity")+
    scale_x_discrete(breaks=c("WL capacity=5","WL capacity=15",
                              "WL capacity=25","WL capacity=35"),
                     labels=c("5","15","25","35"))+
    scale_fill_brewer(palette="Dark2")+
    theme_classic()+
    theme(legend.title=element_blank(),
          legend.position="top"
          ,
          text = element_text(size = 25),
          legend.text = element_text(size = 25),
          axis.text = element_text(size = 25)
    ))

plot_grid(p1, p6, nrow = 2,labels = c("A","B"), label_size=22)




(p7<-ggplot(data = WLoverall_vsno_plot[(WLoverall_vsno_plot$Group=="WL capacity=5"|
                                          WLoverall_vsno_plot$Group=="WL capacity=15"|
                                          WLoverall_vsno_plot$Group=="WL capacity=25"|
                                          WLoverall_vsno_plot$Group=="WL capacity=35")&
                                         WLoverall_vsno_plot$System!="Inactive workload",],
            aes(x=Group,y=Size, fill=System)) + 
    facet_grid(cols = vars(WL))+
    geom_boxplot(outlier.shape = NA, alpha=0.5)+
    ylab("Total workload unit in an epidemic")+
    xlab("Daily workload capacity")+
    scale_x_discrete(breaks=c("WL capacity=5","WL capacity=15",
                              "WL capacity=25","WL capacity=35"),
                     labels=c("5","15","25","35"))+
    scale_fill_manual(values = c("#b30000","#FFFF33"),
                      labels=c("Active workload", "Both active and inactive workload"))+
    theme_classic()+
    theme(legend.title = element_blank(),
          legend.position=c(0.7,0.90),
          legend.background = element_rect(fill='transparent'),
          text = element_text(size = 12),
          legend.text = element_text(size = 12),
          axis.text = element_text(size = 10),
          strip.text.x = element_text(size = 12)))



(S1<-ggplot(data = WLoverall_vsno_plot[(WLoverall_vsno_plot$Group=="WL capacity=5"|
                                          WLoverall_vsno_plot$Group=="WL capacity=15"|
                                          WLoverall_vsno_plot$Group=="WL capacity=25"|
                                          WLoverall_vsno_plot$Group=="WL capacity=35")&
                                         WLoverall_vsno_plot$System=="Inactive workload",],
            aes(x=Group,y=Size, fill=System)) + 
    facet_grid(cols = vars(WL))+
    geom_boxplot(outlier.shape = NA, alpha=0.5)+
    ylab("Total inactive workload unit")+
    xlab("Daily workload capacity")+
    scale_x_discrete(breaks=c("WL capacity=5","WL capacity=15",
                              "WL capacity=25","WL capacity=35"),
                     labels=c("5","15","25","35"))+
    scale_fill_manual(values = "#A65628",
                      labels="Inactive workload")+
    theme_classic()+
    theme(legend.title = element_blank(),
          legend.position="none",
          text = element_text(size = 12),
          axis.text = element_text(size = 10),
          strip.text.x = element_text(size = 12)))


Slopeoverall_vsno_plot$Size<-Slopeoverall_vsno_plot$Size*(-1)

(p8<-Slopeoverall_vsno_plot %>% dplyr::filter(Size<2 & Size > 0) %>%
    dplyr::filter(Group=="WL capacity=5"|Group=="WL capacity=15"|Group=="WL capacity=25"|Group=="WL capacity=35") %>%
    ggplot() +
    aes(x=Group,y=Size,fill = System) + 
    facet_grid(~ WL)+
    geom_boxplot(outlier.shape = NA, alpha=0.5)+
    ylab("Efficiency (Infections averted per workload unit)")+xlab("Daily workload capacity")+
    scale_x_discrete(breaks=c("WL capacity=5","WL capacity=15",
                              "WL capacity=25","WL capacity=35"),
                     labels=c("5","15","25","35"))+
    scale_fill_manual(values = my_colors,
                      labels=c("Approach 1: Active workload only","Approach 2: Both active and inactive workload"))+
    scale_y_continuous(trans = "log10",
                       limits = c(0.01, 10), 
                       breaks = c(0.01,0.1,1,10))+
    theme_classic()+
    theme(legend.title = element_blank(),
          legend.position=c(0.65,0.85),
          legend.background = element_rect(fill='transparent'),
          text = element_text(size = 12),
          legend.text = element_text(size = 12),
          axis.text = element_text(size = 10),
          strip.text.x = element_text(size = 12)))

plot_grid(p6, p7, p8,nrow = 3, align = "v")


