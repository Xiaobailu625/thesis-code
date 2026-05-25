library(foreach)
library(doParallel)
library(tidyr)
library(ggplot2)
library(grid)
library(cowplot)


#register it to be used by %dopar%
doParallel::registerDoParallel(cores = 6)

#check if it is registered (optional)
foreach::getDoParRegistered()
foreach::getDoParWorkers()

# Function to generate j random seeds
generate_seeds <- function(x) {
  seeds <- as.integer(sample(1:1e6, x))
  return(seeds)
}


# Set fixed parameters
N <- 1000
p <- 0.5
R0 <- 2.68
latent_period<-5.2
infectious_period <- 7.6
##### delay
Delay<-14

k <- 100
set.seed(20240621)
seeds <- generate_seeds(k)




DTI_project3_mulit <- function(j, a1, N, R0, latent_period, infectious_period, p, l) {
  # Initialize compartments
  S <- N - 5
  I1 <- 5
  E1 <- E2 <- I2 <- M <- R <- 0
  
  # Set parameters
  sigma <- 1 / latent_period
  gamma_1 <- 1 / infectious_period
  beta <- R0 / infectious_period
  gamma_WL <- 1
  kappa_M <- 1 / 7
  
  # Initialize time and results
  time <- 0
  WR_1<-0
  WR_2<-M
  WR_T<-WR_1+WR_2
  l_1<-l #the original capacity
  Z_detected = NULL    # times of detected infectious
  results <- matrix(c(time, S, E1, E2, I1, I2, M, R, WR_1, WR_2, WR_T, l, 1/gamma_WL), ncol = 13, byrow = TRUE)
  Time_deact<-Time_act<-0
  # Activation of surge workforce:0 for not yet, 1 for act, 2 for deact
  Act_Status<-0
  
  # Perform simulation
  while (sum(results[nrow(results), 3:7]) > 0) {
    
    if (time>=7){
      ICR<-numeric(7)
      for (i in 1:7) {
        ICR[i]<-length(Z_detected[Z_detected>=(floor(time)-i) & Z_detected<(floor(time)-i+1)])
        v<-(ICR[1]-ICR[7])/7
      }
      if (Act_Status==0){
        if (v>0){
          Predicted_WR1<-ICR[1]*((1+v)^a1)
          Predicted_WR2_t<-numeric(length(max((a1-1/kappa_M),0):(a1-1)))
          for (i in max((a1-1/kappa_M),0):(a1-1)) {
            Predicted_WR2_t[i]<-ICR[1]*((1+v)^i)
          }
          Predicted_WR2<-sum(Predicted_WR2_t,na.rm = TRUE)+max(((1-kappa_M*a1)*M),0)
          Predicted_WR<-Predicted_WR1+Predicted_WR2
          if (Predicted_WR>=l){
            Act_Status<-0.5 # prepare for Activation (consider delay)
          }
        }
      }else if (Act_Status==1){
        if (v<0){
          if (WR_T<=(l*0.5)){
            Act_Status<-1.5
          }
        }
      }
    }
    
    if (WR_T <= l_1){
      gamma_WL<-1/1
    } else {
      gamma_WL<-1/(min(((1.2^(WR_T/l_1))+0.5*(WR_T/l_1-1)), infectious_period))
    }
    
    
    
    # Rates of transitions
    rate_S_to_E1 <- beta * (I1 + I2 ) * S / N
    rate_E1_to_E2 <- 2 * sigma * E1
    rate_E2_to_I1 <- 2 * sigma * (1 - p) * E2
    rate_E2_to_I2 <- 2 * sigma * p * E2
    rate_I2_to_M <- gamma_WL * I2
    rate_I1_to_R <- gamma_1 * I1
    rate_M_to_R <- kappa_M * M
    
    # Total rate
    Rate_all<-c(rate_S_to_E1, rate_E1_to_E2, rate_E2_to_I1, rate_E2_to_I2, 
                rate_I2_to_M, rate_I1_to_R, rate_M_to_R)
    total_rate <- sum(Rate_all)
    
    # Gillespie algorithm logic
    delta_t <- rexp(1, rate = total_rate)
    
    index <- sample(1:7, size = 1, prob = Rate_all / total_rate)
    
    # Determine which event occurs
    if (index==1) {
      S <- S - 1
      E1 <- E1 + 1
    } else if (index==2) {
      E1 <- E1 - 1
      E2 <- E2 + 1
    } else if (index==3) {
      E2 <- E2 - 1
      I1 <- I1 + 1
    } else if (index==4) {
      E2 <- E2 - 1
      I2 <- I2 + 1
      Z_detected[length(Z_detected)+1] = time + delta_t
    } else if (index==5) {
      I2 <- I2 - 1
      M <- M + 1
    } else if (index==6) {
      I1 <- I1 - 1
      R <- R + 1
    } else if (index==7) {
      M <- M - 1
      R <- R + 1
    }
    
    if (Act_Status==0.5){
      Time_act<-floor(time)+1+Delay
      Act_Status<-0.75 # to avoid repeating give values to WR_mark and Time_act
    } else if (Act_Status==1.5){
      Time_deact<-floor(time)+1
      Act_Status<-1.75 # to avoid repeating give values to WR_mark and Time_act
    }
    
    # new time for next round
    time<-time + delta_t
    
    if (Act_Status==0.75){
      if (time>=Time_act & WR_T>l){
        l_1<-l+j
        Act_Status<-1
      }
    } else if (Act_Status==1.75){
      if (time>=Time_deact){
        l_1<-l
        Act_Status<-0
      }
    }
    
    
    
    if (time > 1){
      WR_1<-length(Z_detected[Z_detected>=(floor(time)-1) & Z_detected<floor(time)])
    }
    
    WR_2<-M
    WR_T<-WR_1+WR_2
    results <- rbind(results, c(time, S, E1, E2, I1, I2, M, R, WR_1, WR_2,WR_T,l_1,(1/gamma_WL)))
  }
  
  results<-data.frame(results)
  colnames(results)<-c("time", "S", "E1", "E2", "I1", "I2", "M", "R", "WR_1", "WR_2","WR_T","Capacity","isodelay")
  # Calculate final epidemic size
  FES <- N - results[nrow(results), "S"]
  Epistarttime <- min(results[results[, "I2"]>0, "time"])
  EpiEndtime<- results[nrow(results), "time"]
  if (Time_act>0) {
    if (Time_deact==0) {
      Time_deact <- (floor(EpiEndtime)+1)
    } else if (Time_deact>(floor(EpiEndtime)+1)) {
      Time_deact <- (floor(EpiEndtime)+1)
    }
  }
  
  df=data.frame(Time=c(0:(floor(EpiEndtime)+1)))
  df1<-data.frame(results)
  df1 <- df1[order(df1$time, decreasing=TRUE),]
  df1$time<-floor(df1$time)
  df1<-df1[!duplicated(df1$time),]
  df1 <- df1[order(df1$time, decreasing=FALSE),]
  ti<-match(df1$time, df$Time)
  df[,2:13]<-NA
  df[ti,]<-df1[,]
  colnames(df)<-colnames(df1)
  
  
  df<-df %>% 
    fill(S,E1,E2,I1,I2,M,R,WR_2,Capacity,isodelay)
  df[is.na(df[,"S"]),c("S","I1")]<-rep(c(N-5,5),
                                       each=sum(is.na(df[,8])))
  df[is.na(df)]<-0
  df$WR_T<-df$WR_1+df$WR_2
  
  # Return results
  return(list(results = results, Plotdf = df, FES = FES,
              Epistart=floor(Epistarttime), EpiEnd=floor(EpiEndtime)))
}

DTI_project3_once <- function(j, a1, N, R0, latent_period, infectious_period, p, l) {
  # Initialize compartments
  S <- N - 5
  I1 <- 5
  E1 <- E2 <- I2 <- M <- R <- 0
  
  # Set parameters
  sigma <- 1 / latent_period
  gamma_1 <- 1 / infectious_period
  beta <- R0 / infectious_period
  gamma_WL <- 1
  kappa_M <- 1 / 7
  
  # Initialize time and results
  time <- 0
  WR_1<-0
  WR_2<-M
  WR_T<-WR_1+WR_2
  l_1<-l #the original capacity
  Z_detected = NULL    # times of detected infectious
  results <- matrix(c(time, S, E1, E2, I1, I2, M, R, WR_1, WR_2, WR_T, l, 1/gamma_WL), ncol = 13, byrow = TRUE)
  Time_deact<-Time_act<-0
  # Activation of surge workforce:0 for not yet, 1 for act, 2 for deact
  Act_Status<-0
  
  # Perform simulation
  while (sum(results[nrow(results), 3:7]) > 0) {
    
    if (time>=7){
      ICR<-numeric(7)
      for (i in 1:7) {
        ICR[i]<-length(Z_detected[Z_detected>=(floor(time)-i) & Z_detected<(floor(time)-i+1)])
        v<-(ICR[1]-ICR[7])/7
      }
      if (Act_Status==0){
        if (v>0){
          Predicted_WR1<-ICR[1]*((1+v)^a1)
          Predicted_WR2_t<-numeric(length(max((a1-1/kappa_M),0):(a1-1)))
          for (i in max((a1-1/kappa_M),0):(a1-1)) {
            Predicted_WR2_t[i]<-ICR[1]*((1+v)^i)
          }
          Predicted_WR2<-sum(Predicted_WR2_t,na.rm = TRUE)+max(((1-kappa_M*a1)*M),0)
          Predicted_WR<-Predicted_WR1+Predicted_WR2
          if (Predicted_WR>=l){
            Act_Status<-0.5 # prepare for Activation (consider delay)
          }
        }
      }else if (Act_Status==1){
        if (v<0){
          if (WR_T<=(l*0.5)){
            Act_Status<-1.5
          }
        }
      }
    }
    
    if (WR_T <= l_1){
      gamma_WL<-1/1
    } else {
      gamma_WL<-1/(min(((1.2^(WR_T/l_1))+0.5*(WR_T/l_1-1)), infectious_period))
    }
    
    
    
    # Rates of transitions
    rate_S_to_E1 <- beta * (I1 + I2 ) * S / N
    rate_E1_to_E2 <- 2 * sigma * E1
    rate_E2_to_I1 <- 2 * sigma * (1 - p) * E2
    rate_E2_to_I2 <- 2 * sigma * p * E2
    rate_I2_to_M <- gamma_WL * I2
    rate_I1_to_R <- gamma_1 * I1
    rate_M_to_R <- kappa_M * M
    
    # Total rate
    Rate_all<-c(rate_S_to_E1, rate_E1_to_E2, rate_E2_to_I1, rate_E2_to_I2, 
                rate_I2_to_M, rate_I1_to_R, rate_M_to_R)
    total_rate <- sum(Rate_all)
    
    # Gillespie algorithm logic
    delta_t <- rexp(1, rate = total_rate)
    
    index <- sample(1:7, size = 1, prob = Rate_all / total_rate)
    
    # Determine which event occurs
    if (index==1) {
      S <- S - 1
      E1 <- E1 + 1
    } else if (index==2) {
      E1 <- E1 - 1
      E2 <- E2 + 1
    } else if (index==3) {
      E2 <- E2 - 1
      I1 <- I1 + 1
    } else if (index==4) {
      E2 <- E2 - 1
      I2 <- I2 + 1
      Z_detected[length(Z_detected)+1] = time + delta_t
    } else if (index==5) {
      I2 <- I2 - 1
      M <- M + 1
    } else if (index==6) {
      I1 <- I1 - 1
      R <- R + 1
    } else if (index==7) {
      M <- M - 1
      R <- R + 1
    }
    
    if (Act_Status==0.5){
      Time_act<-floor(time)+1+Delay
      Act_Status<-0.75 # to avoid repeating give values to WR_mark and Time_act
    } else if (Act_Status==1.5){
      Time_deact<-floor(time)+1
      Act_Status<-1.75 # to avoid repeating give values to WR_mark and Time_act
    }
    
    # new time for next round
    time<-time + delta_t
    
    if (Act_Status==0.75){
      if (time>=Time_act & WR_T>l){
        l_1<-l+j
        Act_Status<-1
      }
    } else if (Act_Status==1.75){
      if (time>=Time_deact){
        l_1<-l
        Act_Status<-2
      }
    }
    
    
    
    if (time > 1){
      WR_1<-length(Z_detected[Z_detected>=(floor(time)-1) & Z_detected<floor(time)])
    }
    
    WR_2<-M
    WR_T<-WR_1+WR_2
    results <- rbind(results, c(time, S, E1, E2, I1, I2, M, R, WR_1, WR_2,WR_T,l_1,(1/gamma_WL)))
  }
  
  results<-data.frame(results)
  colnames(results)<-c("time", "S", "E1", "E2", "I1", "I2", "M", "R", "WR_1", "WR_2","WR_T","Capacity","isodelay")
  # Calculate final epidemic size
  FES <- N - results[nrow(results), "S"]
  Epistarttime <- min(results[results[, "I2"]>0, "time"])
  EpiEndtime<- results[nrow(results), "time"]
  if (Time_act>0) {
    if (Time_deact==0) {
      Time_deact <- (floor(EpiEndtime)+1)
    } else if (Time_deact>(floor(EpiEndtime)+1)) {
      Time_deact <- (floor(EpiEndtime)+1)
    }
  }
  
  df=data.frame(Time=c(0:(floor(EpiEndtime)+1)))
  df1<-data.frame(results)
  df1 <- df1[order(df1$time, decreasing=TRUE),]
  df1$time<-floor(df1$time)
  df1<-df1[!duplicated(df1$time),]
  df1 <- df1[order(df1$time, decreasing=FALSE),]
  ti<-match(df1$time, df$Time)
  df[,2:13]<-NA
  df[ti,]<-df1[,]
  colnames(df)<-colnames(df1)
  
  
  df<-df %>% 
    fill(S,E1,E2,I1,I2,M,R,WR_2,Capacity,isodelay)
  df[is.na(df[,"S"]),c("S","I1")]<-rep(c(N-5,5),
                                       each=sum(is.na(df[,8])))
  df[is.na(df)]<-0
  df$WR_T<-df$WR_1+df$WR_2
  
  # Return results
  return(list(results = results, Plotdf = df, FES = FES,
              Epistart=floor(Epistarttime), EpiEnd=floor(EpiEndtime)))
}

DTI_p0 <- function(N, R0, latent_period, infectious_period, l) {
  # Initialize compartments
  S <- N - 5
  I1 <- 5
  E1 <- E2 <- I2 <- M <- R <- 0
  
  # Set parameters
  p0<-0
  sigma <- 1 / latent_period
  gamma_1 <- 1 / infectious_period
  beta <- R0 / infectious_period
  gamma_WL <- 1/1
  kappa_M <- 1/7
  
  # Initialize time and results
  time <- 0
  WR_1<-0
  WR_2<-M
  WR_T<-WR_1+WR_2
  Z_detected = NULL    # times of detected infectious
  results <- matrix(c(time, S, E1, E2, I1, I2, M, R, WR_1, WR_2, WR_T, l, 1/gamma_WL), ncol = 13, byrow = TRUE)
  
  # Perform simulation
  while (sum(results[nrow(results), 3:7]) > 0) {
    
    # Rates of transitions
    rate_S_to_E1 <- beta * (I1 + I2) * S / N
    rate_E1_to_E2 <- 2 * sigma * E1
    rate_E2_to_I1 <- 2 * sigma * (1 - p0) * E2
    rate_E2_to_I2 <- 2 * sigma * p0 * E2
    rate_I2_to_M <- gamma_WL * I2
    rate_I1_to_R <- gamma_1 * I1
    rate_M_to_R <- kappa_M * M
    
    # Total rate
    Rate_all<-c(rate_S_to_E1, rate_E1_to_E2, rate_E2_to_I1, rate_E2_to_I2, 
                rate_I2_to_M, rate_I1_to_R, rate_M_to_R)
    total_rate <- sum(Rate_all)
    
    # Gillespie algorithm logic
    delta_t <- rexp(1, rate = total_rate)
    
    index <- sample(1:7, size = 1, prob = Rate_all / total_rate)
    
    # Determine which event occurs
    if (index==1) {
      S <- S - 1
      E1 <- E1 + 1
    } else if (index==2) {
      E1 <- E1 - 1
      E2 <- E2 + 1
    } else if (index==3) {
      E2 <- E2 - 1
      I1 <- I1 + 1
    } else if (index==4) {
      E2 <- E2 - 1
      I2 <- I2 + 1
      Z_detected[length(Z_detected)+1] = time + delta_t
    } else if (index==5) {
      I2 <- I2 - 1
      M <- M + 1
    } else if (index==6) {
      I1 <- I1 - 1
      R <- R + 1
    } else if (index==7) {
      M <- M - 1
      R <- R + 1
    }
    
    
    # new time for next round
    time<-time + delta_t
    
    
    if (time > 1){
      WR_1<-length(Z_detected[Z_detected>=(floor(time)-1) & Z_detected<floor(time)])
    }
    
    WR_2<-M
    WR_T<-WR_1+WR_2
    results <- rbind(results, c(time, S, E1, E2, I1, I2, M, R, WR_1, WR_2,WR_T,l,(1/gamma_WL)))
  }
  
  results<-data.frame(results)
  colnames(results)<-c("time", "S", "E1", "E2", "I1", "I2", "M", "R", "WR_1", "WR_2","WR_T","Capacity","isodelay")
  # Calculate final epidemic size
  FES <- N - results[nrow(results), "S"]
  EpiEndtime<- results[nrow(results), "time"]
  
  df=data.frame(Time=c(0:(floor(EpiEndtime)+1)))
  df1<-data.frame(results)
  df1 <- df1[order(df1$time, decreasing=TRUE),]
  df1$time<-floor(df1$time)
  df1<-df1[!duplicated(df1$time),]
  df1 <- df1[order(df1$time, decreasing=FALSE),]
  ti<-match(df1$time, df$Time)
  df[,2:13]<-NA
  df[ti,]<-df1[,]
  colnames(df)<-colnames(df1)
  
  
  df<-df %>% 
    fill(S,E1,E2,I1,I2,M,R,WR_2,Capacity,isodelay)
  df[is.na(df[,"S"]),c("S","I1")]<-rep(c(N-5,5),
                                       each=sum(is.na(df[,8])))
  df[is.na(df)]<-0
  df$WR_T<-df$WR_1+df$WR_2
  
  # Return results
  return(list(results = results, Plotdf = df, FES = FES))
}




Model3plot_FN_multi<-function(j, a1, N, R0, latent_period, infectious_period, p, l) {
  WRdata<-NULL
  Capacitydata<-NULL
  Infectiousdata<-NULL
  FESdata<-NULL
  Casedata<-NULL
  for (i in 1:k) {
    set.seed(seeds[i])  # Use a specific random seed for reproducibility
    Sim_Data1<-DTI_project3_mulit(j, a1, N, R0, latent_period, infectious_period,p,l)
    WRdata<-cbind(WRdata, Sim_Data1$Plotdf$WR_T[1:500])
    Casedata<-cbind(Casedata, Sim_Data1$Plotdf$WR_1[1:500])
    Capacitydata<-cbind(Capacitydata, Sim_Data1$Plotdf$Capacity[1:500])
    InfectiousNum<-Sim_Data1$Plotdf$I1+Sim_Data1$Plotdf$I2
    Infectiousdata<-cbind(Infectiousdata, InfectiousNum[1:500])
    FESdata<-c(FESdata,Sim_Data1$FES)
    print(paste0("Seed=",seeds[i]))
  }
  
  WRdata[is.na(WRdata)]<-0
  Capacitydata[is.na(Capacitydata)]<-0
  Infectiousdata[is.na(Infectiousdata)]<-0
  Casedata[is.na(Casedata)]<-0
  
  return(list(WRdata = WRdata, Capacitydata = Capacitydata, 
              Infectiousdata = Infectiousdata, FESdata=FESdata, Casedata=Casedata))
}
Model3plot_FN_once<-function(j, a1, N, R0, latent_period, infectious_period, p, l) {
  WRdata<-NULL
  Capacitydata<-NULL
  Infectiousdata<-NULL
  FESdata<-NULL
  Casedata<-NULL
  for (i in 1:k) {
    set.seed(seeds[i])  # Use a specific random seed for reproducibility
    Sim_Data1<-DTI_project3_once(j, a1, N, R0, latent_period, infectious_period,p,l)
    WRdata<-cbind(WRdata, Sim_Data1$Plotdf$WR_T[1:500])
    Casedata<-cbind(Casedata, Sim_Data1$Plotdf$WR_1[1:500])
    Capacitydata<-cbind(Capacitydata, Sim_Data1$Plotdf$Capacity[1:500])
    InfectiousNum<-Sim_Data1$Plotdf$I1+Sim_Data1$Plotdf$I2
    Infectiousdata<-cbind(Infectiousdata, InfectiousNum[1:500])
    FESdata<-c(FESdata,Sim_Data1$FES)
    print(paste0("Seed=",seeds[i]))
  }
  
  WRdata[is.na(WRdata)]<-0
  Capacitydata[is.na(Capacitydata)]<-0
  Infectiousdata[is.na(Infectiousdata)]<-0
  Casedata[is.na(Casedata)]<-0
  
  return(list(WRdata = WRdata, Capacitydata = Capacitydata, 
              Infectiousdata = Infectiousdata, FESdata=FESdata, Casedata=Casedata))
}



#########activation once############
l<-10
j<-5
a1<-2
Testdata<-Model3plot_FN_once(j, a1, N, R0, latent_period, infectious_period, p, l)
WR_trajectory<-Testdata$WRdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][1]]
Infectious_trajectory<-Testdata$Infectiousdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][1]]
Capacity_trajectory<-Testdata$Capacitydata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][1]]
WRdata_all100<-matrix(nrow = 500, ncol = 2)
Infectiousdata_all100<-matrix(nrow = 500, ncol = 2)
for (i in 1:500) {
  WRdata_all100[i,1] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.25 ,na.rm = TRUE))
  WRdata_all100[i,2] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.75 ,na.rm = TRUE))
  
  Infectiousdata_all100[i,1] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.25 ,na.rm = TRUE))
  Infectiousdata_all100[i,2] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.75 ,na.rm = TRUE))
}

WR_trajectory<-data.frame(cbind(WR_trajectory,seq(1:500)))
Infectious_trajectory<-data.frame(cbind(Infectious_trajectory,seq(1:500)))
Capacity_trajectory<-data.frame(cbind(Capacity_trajectory,seq(1:500)))
WRdata_all100<-data.frame(cbind(WRdata_all100,seq(1:500)))
Infectiousdata_all100<-data.frame(cbind(Infectiousdata_all100,seq(1:500)))
colnames(WR_trajectory)<-c("Median","Time")
colnames(Infectious_trajectory)<-c("Median","Time")
colnames(Capacity_trajectory)<-c("Median","Time")
colnames(WRdata_all100)<-c("Q1", "Q3","Time")
colnames(Infectiousdata_all100)<-c("Q1", "Q3","Time")

WR_10traj<-NULL
Surge_data<-NULL
Case_10traj<-NULL
Infectious_10traj<-NULL
for (i in 1:10) {
  Surge_time<-(1:500)[Testdata$Capacitydata[,i]>l]
  Workload_Capacity<-Testdata$Capacitydata[,i][Testdata$Capacitydata[,i]>=l]
  Max_time<-max((1:500)[Testdata$Capacitydata[,i]>=l])
  Surge_start<-NULL
  Surge_end<-NULL
  
  for (z in Surge_time) {
    if (z<Max_time){
      if (Workload_Capacity[z]!=Workload_Capacity[z-1]){
        Surge_start<-c(Surge_start,z)
      }
      if (Workload_Capacity[z]!=Workload_Capacity[z+1]){
        Surge_end<-c(Surge_end,z+1)
      } 
    } else {
      if (Workload_Capacity[z]==Workload_Capacity[z-1]){
        Surge_end<-c(Surge_end,z+1)
      }
    }
  }
  Surge_data<-rbind(Surge_data,
                    cbind(Surge_start,Surge_end,rep(paste0("Simulation ",i),length(Surge_start))))
  WR_10traj<-rbind(WR_10traj,
                   cbind(Testdata$WRdata[,i],rep(paste0("Simulation ",i),500),(1:500)))
  Infectious_10traj<-rbind(Infectious_10traj,
                           cbind(Testdata$Infectiousdata[,i],rep(paste0("Simulation ",i),500),(1:500)))
  
}



WR_10traj<-data.frame(WR_10traj)
colnames(WR_10traj)<-c("WR","Sim","Time")
WR_10traj$WR<-as.numeric(WR_10traj$WR)
WR_10traj$Sim<-factor(WR_10traj$Sim, levels = c("Simulation 1","Simulation 2","Simulation 3","Simulation 4","Simulation 5",
                                                "Simulation 6","Simulation 7","Simulation 8","Simulation 9","Simulation 10"))
WR_10traj$Time<-as.numeric(WR_10traj$Time)

Surge_data<-data.frame(Surge_data)
colnames(Surge_data)<-c("Starttime","Endtime","Sim")
Surge_data$Starttime<-as.numeric(Surge_data$Starttime)
Surge_data$Endtime<-as.numeric(Surge_data$Endtime)
Surge_data$Sim<-factor(Surge_data$Sim, levels = c("Simulation 1","Simulation 2","Simulation 3","Simulation 4","Simulation 5",
                                                  "Simulation 6","Simulation 7","Simulation 8","Simulation 9","Simulation 10"))

Infectious_10traj<-data.frame(Infectious_10traj)
colnames(Infectious_10traj)<-c("Case","Sim","Time")
Infectious_10traj$Case<-as.numeric(Infectious_10traj$Case)
Infectious_10traj$Sim<-factor(Infectious_10traj$Sim, levels = c("Simulation 1","Simulation 2","Simulation 3","Simulation 4","Simulation 5",
                                                                "Simulation 6","Simulation 7","Simulation 8","Simulation 9","Simulation 10"))
Infectious_10traj$Time<-as.numeric(Infectious_10traj$Time)

Delay_data<-Surge_data
Delay_data$Endtime<-Surge_data$Starttime
Delay_data$Starttime<-Surge_data$Starttime-14

(p1<-ggplot()+
    facet_wrap(~Sim, nrow = 5)+
    geom_line(data=WR_10traj, aes(x=Time, y=WR))+
    geom_segment(data=Delay_data,
                 aes(x = Starttime, y = 60, xend = Endtime, yend = 60,linetype="Delay-to-activation"),
                 arrow = arrow(length = unit(0.1, "cm"), ends = "both"), size=0.7)+
    geom_segment(data=Surge_data,
                 aes(x = Starttime, y = 60, xend = Endtime, yend = 60, linetype="Active period"),
                 arrow = arrow(length = unit(0.1, "cm"), ends = "both"), size=0.7)+
    geom_hline(yintercept=10, color = "#e7298a",linewidth=2, linetype='dotted')+
    annotate("text", x = 240, y = 10, label = "Original workload capacity", 
             vjust = -0.5,size=6, color = "#e7298a")+
    xlim(0,300)+
    ylim(0,70)+
    ylab("Daily required workload")+
    theme_classic()+
    theme(legend.title=element_blank(),
          legend.position="top",
          text = element_text(size = 40),
          legend.text = element_text(size = 40),
          axis.text = element_text(size = 22),
          legend.key.size = unit(1.5, 'cm'),
          strip.text.x = element_text(size = 25)
    ))




Once_sim7_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 7",]
Once_sim7_Traj$Type<-rep("Single activation",500)
Once_sim9_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 9",]
Once_sim9_Traj$Type<-rep("Single activation",500)
Once_sim10_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 10",]
Once_sim10_Traj$Type<-rep("Single activation",500)
Once_sim3_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 3",]
Once_sim3_Traj$Type<-rep("Single activation",500)

Once_sim7_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 7",]
Once_sim7_Infectious$Type<-rep("Single activation",500)
Once_sim9_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 9",]
Once_sim9_Infectious$Type<-rep("Single activation",500)
Once_sim10_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 10",]
Once_sim10_Infectious$Type<-rep("Single activation",500)
Once_sim3_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 3",]
Once_sim3_Infectious$Type<-rep("Single activation",500)

#########activation mulitple times############
l<-10
j<-5
a1<-2
Testdata<-Model3plot_FN_multi(j, a1, N, R0, latent_period, infectious_period, p, l)
WR_trajectory<-Testdata$WRdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][1]]
Infectious_trajectory<-Testdata$Infectiousdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][1]]
Capacity_trajectory<-Testdata$Capacitydata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][1]]
WRdata_all100<-matrix(nrow = 500, ncol = 2)
Infectiousdata_all100<-matrix(nrow = 500, ncol = 2)
for (i in 1:500) {
  WRdata_all100[i,1] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.25 ,na.rm = TRUE))
  WRdata_all100[i,2] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.75 ,na.rm = TRUE))
  
  Infectiousdata_all100[i,1] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.25 ,na.rm = TRUE))
  Infectiousdata_all100[i,2] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.75 ,na.rm = TRUE))
}

WR_trajectory<-data.frame(cbind(WR_trajectory,seq(1:500)))
Infectious_trajectory<-data.frame(cbind(Infectious_trajectory,seq(1:500)))
Capacity_trajectory<-data.frame(cbind(Capacity_trajectory,seq(1:500)))
WRdata_all100<-data.frame(cbind(WRdata_all100,seq(1:500)))
Infectiousdata_all100<-data.frame(cbind(Infectiousdata_all100,seq(1:500)))
colnames(WR_trajectory)<-c("Median","Time")
colnames(Infectious_trajectory)<-c("Median","Time")
colnames(Capacity_trajectory)<-c("Median","Time")
colnames(WRdata_all100)<-c("Q1", "Q3","Time")
colnames(Infectiousdata_all100)<-c("Q1", "Q3","Time")

WR_10traj<-NULL
Surge_data<-NULL
Infectious_10traj<-NULL
for (i in 1:10) {
  Surge_time<-(1:500)[Testdata$Capacitydata[,i]>l]
  Workload_Capacity<-Testdata$Capacitydata[,i][Testdata$Capacitydata[,i]>=l]
  Max_time<-max((1:500)[Testdata$Capacitydata[,i]>=l])
  Surge_start<-NULL
  Surge_end<-NULL
  
  for (z in Surge_time) {
    if (z<Max_time){
      if (Workload_Capacity[z]!=Workload_Capacity[z-1]){
        Surge_start<-c(Surge_start,z)
      }
      if (Workload_Capacity[z]!=Workload_Capacity[z+1]){
        Surge_end<-c(Surge_end,z+1)
      } 
    } else {
      if (Workload_Capacity[z]==Workload_Capacity[z-1]){
        Surge_end<-c(Surge_end,z+1)
      }
    }
  }
  Surge_data<-rbind(Surge_data,
                    cbind(Surge_start,Surge_end,rep(paste0("Simulation ",i),length(Surge_start))))
  WR_10traj<-rbind(WR_10traj,
                   cbind(Testdata$WRdata[,i],rep(paste0("Simulation ",i),500),(1:500)))
  Infectious_10traj<-rbind(Infectious_10traj,
                           cbind(Testdata$Infectiousdata[,i],rep(paste0("Simulation ",i),500),(1:500)))
  
}



WR_10traj<-data.frame(WR_10traj)
colnames(WR_10traj)<-c("WR","Sim","Time")
WR_10traj$WR<-as.numeric(WR_10traj$WR)
WR_10traj$Sim<-factor(WR_10traj$Sim, levels = c("Simulation 1","Simulation 2","Simulation 3","Simulation 4","Simulation 5",
                                                "Simulation 6","Simulation 7","Simulation 8","Simulation 9","Simulation 10"))
WR_10traj$Time<-as.numeric(WR_10traj$Time)

Surge_data<-data.frame(Surge_data)
colnames(Surge_data)<-c("Starttime","Endtime","Sim")
Surge_data$Starttime<-as.numeric(Surge_data$Starttime)
Surge_data$Endtime<-as.numeric(Surge_data$Endtime)
Surge_data$Sim<-factor(Surge_data$Sim, levels = c("Simulation 1","Simulation 2","Simulation 3","Simulation 4","Simulation 5",
                                                  "Simulation 6","Simulation 7","Simulation 8","Simulation 9","Simulation 10"))
Infectious_10traj<-data.frame(Infectious_10traj)
colnames(Infectious_10traj)<-c("Case","Sim","Time")
Infectious_10traj$Case<-as.numeric(Infectious_10traj$Case)
Infectious_10traj$Sim<-factor(Infectious_10traj$Sim, levels = c("Simulation 1","Simulation 2","Simulation 3","Simulation 4","Simulation 5",
                                                                "Simulation 6","Simulation 7","Simulation 8","Simulation 9","Simulation 10"))
Infectious_10traj$Time<-as.numeric(Infectious_10traj$Time)


Delay_data<-Surge_data
Delay_data$Endtime<-Surge_data$Starttime
Delay_data$Starttime<-Surge_data$Starttime-14

(p3<-ggplot()+
    facet_wrap(~Sim, nrow = 5)+
    geom_line(data=WR_10traj, aes(x=Time, y=WR))+
    geom_segment(data=Delay_data,
                 aes(x = Starttime, y = 60, xend = Endtime, yend = 60,linetype="Delay-to-activation"),
                 arrow = arrow(length = unit(0.1, "cm"), ends = "both"), size=0.7)+
    geom_segment(data=Surge_data,
                 aes(x = Starttime, y = 60, xend = Endtime, yend = 60, linetype="Active period"),
                 arrow = arrow(length = unit(0.1, "cm"), ends = "both"), size=0.7)+
    geom_hline(yintercept=10, color = "#e7298a",linewidth=2, linetype='dotted')+
    annotate("text", x = 240, y = 10, label = "Original workload capacity", 
             vjust = -0.5,size=6, color = "#e7298a")+
    xlim(0,300)+
    ylim(0,70)+
    ylab("Daily required workload")+
    theme_classic()+
    theme(legend.title=element_blank(),
          legend.position="top",
          text = element_text(size = 40),
          legend.text = element_text(size = 40),
          axis.text = element_text(size = 22),
          legend.key.size = unit(1.5, 'cm'),
          strip.text.x = element_text(size = 25)
    ))



Multi_sim7_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 7",]
Multi_sim7_Traj$Type<-rep("Multi-activation",500)
Multi_sim9_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 9",]
Multi_sim9_Traj$Type<-rep("Multi-activation",500)
Multi_sim10_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 10",]
Multi_sim10_Traj$Type<-rep("Multi-activation",500)
Multi_sim3_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 3",]
Multi_sim3_Traj$Type<-rep("Multi-activation",500)

Multi_sim7_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 7",]
Multi_sim7_Infectious$Type<-rep("Multi-activation",500)
Multi_sim9_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 9",]
Multi_sim9_Infectious$Type<-rep("Multi-activation",500)
Multi_sim10_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 10",]
Multi_sim10_Infectious$Type<-rep("Multi-activation",500)
Multi_sim3_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 3",]
Multi_sim3_Infectious$Type<-rep("Multi-activation",500)


Surge_data_sim7<-Surge_data[Surge_data$Sim=="Simulation 7",]
Surge_data_sim9<-Surge_data[Surge_data$Sim=="Simulation 9",]
Surge_data_sim10<-Surge_data[Surge_data$Sim=="Simulation 10",]
Surge_data_sim3<-Surge_data[Surge_data$Sim=="Simulation 3",]


Delay_data_sim7<-Surge_data_sim7
Delay_data_sim9<-Surge_data_sim9
Delay_data_sim10<-Surge_data_sim10
Delay_data_sim3<-Surge_data_sim3

Delay_data_sim7$Endtime<-Delay_data_sim7$Starttime
Delay_data_sim9$Endtime<-Delay_data_sim9$Starttime
Delay_data_sim10$Endtime<-Delay_data_sim10$Starttime
Delay_data_sim3$Endtime<-Delay_data_sim3$Starttime

Delay_data_sim7$Starttime<-Delay_data_sim7$Starttime-14
Delay_data_sim9$Starttime<-Delay_data_sim9$Starttime-14
Delay_data_sim10$Starttime<-Delay_data_sim10$Starttime-14
Delay_data_sim3$Starttime<-Delay_data_sim3$Starttime-14


############No surge workforce########
l<-10
j<-0
a1<-2
Testdata<-Model3plot_FN_multi(j, a1, N, R0, latent_period, infectious_period, p, l)
WR_trajectory<-Testdata$WRdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][1]]
Infectious_trajectory<-Testdata$Infectiousdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][1]]
Capacity_trajectory<-Testdata$Capacitydata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][1]]
WRdata_all100<-matrix(nrow = 500, ncol = 2)
Infectiousdata_all100<-matrix(nrow = 500, ncol = 2)
for (i in 1:500) {
  WRdata_all100[i,1] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.25 ,na.rm = TRUE))
  WRdata_all100[i,2] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.75 ,na.rm = TRUE))
  
  Infectiousdata_all100[i,1] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.25 ,na.rm = TRUE))
  Infectiousdata_all100[i,2] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.75 ,na.rm = TRUE))
}

WR_trajectory<-data.frame(cbind(WR_trajectory,seq(1:500)))
Infectious_trajectory<-data.frame(cbind(Infectious_trajectory,seq(1:500)))
Capacity_trajectory<-data.frame(cbind(Capacity_trajectory,seq(1:500)))
WRdata_all100<-data.frame(cbind(WRdata_all100,seq(1:500)))
Infectiousdata_all100<-data.frame(cbind(Infectiousdata_all100,seq(1:500)))
colnames(WR_trajectory)<-c("Median","Time")
colnames(Infectious_trajectory)<-c("Median","Time")
colnames(Capacity_trajectory)<-c("Median","Time")
colnames(WRdata_all100)<-c("Q1", "Q3","Time")
colnames(Infectiousdata_all100)<-c("Q1", "Q3","Time")

WR_10traj<-NULL
Surge_data<-NULL
Infectious_10traj<-NULL
for (i in 1:10) {
  Surge_time<-(1:500)[Testdata$Capacitydata[,i]>l]
  Workload_Capacity<-Testdata$Capacitydata[,i][Testdata$Capacitydata[,i]>=l]
  Max_time<-max((1:500)[Testdata$Capacitydata[,i]>=l])
  Surge_start<-NULL
  Surge_end<-NULL
  
  for (z in Surge_time) {
    if (z<Max_time){
      if (Workload_Capacity[z]!=Workload_Capacity[z-1]){
        Surge_start<-c(Surge_start,z)
      }
      if (Workload_Capacity[z]!=Workload_Capacity[z+1]){
        Surge_end<-c(Surge_end,z+1)
      } 
    } else {
      if (Workload_Capacity[z]==Workload_Capacity[z-1]){
        Surge_end<-c(Surge_end,z+1)
      }
    }
  }
  Surge_data<-rbind(Surge_data,
                    cbind(Surge_start,Surge_end,rep(paste0("Simulation ",i),length(Surge_start))))
  WR_10traj<-rbind(WR_10traj,
                   cbind(Testdata$WRdata[,i],rep(paste0("Simulation ",i),500),(1:500)))
  Infectious_10traj<-rbind(Infectious_10traj,
                           cbind(Testdata$Infectiousdata[,i],rep(paste0("Simulation ",i),500),(1:500)))
  
}



WR_10traj<-data.frame(WR_10traj)
colnames(WR_10traj)<-c("WR","Sim","Time")
WR_10traj$WR<-as.numeric(WR_10traj$WR)
WR_10traj$Sim<-factor(WR_10traj$Sim, levels = c("Simulation 1","Simulation 2","Simulation 3","Simulation 4","Simulation 5",
                                                "Simulation 6","Simulation 7","Simulation 8","Simulation 9","Simulation 10"))
WR_10traj$Time<-as.numeric(WR_10traj$Time)

Surge_data<-data.frame(Surge_data)
colnames(Surge_data)<-c("Starttime","Endtime","Sim")
Surge_data$Starttime<-as.numeric(Surge_data$Starttime)
Surge_data$Endtime<-as.numeric(Surge_data$Endtime)
Surge_data$Sim<-factor(Surge_data$Sim, levels = c("Simulation 1","Simulation 2","Simulation 3","Simulation 4","Simulation 5",
                                                  "Simulation 6","Simulation 7","Simulation 8","Simulation 9","Simulation 10"))
Infectious_10traj<-data.frame(Infectious_10traj)
colnames(Infectious_10traj)<-c("Case","Sim","Time")
Infectious_10traj$Case<-as.numeric(Infectious_10traj$Case)
Infectious_10traj$Sim<-factor(Infectious_10traj$Sim, levels = c("Simulation 1","Simulation 2","Simulation 3","Simulation 4","Simulation 5",
                                                                "Simulation 6","Simulation 7","Simulation 8","Simulation 9","Simulation 10"))
Infectious_10traj$Time<-as.numeric(Infectious_10traj$Time)



Nosurge_sim7_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 7",]
Nosurge_sim7_Traj$Type<-rep("No surge workforce",500)
Nosurge_sim9_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 9",]
Nosurge_sim9_Traj$Type<-rep("No surge workforce",500)
Nosurge_sim10_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 10",]
Nosurge_sim10_Traj$Type<-rep("No surge workforce",500)
Nosurge_sim3_Traj<-WR_10traj[WR_10traj$Sim=="Simulation 3",]
Nosurge_sim3_Traj$Type<-rep("No surge workforce",500)

Nosurge_sim7_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 7",]
Nosurge_sim7_Infectious$Type<-rep("No surge workforce",500)
Nosurge_sim9_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 9",]
Nosurge_sim9_Infectious$Type<-rep("No surge workforce",500)
Nosurge_sim10_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 10",]
Nosurge_sim10_Infectious$Type<-rep("No surge workforce",500)
Nosurge_sim3_Infectious<-Infectious_10traj[Infectious_10traj$Sim=="Simulation 3",]
Nosurge_sim3_Infectious$Type<-rep("No surge workforce",500)


Sim7_Traj_all<-rbind(Multi_sim7_Traj,Once_sim7_Traj)
Sim7_Traj_all$Type<-factor(Sim7_Traj_all$Type, levels =  c("Single activation","Multi-activation"),
                           labels = c("System allowing a single activation","System allowing multiple activations"))
Sim9_Traj_all<-rbind(Multi_sim9_Traj,Once_sim9_Traj,Nosurge_sim9_Traj)
Sim9_Traj_all$Type<-factor(Sim9_Traj_all$Type, levels = c("Single activation","Multi-activation","No surge workforce"),
                           labels = c("System allowing a single activation","System allowing multiple activations","System without surge workforce"))

Sim10_Traj_all<-rbind(Multi_sim10_Traj,Once_sim10_Traj)
Sim10_Traj_all$Type<-factor(Sim10_Traj_all$Type, levels = c("Single activation","Multi-activation"),
                            labels = c("System allowing a single activation","System allowing multiple activations"))

Sim3_Traj_all<-rbind(Multi_sim3_Traj,Once_sim3_Traj)
Sim3_Traj_all$Type<-factor(Sim3_Traj_all$Type, levels = c("Single activation","Multi-activation"),
                           labels = c("System allowing a single activation","System allowing multiple activations"))

Sim7_Infectious_all<-rbind(Multi_sim7_Infectious,Once_sim7_Infectious,Nosurge_sim7_Infectious)
Sim7_Infectious_all$Type<-factor(Sim7_Infectious_all$Type, levels = c("Single activation","Multi-activation","No surge workforce"),
                                 labels = c("System allowing a single activation","System allowing multiple activations","System without surge workforce"))
Sim9_Infectious_all<-rbind(Multi_sim9_Infectious,Once_sim9_Infectious,Nosurge_sim9_Infectious)
Sim9_Infectious_all$Type<-factor(Sim9_Infectious_all$Type, levels = c("Single activation","Multi-activation","No surge workforce"),
                                 labels = c("System allowing a single activation","System allowing multiple activations","System without surge workforce"))
Sim10_Infectious_all<-rbind(Multi_sim10_Infectious,Once_sim10_Infectious,Nosurge_sim10_Infectious)
Sim10_Infectious_all$Type<-factor(Sim10_Infectious_all$Type, levels = c("Single activation","Multi-activation","No surge workforce"),
                                  labels = c("System allowing a single activation","System allowing multiple activations","System without surge workforce"))


cols <- c("#1b9e77", "#d95f02", "#7570b3")


Infectious_all_sim7_sim9<-rbind(Sim7_Infectious_all, Sim9_Infectious_all)
Surge_data_sim7_sim9<-rbind(Surge_data_sim7, Surge_data_sim9)
Delay_data_sim7_sim9<-rbind(Delay_data_sim7, Delay_data_sim9)
str(Infectious_all_sim7_sim9)
(p9<-ggplot()+
    facet_wrap(~Sim)+
    geom_line(data=Infectious_all_sim7_sim9, aes(x=Time, y=Case, color=Type), size=1)+
    geom_segment(data=Surge_data_sim7_sim9,
                 aes(x = Starttime, y = 90, xend = Endtime, yend = 90,linetype="Active period"),
                 arrow = arrow(length = unit(0.1, "cm"), ends = "both"), color="black", size=2)+
    geom_segment(data=Delay_data_sim7_sim9,
                 aes(x = Starttime, y = 90, xend = Endtime, yend = 90,linetype="Delay-to-activation"),
                 arrow = arrow(length = unit(0.1, "cm"), ends = "both"), color="black", size=1)+
    xlim(0,300)+
    ylim(0,90)+
    ylab("Infectious people in community")+
    scale_color_manual(values = cols)+
    theme_classic()+
    theme(legend.title=element_blank(),
          legend.position="top",
          text = element_text(size = 40),
          legend.text = element_text(size = 29),
          axis.text = element_text(size = 35),
          legend.key.size = unit(1.5, 'cm'))+
    guides(linetype=guide_legend(nrow=2,byrow=TRUE))+
    guides(color=guide_legend(nrow=3,byrow=TRUE)))





Traj_all_sim3710<-rbind(Sim3_Traj_all, Sim7_Traj_all, Sim10_Traj_all)
Surge_data_sim3710<-rbind(Surge_data_sim3, Surge_data_sim7, Surge_data_sim10)
Delay_data_sim3710<-rbind(Delay_data_sim3, Delay_data_sim7, Delay_data_sim10)
str(Traj_all_sim3710)

(p14<-ggplot()+
    facet_wrap(~Sim)+
    geom_line(data=Traj_all_sim3710, aes(x=Time, y=WR, color=Type), size=1)+
    geom_segment(data=Surge_data_sim3710,
                 aes(x = Starttime, y = 55, xend = Endtime, yend = 55,linetype="Active period"),
                 arrow = arrow(length = unit(0.1, "cm"), ends = "both"), color="black",size=2)+
    geom_segment(data=Delay_data_sim3710,
                 aes(x = Starttime, y = 55, xend = Endtime, yend = 55,linetype="Delay-to-activation"),
                 arrow = arrow(length = unit(0.1, "cm"), ends = "both"), color="black", size=1)+
    geom_hline(yintercept=10, color = "#e7298a",linewidth=2, linetype='dotted')+
    annotate("text", x = 230, y = 10, label = "Original workload capacity", 
             vjust = -0.5,size=9, color = "#e7298a")+
    xlim(0,300)+
    ylim(0,60)+
    ylab("Daily required workload")+
    scale_color_manual(values = cols)+
    theme_classic()+
    theme(legend.title=element_blank(),
          legend.position="top",
          text = element_text(size = 40),
          legend.text = element_text(size = 40),
          axis.text = element_text(size = 35),
          legend.key.size = unit(1.5, 'cm')
    )+    
    guides(linetype=guide_legend(nrow=2,byrow=TRUE))+
    guides(color=guide_legend(nrow=3,byrow=TRUE))
)


