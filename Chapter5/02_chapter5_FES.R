library(foreach)
library(doParallel)
library(tidyr)
library(ggplot2)
library(grid)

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
  for (i in 1:k) {
    set.seed(seeds[i])  # Use a specific random seed for reproducibility
    Sim_Data1<-DTI_project3_mulit(j, a1, N, R0, latent_period, infectious_period,p,l)
    WRdata<-cbind(WRdata, Sim_Data1$Plotdf$WR_T[1:500])
    Capacitydata<-cbind(Capacitydata, Sim_Data1$Plotdf$Capacity[1:500])
    InfectiousNum<-Sim_Data1$Plotdf$I1+Sim_Data1$Plotdf$I2
    Infectiousdata<-cbind(Infectiousdata, InfectiousNum[1:500])
    FESdata<-c(FESdata,Sim_Data1$FES)
    print(paste0("Seed=",seeds[i]))
  }
  
  WRdata[is.na(WRdata)]<-0
  Capacitydata[is.na(Capacitydata)]<-0
  Infectiousdata[is.na(Infectiousdata)]<-0
  
  return(list(WRdata = WRdata, Capacitydata = Capacitydata, 
              Infectiousdata = Infectiousdata, FESdata=FESdata))
}

Model3plot_FN_once<-function(j, a1, N, R0, latent_period, infectious_period, p, l) {
  WRdata<-NULL
  Capacitydata<-NULL
  Infectiousdata<-NULL
  FESdata<-NULL
  for (i in 1:k) {
    set.seed(seeds[i])  # Use a specific random seed for reproducibility
    Sim_Data1<-DTI_project3_once(j, a1, N, R0, latent_period, infectious_period,p,l)
    WRdata<-cbind(WRdata, Sim_Data1$Plotdf$WR_T[1:500])
    Capacitydata<-cbind(Capacitydata, Sim_Data1$Plotdf$Capacity[1:500])
    InfectiousNum<-Sim_Data1$Plotdf$I1+Sim_Data1$Plotdf$I2
    Infectiousdata<-cbind(Infectiousdata, InfectiousNum[1:500])
    FESdata<-c(FESdata,Sim_Data1$FES)
    print(paste0("Seed=",seeds[i]))
  }
  
  WRdata[is.na(WRdata)]<-0
  Capacitydata[is.na(Capacitydata)]<-0
  Infectiousdata[is.na(Infectiousdata)]<-0
  
  return(list(WRdata = WRdata, Capacitydata = Capacitydata, 
              Infectiousdata = Infectiousdata, FESdata=FESdata))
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


WR_trajectory_Compare<-NULL
WRdata_all100_Compare<-NULL
Infectious_trajectory_Compare<-NULL
Infectiousdata_all100_Compare<-NULL
FES_all100_Compare<-NULL
#########Surge workforce once######
l<-10
j<-5
a1<-2

Testdata<-Model3plot_FN_once(j, a1, N, R0, latent_period, infectious_period, p, l)
WR_trajectory<-Testdata$WRdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][2]]
Infectious_trajectory<-Testdata$Infectiousdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][2]]
Capacity_trajectory<-Testdata$Capacitydata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][2]]
WRdata_all100<-matrix(nrow = 500, ncol = 2)
Infectiousdata_all100<-matrix(nrow = 500, ncol = 2)
for (i in 1:500) {
  WRdata_all100[i,1] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.25 ,na.rm = TRUE))
  WRdata_all100[i,2] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.75 ,na.rm = TRUE))
  
  Infectiousdata_all100[i,1] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.25 ,na.rm = TRUE))
  Infectiousdata_all100[i,2] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.75 ,na.rm = TRUE))
}

WR_trajectory<-data.frame(cbind(WR_trajectory,seq(1:500),rep("Single activation of surge workforce",500)))
Infectious_trajectory<-data.frame(cbind(Infectious_trajectory,seq(1:500),rep("Single activation of surge workforce",500)))
Capacity_trajectory<-data.frame(cbind(Capacity_trajectory,seq(1:500),rep("Single activation of surge workforce",500)))
WRdata_all100<-data.frame(cbind(WRdata_all100,seq(1:500),rep("Single activation of surge workforce",500)))
Infectiousdata_all100<-data.frame(cbind(Infectiousdata_all100,seq(1:500),rep("Single activation of surge workforce",500)))
FES_all100<-data.frame(cbind(Testdata$FES,rep("Single activation of surge workforce",100)))

colnames(WR_trajectory)<-c("Median","Time","Type")
colnames(Infectious_trajectory)<-c("Median","Time","Type")
colnames(Capacity_trajectory)<-c("Median","Time","Type")
colnames(WRdata_all100)<-c("Q1", "Q3","Time","Type")
colnames(Infectiousdata_all100)<-c("Q1", "Q3","Time","Type")
colnames(FES_all100)<-c("FES","Type")

WR_trajectory_Compare<-rbind(WR_trajectory_Compare,WR_trajectory)
WRdata_all100_Compare<-rbind(WRdata_all100_Compare,WRdata_all100)
Infectious_trajectory_Compare<-rbind(Infectious_trajectory_Compare,Infectious_trajectory)
Infectiousdata_all100_Compare<-rbind(Infectiousdata_all100_Compare,Infectiousdata_all100)
FES_all100_Compare<-rbind(FES_all100_Compare,FES_all100)


#########Surge workforce more than once######
l<-10
j<-5
a1<-2

Testdata<-Model3plot_FN_multi(j, a1, N, R0, latent_period, infectious_period, p, l)
WR_trajectory<-Testdata$WRdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.18,type = 3)][1]]
Infectious_trajectory<-Testdata$Infectiousdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.18,type = 3)][1]]
Capacity_trajectory<-Testdata$Capacitydata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.18,type = 3)][1]]
WRdata_all100<-matrix(nrow = 500, ncol = 2)
Infectiousdata_all100<-matrix(nrow = 500, ncol = 2)
for (i in 1:500) {
  WRdata_all100[i,1] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.25 ,na.rm = TRUE))
  WRdata_all100[i,2] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.75 ,na.rm = TRUE))
  
  Infectiousdata_all100[i,1] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.25 ,na.rm = TRUE))
  Infectiousdata_all100[i,2] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.75 ,na.rm = TRUE))
}

WR_trajectory<-data.frame(cbind(WR_trajectory,seq(1:500),rep("Multi-activation of surge workforce",500)))
Infectious_trajectory<-data.frame(cbind(Infectious_trajectory,seq(1:500),rep("Multi-activation of surge workforce",500)))
Capacity_trajectory<-data.frame(cbind(Capacity_trajectory,seq(1:500),rep("Multi-activation of surge workforce",500)))
WRdata_all100<-data.frame(cbind(WRdata_all100,seq(1:500),rep("Multi-activation of surge workforce",500)))
Infectiousdata_all100<-data.frame(cbind(Infectiousdata_all100,seq(1:500),rep("Multi-activation of surge workforce",500)))
FES_all100<-data.frame(cbind(Testdata$FES,rep("Multi-activation of surge workforce",100)))

colnames(WR_trajectory)<-c("Median","Time","Type")
colnames(Infectious_trajectory)<-c("Median","Time","Type")
colnames(Capacity_trajectory)<-c("Median","Time","Type")
colnames(WRdata_all100)<-c("Q1", "Q3","Time","Type")
colnames(Infectiousdata_all100)<-c("Q1", "Q3","Time","Type")
colnames(FES_all100)<-c("FES","Type")

WR_trajectory_Compare<-rbind(WR_trajectory_Compare,WR_trajectory)
WRdata_all100_Compare<-rbind(WRdata_all100_Compare,WRdata_all100)
Infectious_trajectory_Compare<-rbind(Infectious_trajectory_Compare,Infectious_trajectory)
Infectiousdata_all100_Compare<-rbind(Infectiousdata_all100_Compare,Infectiousdata_all100)
FES_all100_Compare<-rbind(FES_all100_Compare,FES_all100)

#########No Surge workforce activated######
l<-10
j<-0
a1<-2

Testdata<-Model3plot_FN_multi(j, a1, N, R0, latent_period, infectious_period, p, l)
WR_trajectory<-Testdata$WRdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][2]]
Infectious_trajectory<-Testdata$Infectiousdata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][2]]
Capacity_trajectory<-Testdata$Capacitydata[,(1:100)[Testdata$FESdata==quantile(Testdata$FESdata,0.49,type = 3)][2]]
WRdata_all100<-matrix(nrow = 500, ncol = 2)
Infectiousdata_all100<-matrix(nrow = 500, ncol = 2)
for (i in 1:500) {
  WRdata_all100[i,1] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.25 ,na.rm = TRUE))
  WRdata_all100[i,2] <- as.numeric(quantile(Testdata$WRdata[i,],probs = 0.75 ,na.rm = TRUE))
  
  Infectiousdata_all100[i,1] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.25 ,na.rm = TRUE))
  Infectiousdata_all100[i,2] <- as.numeric(quantile(Testdata$Infectiousdata[i,],probs = 0.75 ,na.rm = TRUE))
}

WR_trajectory<-data.frame(cbind(WR_trajectory,seq(1:500),rep("No surge workforce",500)))
Infectious_trajectory<-data.frame(cbind(Infectious_trajectory,seq(1:500),rep("No surge workforce",500)))
Capacity_trajectory<-data.frame(cbind(Capacity_trajectory,seq(1:500),rep("No surge workforce",500)))
WRdata_all100<-data.frame(cbind(WRdata_all100,seq(1:500),rep("No surge workforce",500)))
Infectiousdata_all100<-data.frame(cbind(Infectiousdata_all100,seq(1:500),rep("No surge workforce",500)))
FES_all100<-data.frame(cbind(Testdata$FES,rep("No surge workforce",100)))

colnames(WR_trajectory)<-c("Median","Time","Type")
colnames(Infectious_trajectory)<-c("Median","Time","Type")
colnames(Capacity_trajectory)<-c("Median","Time","Type")
colnames(WRdata_all100)<-c("Q1", "Q3","Time","Type")
colnames(Infectiousdata_all100)<-c("Q1", "Q3","Time","Type")
colnames(FES_all100)<-c("FES","Type")

WR_trajectory_Compare<-rbind(WR_trajectory_Compare,WR_trajectory)
WRdata_all100_Compare<-rbind(WRdata_all100_Compare,WRdata_all100)
Infectious_trajectory_Compare<-rbind(Infectious_trajectory_Compare,Infectious_trajectory)
Infectiousdata_all100_Compare<-rbind(Infectiousdata_all100_Compare,Infectiousdata_all100)
FES_all100_Compare<-rbind(FES_all100_Compare,FES_all100)


WR_trajectory_Compare$Median<-as.numeric(WR_trajectory_Compare$Median)
WR_trajectory_Compare$Time<-as.numeric(WR_trajectory_Compare$Time)
WR_trajectory_Compare$Type<-factor(WR_trajectory_Compare$Type,
                                   levels = c("Single activation of surge workforce","Multi-activation of surge workforce", "No surge workforce" ),
                                   labels = c("System allowing a single activation","System allowing multiple activations", "System without surge workforce"))

WRdata_all100_Compare$Q1<-as.numeric(WRdata_all100_Compare$Q1)
WRdata_all100_Compare$Q3<-as.numeric(WRdata_all100_Compare$Q3)
WRdata_all100_Compare$Time<-as.numeric(WRdata_all100_Compare$Time)
WRdata_all100_Compare$Type<-factor(WRdata_all100_Compare$Type,
                                   levels = c("Single activation of surge workforce","Multi-activation of surge workforce", "No surge workforce" ),
                                   labels = c("System allowing a single activation","System allowing multiple activations", "System without surge workforce"))


Infectious_trajectory_Compare$Median<-as.numeric(Infectious_trajectory_Compare$Median)
Infectious_trajectory_Compare$Time<-as.numeric(Infectious_trajectory_Compare$Time)
Infectious_trajectory_Compare$Type<-factor(Infectious_trajectory_Compare$Type,
                                           levels = c("Single activation of surge workforce","Multi-activation of surge workforce", "No surge workforce" ),
                                           labels = c("System allowing a single activation","System allowing multiple activations", "System without surge workforce"))


Infectiousdata_all100_Compare$Q1<-as.numeric(Infectiousdata_all100_Compare$Q1)
Infectiousdata_all100_Compare$Q3<-as.numeric(Infectiousdata_all100_Compare$Q3)
Infectiousdata_all100_Compare$Time<-as.numeric(Infectiousdata_all100_Compare$Time)
Infectiousdata_all100_Compare$Type<-factor(Infectiousdata_all100_Compare$Type,
                                           levels = c("Single activation of surge workforce","Multi-activation of surge workforce", "No surge workforce" ),
                                           labels = c("System allowing a single activation","System allowing multiple activations", "System without surge workforce"))

FES_all100_Compare$FES<-as.numeric(FES_all100_Compare$FES)
FES_all100_Compare$Type<-factor(FES_all100_Compare$Type,
                                levels = c("Single activation of surge workforce","Multi-activation of surge workforce", "No surge workforce" ),
                                labels = c("System allowing a single activation","System allowing multiple activations", "System without surge workforce"))




(p2 <- ggplot(data = FES_all100_Compare, aes(x = FES, color = Type, fill = Type)) + 
    geom_density(alpha = 0.3, linewidth = 1) +
    xlab("Final epidemic size") +
    ylab("Probability density") +
    xlim(0, 900) +
    scale_fill_brewer(palette = "Dark2") +
    scale_color_brewer(palette = "Dark2") +
    theme_classic() +
    theme(
      legend.title = element_blank(),
      legend.position = c(0.35, 0.90),
      legend.background = element_rect(fill = 'transparent'),
      text = element_text(size = 40),
      legend.text = element_text(size = 31),
      axis.text = element_text(size = 30),
      legend.key.size = unit(1, 'cm')
    ))

(p3<-ggplot(data = FES_part_Compare, aes(x=FES, color=Type, fill=Type)) + 
    geom_histogram(aes(y=..density..), alpha=0.4, 
                   position="identity")+
    xlab("Final epidemic size")+ylab("Density")+
    xlim(0,900)+
    scale_fill_brewer(palette = "Dark2")+
    scale_color_brewer(palette = "Dark2")+
    theme_classic()+
    theme(legend.title = element_blank(),
          legend.position=c(0.35,0.90),
          legend.background = element_rect(fill='transparent'),
          text = element_text(size = 40),
          legend.text = element_text(size = 33),
          axis.text = element_text(size = 30),
          legend.key.size = unit(1, 'cm')
    ))




