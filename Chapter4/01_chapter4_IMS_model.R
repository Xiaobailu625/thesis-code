library(pso)
library(foreach)
library(doParallel)

#register it to be used by %dopar%
doParallel::registerDoParallel(cores = 64)

#check if it is registered (optional)
if (foreach::getDoParRegistered()){
  Errorind<-FALSE} else {
    Errorind<-"Error.1"
  }
print(Errorind)

# Function to generate j random seeds
generate_seeds <- function(j) {
  seeds <- as.integer(sample(1:1e6, j))
  return(seeds)
}

# model 2
IMS_model <- function(b, g, h, N, R0, latent_period, infectious_period, 
                      c_M, c_I3, c_I4, p, l) {
  # Initialize compartments
  S <- N - 5
  I1 <- 5
  E2 <- E1 <- I2 <- M <- I3 <- I4 <- R <- 0
  
  # Set parameters
  sigma <- 1 / latent_period
  gamma_1 <- 1 / infectious_period
  beta <- R0 / infectious_period
  gamma_2 <- 1
  gamma_3 <- 1 / (infectious_period - 1)
  kappa_M <- 1 / infectious_period
  
  # Initialize time and results
  time <- 0
  WR_1<-0
  WR_2<-M
  Z_detected = NULL    # times of detected infectious
  results <- matrix(c(time, S, E1, E2, I1, I2, M, I3, I4, R, WR_1, WR_2), ncol = 12, byrow = TRUE)
  
  # Perform simulation
  while (sum(results[nrow(results), 3:9]) > 0) {
    
    if (WR_1+WR_2 <= b*l){
      d_M<-1
      d_I3<-d_I4<-0
      nc_M<-1-c_M
      nc_I3<-1-c_I3
      nc_I4<-1-c_I4
    } else if (WR_1+WR_2 <= l){
      d_M<-g
      d_I3<-1-g
      d_I4<-0
      nc_M<-1-c_M
      nc_I3<-1-c_I3
      nc_I4<-1-c_I4
    } else {
      WA_1<-min(WR_1, l*(1-h))
      WIA_1<-l*(1-h)-WA_1
      WA_2<-min(WR_2, l*h)
      WIA_2<-l*h-WA_2
      d_M<-0
      if (WR_1!=0){
        d_I3<-(WA_1+WIA_2)/WR_1
      } else {d_I3<-1}
      d_I4<-1-d_I3
      if (WR_2!=0){
        nc_M<-1-(c_M*(WIA_1+WA_2)/WR_2+c_I3*(1-(WIA_1+WA_2)/WR_2))
      } else {nc_M<-1-c_M}
      nc_I3<-1-c_I3
      nc_I4<-1-c_I4
    }
    
    # Rates of transitions
    rate_S_to_E1 <- beta * (I1 + I2 + M * nc_M + I3 * nc_I3 + I4 * nc_I4) * S / N
    rate_E1_to_E2 <- 2 * sigma * E1
    rate_E2_to_I1 <- 2 * sigma * (1 - p) * E2
    rate_E2_to_I2 <- 2 * sigma * p * E2
    rate_I2_to_M <- d_M * gamma_2 * I2
    rate_I2_to_I3 <- d_I3 * gamma_2 * I2
    rate_I2_to_I4 <- d_I4 * gamma_2 * I2
    rate_I1_to_R <- gamma_1 * I1
    rate_M_to_R <- kappa_M * M
    rate_I3_to_R <- gamma_3 * I3
    rate_I4_to_R <- gamma_3 * I4
    
    # Total rate
    Rate_all<-c(rate_S_to_E1, rate_E1_to_E2, rate_E2_to_I1, rate_E2_to_I2, rate_I2_to_M,
                rate_I2_to_I3, rate_I2_to_I4, rate_I1_to_R, rate_M_to_R, rate_I3_to_R, rate_I4_to_R)
    total_rate <- sum(Rate_all)
    
    # Gillespie algorithm logic
    delta_t <- rexp(1, rate = total_rate)
    
    index <- sample(1:11, size = 1, prob = Rate_all / total_rate)
    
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
      I2 <- I2 - 1
      I3 <- I3 + 1
    } else if (index==7) {
      I2 <- I2 - 1
      I4 <- I4 + 1
    } else if (index==8) {
      I1 <- I1 - 1
      R <- R + 1
    } else if (index==9) {
      M <- M - 1
      R <- R + 1
    } else if (index==10) {
      I3 <- I3 - 1
      R <- R + 1
    } else if (index==11){
      I4 <- I4 - 1
      R <- R + 1
    }
    
    # Append results
    time<-time + delta_t
    
    if (time > 1){
      WR_1<-length(Z_detected[Z_detected>=(floor(time)-1) & Z_detected<floor(time)])
    }
    
    WR_2<-M
    
    results <- rbind(results, c(time, S, E1, E2, I1, I2, M, I3, I4, R, WR_1, WR_2))
  }
  
  results<-data.frame(results)
  colnames(results)<-c("time", "S", "E1", "E2", "I1", "I2", "M", "I3", "I4", "R", "WR_1", "WR_2")
  
  # Calculate final epidemic size
  FES <- N - results[nrow(results), "S"]
  Endtime<- results[nrow(results), "time"]
  
  # Return results
  return(list(results = results, FES = FES, Endtime=Endtime))
}

###### Objective function using multiple cores
Objective_func_mean <- function(x) { #k is simulation number
  b <- x[1]
  g <- x[2]
  h <- x[3]
  
  FES_values <- foreach(i=1:k, .combine='c') %dopar% {
    set.seed(seeds[i])  # Use a specific random seed for reproducibility
    simulation <- IMS_model(b, g, h, N, R0, latent_period, infectious_period, 
                            c_M, c_I3, c_I4, p, l)
    
    # Store FES in the result vector
    FES.i <- simulation$FES
    
    #returning output
    return(FES.i)
  }
  mean_FES <- mean(FES_values)
  # Return results
  return(mean_FES)
}

# Set fixed parameters
N <- 1000
p <- 0.9
c_I4 <- 0
latent_period<-3
infectious_period <- 5

k <- 20000
set.seed(20240121)
seeds <- generate_seeds(k)



##########Varying Basic reproduction number##########3
R0<-3
l <- 30
c_I3 <- 0.5
c_M <- 0.75

set.seed(20240121)
Test_1 <- psoptim(par = rep(NA,3), fn = function(x){Objective_func_mean(x)}, 
                    lower = rep(0,3), upper = rep(1,3), 
                    control = list(maxit = 50, s = 40))
  
print(Test_1)




R0<-3.5
l <- 30
c_I3 <- 0.5
c_M <- 0.75
set.seed(20240121)
Test_2 <- psoptim(par = rep(NA,3), fn = function(x){Objective_func_mean(x)}, 
                  lower = rep(0,3), upper = rep(1,3), 
                  control = list(maxit = 50, s = 40))

print(Test_2)



R0<-4
l <- 30
c_I3 <- 0.5
c_M <- 0.75
set.seed(20240121)
Test_3 <- psoptim(par = rep(NA,3), fn = function(x){Objective_func_mean(x)}, 
                  lower = rep(0,3), upper = rep(1,3), 
                  control = list(maxit = 50, s = 40))

print(Test_3)