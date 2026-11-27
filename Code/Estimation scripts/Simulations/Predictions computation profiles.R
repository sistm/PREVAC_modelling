library(tidyverse)
library(deSolve)
library(doParallel)
library(foreach)

setwd("/home/rstudio/PREVAC Antibody Modelling")

# 1. Initialisation du cluster
n_cores <- parallel::detectCores() - 1
cl <- makeCluster(n_cores)
registerDoParallel(cl)


#### Individual Prediction ####
T0 <- 0     # Initial time of data simulation
dt_ode <- 0.1  # resolution time used inside ode resolution function
dt_data <- 2  # Time interval for recorded data
Tf <- 1866 # Final time of ode resolution
#Times_ode <- seq(T0,Tf,by=dt_ode)
#Times_data <- seq(T0,Tf,by=dt_data)
# Times_ode <- c(0:101,seq(101,366,5))
# Times_data <- c(0:101,seq(101,366,5))
Times_ode <- c(seq(0,101,5),seq(101,365,15),seq(366,1866,300))
Times_data <- c(seq(0,101,5),seq(101,365,15),seq(366,1866,300))
npat = 1976*2

Params <- read.csv("Code/Estimation scripts/Simulations/Simulated trials.csv")
Params <- Params %>% arrange(trial,individual,Strategy) %>% mutate(id = row_number())
Patients <- unique(Params$id)

# Definition of new operator: not in
'%notin%' <- Negate('%in%') 


Replicative_Model <- function(t,state,parameters){
  
  boost <- parameters$t_boost
  ab0 <- parameters$ab_baseline
  if (t < boost) {
    ti = t
    delta_Vi = parameters$delta_V1
    delta_Si = parameters$delta_S1
    k_Si = parameters$k_S1
    k_Li = parameters$k_L1
  }else{
    ti = t - boost
    delta_Vi = parameters$delta_V2
    delta_Si = parameters$delta_S2
    k_Si = parameters$k_S2
    k_Li = parameters$k_L2
  }
  with(as.list(c(state,parameters)),{
    dA <- (1 * exp(-delta_Vi*ti)) - delta_Vi* A
    dS <- k_Si * A - delta_Si * S
    dL <- k_Li * A - delta_L * L
    dAb <- nu * (L+S) - delta_Ab * Ab
    list(c(dA,dS,dL,dAb))
  })
}

Init_conditions_function <- function(params,t){
  
  A_0 = 1
  S_0 = 0
  L_0 = (params$delta_Ab * params$ab0_L0)/params$nu
  Ab_0 = params$ab_baseline
  
  state <-c(A=A_0, S=S_0, L=L_0, Ab=Ab_0)
  return(state)
}

Init_conditions <- as.data.frame(matrix(NA,ncol=5,nrow=length(Patients)))
colnames(Init_conditions) <- c("id","A","S","L","Ab")

Temporal_dynamics <- as.data.frame(matrix(NA,ncol=6,nrow=0))
colnames(Temporal_dynamics) <- c("id","time","A","S","L","Ab")

length(Patients)

chunk_id <- 1

for(pat in 1:length(Patients)){
  
  params <- Params[pat,]
  print(pat)
  print(params)
  
  # Simulation of intial conditions
  state_pat <- Init_conditions_function(params,Times_ode[1])
  # Data simulation with ode
  out <- as.data.frame(lsoda(y=state_pat,times=Times_ode,func=Replicative_Model,parms=params,atol=1e-8,rtol=1e-6))
  # Addition of results based on ode results
  
  # Selection of data we want to record
  Dynamics <- out[which(out$time %in% Times_data),]
  
  # Merge of results
  Init_conditions$id[pat] <- Patients[pat]
  Init_conditions[pat,2:ncol(Init_conditions)] <- state_pat
  if (pat %% npat ==0) {
    
    Temporal_dynamics <- rbind(Temporal_dynamics,
                               cbind(id=rep(Patients[pat],nrow(Dynamics)),
                                     Dynamics[,c("time","A","S","L","Ab")],stringsAsFactors=FALSE))
    print(dim(Temporal_dynamics))
    
    filename = paste0("Code/Estimation scripts/Simulations/Predictions/Simulated predictions chunk ",chunk_id,".csv")
    print("Data saved")
    write.csv(Temporal_dynamics, file = filename)
    
    chunk_id <- chunk_id + 1
    print("chunk_id increased")
    
    Temporal_dynamics <- as.data.frame(matrix(NA,ncol=6,nrow=0))
    colnames(Temporal_dynamics) <- c("id","time","A","S","L","Ab")
    print("Temporal_dynamics reset")
    print(Temporal_dynamics)
    
  }else {
    
    Temporal_dynamics <- rbind(Temporal_dynamics,
                               cbind(id=rep(Patients[pat],nrow(Dynamics)),
                                     Dynamics[,c("time","A","S","L","Ab")],stringsAsFactors=FALSE))
    print(dim(Temporal_dynamics))
  }
  
}


stopCluster(cl)

