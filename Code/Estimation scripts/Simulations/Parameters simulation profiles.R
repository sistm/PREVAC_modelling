library(plyr)
library(tidyverse)
library(mvtnorm)
library(deSolve)

setwd("/home/rstudio/PREVAC Antibody Modelling")

library(lixoftConnectors) 
initializeLixoftConnectors(software = "monolix", path = "/usr/local/Lixoft/MonolixSuite2024R1/")

n_trials <- 400
n_patients <- 2000

#### Covariates Profiles ####
loadProject("Output/Models/Final/rVSV Pooled.mlxtran")
Boost_Baseline_rVSV <- read.csv("Datasets/PREVAC_UP_rVSV.csv") %>% select(time_boost, patid, ab_baseline,ab0_L0) %>% unique() %>%
  filter(time_boost!=".") %>% rename(t_boost=time_boost) %>%
  mutate(t_boost = as.double(t_boost),
         ab_baseline = as.double(ab_baseline),
         ab0_L0 = as.double(ab0_L0)) %>%
  select(-patid)

Cov_rVSV <- getCovariateInformation()$covariate %>% select(age_class,countryid,sex,cov_ab0_yn) %>% cbind(Boost_Baseline_rVSV) %>% mutate(Strategy = ifelse(t_boost==10000,0,1))

loadProject("Output/Models/Final/Ad26_MVA.mlxtran")

Boost_Baseline_Ad26 <- read.csv("Datasets/PREVAC_UP_Ad26_MVA.csv") %>% select(time_boost, patid, ab_baseline,ab0_L0) %>% unique() %>%
  filter(time_boost!=".") %>% rename(t_boost=time_boost) %>%
  mutate(t_boost = as.double(t_boost),
         ab_baseline = as.double(ab_baseline),
         ab0_L0 = as.double(ab0_L0)) %>%
  select(-patid)

Cov_Ad26 <- getCovariateInformation()$covariate %>% select(age_class,countryid,sex,cov_ab0_yn) %>% cbind(Boost_Baseline_Ad26) %>% mutate(Strategy = 2)

Cov_all <- rbind(Cov_rVSV, Cov_Ad26) %>% mutate(ID = row_number())

Formatage_cumul <- function(df){
  # Identify the column that is NOT 'N' or 'Proportion'
  other_cols <- setdiff(names(df), c("N", "Proportion"))
  
  if (length(other_cols) != 1) {
    stop("Expected exactly one column other than 'N' and 'prop'.")
  }
  df %>% mutate(covariate = names(df[,1])) %>% rename(modality := !!sym(other_cols))
}

Distrib_compute <- function(df1) {Distrib_Age <-group_by(df1, age_class) %>% summarise(N = n()) %>% 
  ungroup() %>% 
  mutate(Proportion = N/sum(N))
Distrib_Country <- group_by(df1, countryid) %>% summarise(N = n()) %>% 
  ungroup() %>% 
  mutate(Proportion = N/sum(N))
Distrib_Sex <- group_by(df1, sex) %>% summarise(N = n()) %>% 
  ungroup() %>% 
  mutate(Proportion = N/sum(N))
Distrib_CovAb0 <- group_by(df1, cov_ab0_yn) %>% summarise(N = n()) %>% 
  ungroup() %>% 
  mutate(Proportion = N/sum(N))
Distrib_Strategy <- group_by(df1, Strategy) %>% summarise(N = n()) %>% 
  ungroup() %>% 
  mutate(Proportion = N/sum(N))
Distrib_t_boost <- filter(df1,t_boost != 10000) %>% summarise(mean_boost = mean(t_boost), sd_boost = sd(t_boost))
Distrib_Ab0_1 <- filter(df1,cov_ab0_yn == 1) %>% summarise(mean_Ab0 = mean(log10(ab_baseline)), sd_Ab0 = sd(log10(ab_baseline)))
Distrib_Ab0_0 <- filter(df1,cov_ab0_yn == 0) %>% summarise(mean_Ab0 = mean(log10(ab_baseline)), sd_Ab0 = sd(log10(ab_baseline)))

Distrib_cat <- Formatage_cumul(Distrib_Age) %>% 
  rbind(Formatage_cumul(Distrib_Country)) %>% 
  rbind(Formatage_cumul(Distrib_Sex)) %>% 
  rbind(Formatage_cumul(Distrib_Strategy)) %>% 
  rbind(Formatage_cumul(Distrib_CovAb0)) %>% 
  select(-N)
return(Distrib_cat)
}

Distrib_compute(Cov_rVSV) %>% 
  full_join(Distrib_compute(Cov_Ad26), by = c("covariate","modality"))

Distrib_Age <-group_by(Cov_all, age_class) %>% summarise(N = n()) %>% 
  ungroup() %>% 
  mutate(Proportion = N/sum(N))
Distrib_Country <- group_by(Cov_all, countryid) %>% summarise(N = n()) %>% 
  ungroup() %>% 
  mutate(Proportion = N/sum(N))
Distrib_Sex <- group_by(Cov_all, sex) %>% summarise(N = n()) %>% 
  ungroup() %>% 
  mutate(Proportion = N/sum(N))
Distrib_CovAb0 <- group_by(Cov_all, cov_ab0_yn) %>% summarise(N = n()) %>% 
  ungroup() %>% 
  mutate(Proportion = N/sum(N))
Distrib_Strategy <- group_by(Cov_rVSV, Strategy) %>% summarise(N = n()) %>% 
  ungroup() %>% 
  mutate(Proportion = N/sum(N))
Distrib_t_boost <- filter(Cov_all,t_boost != 10000) %>% summarise(mean_boost = mean(t_boost), sd_boost = sd(t_boost))
Distrib_Ab0_1 <- filter(Cov_all,cov_ab0_yn == 1) %>% summarise(mean_Ab0 = mean(log10(ab_baseline)), sd_Ab0 = sd(log10(ab_baseline)))
Distrib_Ab0_0 <- filter(Cov_all,cov_ab0_yn == 0) %>% summarise(mean_Ab0 = mean(log10(ab_baseline)), sd_Ab0 = sd(log10(ab_baseline)))

Distrib_cat <- Formatage_cumul(Distrib_Age) %>% 
  rbind(Formatage_cumul(Distrib_Country)) %>% 
  rbind(Formatage_cumul(Distrib_Sex)) %>% 
  rbind(Formatage_cumul(Distrib_Strategy)) %>% 
  rbind(Formatage_cumul(Distrib_CovAb0)) %>% 
  select(-N)

Simulation_database_Function <- function(n_patients){
  nb_ind = n_patients
  simulated_individuals <- data.frame(age_class = sample(Distrib_Age$age_class, size = nb_ind, replace = T, prob = Distrib_Age$Proportion),
                                      countryid = sample(Distrib_Country$countryid, size = nb_ind, replace = T, prob = Distrib_Country$Proportion),
                                      sex = sample(Distrib_Sex$sex, size = nb_ind, replace = T, prob = Distrib_Sex$Proportion),
                                      cov_ab0_yn = sample(Distrib_CovAb0$cov_ab0_yn, size = nb_ind, replace = T, prob = Distrib_CovAb0$Proportion),
                                      Strategy = sample(Distrib_Strategy$Strategy, size = nb_ind, replace = T, prob = Distrib_Strategy$Proportion)) %>% 
    mutate(t_boost = round(ifelse(Strategy== 0, 10000, rnorm(nb_ind, mean = Distrib_t_boost$mean_boost, sd= Distrib_t_boost$sd_boost))),
           ab_baseline = ifelse(cov_ab0_yn == 0, 
                                10^(rnorm(nb_ind, mean = Distrib_Ab0_0$mean_Ab0, sd = Distrib_Ab0_0$sd_Ab0)), 
                                10^(rnorm(nb_ind, mean = Distrib_Ab0_1$mean_Ab0, sd = Distrib_Ab0_1$sd_Ab0))))
  
  return(simulated_individuals)
}

Check_Distrib_Pop <- function(df){
  df %>% pivot_longer(cols = c("age_class","countryid","sex","cov_ab0_yn","Strategy"),
                   names_to = "covariate",
                   values_to = "modality") %>% 
    group_by(trial,covariate,modality) %>% 
    summarise(n = n(), .groups = "drop_last") %>%
    mutate(prop = n / sum(n)) %>%
    ungroup() %>% 
    select(-n) %>% 
    group_by(covariate, modality) %>% 
    summarise(Mean = mean(prop),
              sd = sd(prop),
              IC95_low = Mean - 1.96*sd,
              IC95_high = Mean + 1.96*sd) %>% 
    full_join(Distrib_cat, by = c("covariate", "modality")) %>% 
    mutate(Check = ifelse(Proportion >= IC95_low & Proportion <= IC95_high, "OK", "NO"))
}

#### rVSV trials simulation ####

print("rVSV trials simulation")

loadProject("Output/Models/Final/rVSV Pooled.mlxtran")

# Loading parameters

covarianceEstimatesSA <- read.csv("Output/Models/Final/rVSV Pooled/FisherInformation/covarianceEstimatesSA.txt", header=FALSE)

Pop_rVSV <- getEstimatedPopulationParameters()
Pop_rVSV["log_k_S1_pop"] <- log(Pop_rVSV["k_S1_pop"])
Pop_rVSV["log_k_S2_pop"] <- log(Pop_rVSV["k_S2_pop"])
Pop_rVSV["log_k_L1_pop"] <- log(Pop_rVSV["k_L1_pop"])
Pop_rVSV["log_k_L2_pop"] <- log(Pop_rVSV["k_L2_pop"])

mean_rVSV <- Pop_rVSV[c("log_k_S1_pop","log_k_S2_pop","log_k_L1_pop","beta_k_L1_sex_2","log_k_L2_pop",
                   "beta_v_age_class_2","beta_v_age_class_3","beta_v_age_class_4","beta_v_countryid_2","beta_v_countryid_3","beta_v_countryid_5",
                   "omega_k_S1","omega_k_S2","omega_k_L1","omega_v","a")] 

sigma_rVSV <- apply(as.matrix(covarianceEstimatesSA)[,2:17], c(1, 2), function(x) as.numeric(x))

n_rVSV <- length(Cov_rVSV[,1])

eigen(sigma_rVSV, symmetric = T)
trials_rVSV <- rmvnorm(n=n_trials, mean=mean_rVSV, sigma= sigma_rVSV)
trials_rVSV[1,] <- mean_rVSV
print(trials_rVSV)

print("Sampling rVSV random effects")

for (id in 1:length(trials_rVSV[,1])) {
  print(paste0("Trial n°",id))
  print("Population values")
  print(trials_rVSV[id,])
  
  sigma_id <- diag(trials_rVSV[id,c("omega_k_S1","omega_k_S2","omega_k_L1","omega_v")])^2
  print("Random effects matrix")
  print(sigma_id)
  
  print("Sample")
  SimPat_rVSV <- Simulation_database_Function(n_rVSV) %>% mutate(ab0_L0 = ifelse(ab_baseline<=66.96,0,ab_baseline))
  
  print(SimPat_rVSV)
  
  print("Random effects")
  SimRandom_rVSV_id <- rmvnorm(n=n_rVSV, mean = c("eta_k_S1"= 0,"eta_k_S2"= 0,"eta_k_L1"= 0,"eta_v"= 0), sigma = sigma_id)
  # SimRandom_rVSV_id <- data.frame("eta_k_S1"= 0,"eta_k_S2"= 0,"eta_k_L1"= 0,"eta_v"= 0)
  print(SimRandom_rVSV_id)
  
  if (exists("SimRandom_rVSV")) {
    SimRandom_rVSV_id2 <- cbind(SimRandom_rVSV_id, trial = id, individual = 1:n_rVSV, SimPat_rVSV )
    SimRandom_rVSV <- rbind(SimRandom_rVSV, SimRandom_rVSV_id2)
  } else {
    SimRandom_rVSV <- cbind(SimRandom_rVSV_id, trial = id, individual = 1:n_rVSV, SimPat_rVSV  )
  }
  print(" ")
  print(" ")
  print(" ")
}

print("Individual parameter formula: log(k_i)=log(k) + eta_k + beta_cov * Cov")

trials_rVSV2 <- cbind(trials_rVSV, trial = 1:n_trials)

IndivParam_rVSV <- left_join(as.data.frame(SimRandom_rVSV), as.data.frame(trials_rVSV2), by="trial") %>% 
  mutate(beta_k_L1 = ifelse(sex == 2, beta_k_L1_sex_2,0),
         beta_v_age = case_match(age_class,
                                 1 ~ 0,
                                 2 ~ beta_v_age_class_2,
                                 3 ~ beta_v_age_class_3,
                                 4 ~ beta_v_age_class_4),
         beta_v_country = case_match(countryid,
                                     1 ~ 0,
                                     2 ~ beta_v_countryid_2,
                                     3 ~ beta_v_countryid_3,
                                     5 ~ beta_v_countryid_5),
         log_k_S1 = log_k_S1_pop + eta_k_S1,
         log_k_S2 = log_k_S2_pop + eta_k_S2,
         log_k_L1 = log_k_L1_pop + eta_k_L1 + beta_k_L1,
         log_v = log(1) + eta_v + beta_v_age + beta_v_country) %>% 
  mutate(k_S1 = exp(log_k_S1),
         k_S2 = exp(log_k_S2),
         k_L1 = exp(log_k_L1),
         k_L2 = exp(log_k_L2_pop),
         v = exp(log_v)) %>% 
  select(k_S1,k_S2,k_L1,k_L2,v,t_boost,trial,individual,ab_baseline,ab0_L0, age_class, countryid, sex, cov_ab0_yn)

PopParam_rVSV <- as.data.frame(as.list(Pop_rVSV)) %>% select(delta_V1 = delta_V1_pop,
                                            delta_V2 = delta_V2_pop,
                                            delta_S1 = delta_S_pop,
                                            delta_S2 = delta_S_pop,
                                            delta_L = delta_L_pop,
                                            delta_Ab = delta_Ab_pop)
Params_rVSV <- cbind(IndivParam_rVSV,PopParam_rVSV) %>% rename(nu = v) %>% 
  mutate(Strategy = ifelse(t_boost == 10000,0,1))

Check_Distrib_Pop(Params_rVSV) 


#### Ad26 - MVA trials simulation ####

print("Ad26 - MAV trials simulation")

loadProject("Output/Models/Final/Ad26_MVA.mlxtran")

# Loading parameters
covarianceEstimatesSA_Ad26 <- read.csv("Output/Models/Final/Ad26_MVA/FisherInformation/covarianceEstimatesSA.txt", header=FALSE)

Pop_Ad26 <- getEstimatedPopulationParameters()
Pop_Ad26["log_k_S1_pop"] <- log(Pop_Ad26["k_S1_pop"])
Pop_Ad26["log_k_S2_pop"] <- log(Pop_Ad26["k_S2_pop"])
Pop_Ad26["log_k_L1_pop"] <- log(Pop_Ad26["k_L1_pop"])
Pop_Ad26["log_k_L2_pop"] <- log(Pop_Ad26["k_L2_pop"])

mean_Ad26 <- Pop_Ad26[c("log_k_S1_pop","log_k_S2_pop",
                        "beta_k_S2_age_class_2","beta_k_S2_age_class_3","beta_k_S2_age_class_4",
                        "log_k_L1_pop","log_k_L2_pop",
                        "beta_v_age_class_2","beta_v_age_class_3","beta_v_age_class_4","beta_v_countryid_2","beta_v_countryid_3","beta_v_countryid_5",
                        "omega_k_S1","omega_k_S2","omega_k_L1","omega_v","a")]

sigma_Ad26 <- apply(as.matrix(covarianceEstimatesSA_Ad26)[,2:19], c(1, 2), function(x) as.numeric(x))

n_Ad26 <- length(Cov_Ad26[,1])

eigen(sigma_Ad26, symmetric = T)
trials_Ad26 <- rmvnorm(n=n_trials, mean=mean_Ad26, sigma= sigma_Ad26)
trials_Ad26[1,] <- mean_Ad26
print(trials_Ad26)


print("Sampling Ad26 - MVA random effects")

for (id in 1:length(trials_Ad26[,1])) {
  print(paste0("Trial n°",id))
  print("")
  print("Population values")
  print(trials_Ad26[id,])
  
  sigma_id <- diag(trials_Ad26[id,c("omega_k_S1","omega_k_S2","omega_k_L1","omega_v")])^2
  print("Random effects matrix")
  print(sigma_id)
  
  print("Sample")
  SimPat_Ad26 <- Simulation_database_Function(n_Ad26) %>% 
    mutate(Stragey = 2,
           ab0_L0 = ifelse(ab_baseline<=66.96,0,ab_baseline),
           t_boost = rnorm(n_Ad26, mean = Distrib_t_boost$mean_boost, sd= Distrib_t_boost$sd_boost))
  
  print(SimPat_Ad26)
  
  print("Random effects")
  SimRandom_Ad26_id <- rmvnorm(n=n_Ad26, mean = c("eta_k_S1"= 0,"eta_k_S2"= 0,"eta_k_L1"= 0,"eta_v"= 0), sigma = sigma_id)
  # SimRandom_Ad26_id <- data.frame("eta_k_S1"= 0,"eta_k_S2"= 0,"eta_k_L1"= 0,"eta_v"= 0)
  print(SimRandom_Ad26_id)
  
  if (exists("SimRandom_Ad26")) {
    SimRandom_Ad26_id2 <- cbind(SimRandom_Ad26_id, trial = id, individual = 1:n_Ad26, SimPat_Ad26 )
    SimRandom_Ad26 <- rbind(SimRandom_Ad26, SimRandom_Ad26_id2)
  } else {
    SimRandom_Ad26 <- cbind(SimRandom_Ad26_id, trial = id, individual = 1:n_Ad26, SimPat_Ad26  )
  }
  print(" ")
  print(" ")
  print(" ")
}

print("Individual parameter formula: log(k_i)=log(k) + eta_k + beta_cov * Cov")

trials_Ad262 <- cbind(trials_Ad26, trial = 1:n_trials)

IndivParam_Ad26 <- left_join(as.data.frame(SimRandom_Ad26), as.data.frame(trials_Ad262), by="trial") %>%
  mutate(beta_k_S2_age = case_match(age_class,
                                 1 ~ 0,
                                 2 ~ beta_k_S2_age_class_2,
                                 3 ~ beta_k_S2_age_class_3,
                                 4 ~ beta_k_S2_age_class_4),
         beta_v_age = case_match(age_class,
                                 1 ~ 0,
                                 2 ~ beta_v_age_class_2,
                                 3 ~ beta_v_age_class_3,
                                 4 ~ beta_v_age_class_4),
         beta_v_country = case_match(countryid,
                                     1 ~ 0,
                                     2 ~ beta_v_countryid_2,
                                     3 ~ beta_v_countryid_3,
                                     5 ~ beta_v_countryid_5),
         log_k_S1 = log_k_S1_pop + eta_k_S1,
         log_k_S2 = log_k_S2_pop + eta_k_S2 + beta_k_S2_age,
         log_k_L1 = log_k_L1_pop + eta_k_L1,
         log_v = log(1) + eta_v + beta_v_age + beta_v_country) %>% 
  mutate(k_S1 = exp(log_k_S1),
         k_S2 = exp(log_k_S2),
         k_L1 = exp(log_k_L1),
         k_L2 = exp(log_k_L2_pop),
         v = exp(log_v)) %>% 
  select(k_S1,k_S2,k_L1,k_L2,v,t_boost,trial,individual,ab_baseline,ab0_L0, age_class, countryid, sex, cov_ab0_yn)

PopParam_Ad26 <- as.data.frame(as.list(Pop_Ad26)) %>% select(delta_V1 = delta_V1_pop,
                                                             delta_V2 = delta_V2_pop,
                                                             delta_S1 = delta_S1_pop,
                                                             delta_S2 = delta_S2_pop,
                                                             delta_L = delta_L_pop,
                                                             delta_Ab = delta_Ab_pop)
Params_Ad26 <- cbind(IndivParam_Ad26,PopParam_Ad26) %>% rename(nu = v) %>% 
  mutate(Strategy = 2)

Check_Distrib_Pop(Params_Ad26)


Params <- bind_rows(Params_rVSV,Params_Ad26) %>% mutate(id = row_number())

Check_Distrib_Pop(Params)

write.csv(Params, file = "Code/Estimation scripts/Simulations/Simulated trials.csv")
write.csv(trials_Ad262, file = "Code/Estimation scripts/Simulations/Pop Ad26_MVA.csv")
write.csv(trials_rVSV2, file = "Code/Estimation scripts/Simulations/Pop rVSV.csv")
write.csv(SimRandom_Ad26, file = "Code/Estimation scripts/Simulations/Simulated Random Effects Ad26_MVA.csv")
write.csv(SimRandom_rVSV, file = "Code/Estimation scripts/Simulations/Simulated Random Effects rVSV.csv")
