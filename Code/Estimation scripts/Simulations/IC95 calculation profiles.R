library(tidyverse)
setwd("/home/rstudio/PREVAC Antibody Modelling")

# Definition of new operator: not in
'%notin%' <- Negate('%in%') 

n_chunks <- 200

Params <- read.csv("Code/Estimation scripts/Simulations/Simulated trials.csv")
Params <- Params %>% arrange(trial,individual,Strategy) %>% mutate(id = row_number())
print("Params loaded")

for (chunk in 1:n_chunks) {
  print(paste0("chunk N°",chunk))
  print(Sys.time())
  filename = paste0("Code/Estimation scripts/Simulations/Predictions/Simulated predictions chunk ",chunk,".csv")
  current_chunk <- read.csv(filename)
  print("current chunk prediction loaded")
  print(Sys.time())
  
  if (exists("all_pred")) {
    all_pred <- rbind(all_pred,current_chunk)
    print("all_pred updated")
  }else{
    all_pred <- current_chunk
    print("all_pred created")
  }
  print(Sys.time())

}

group.colors <- c("Ad26-MVA" = "#C7543C", "rVSV" = "#5E88C3", "rVSV-booster" = "#9FC66D" )

IC95 <- all_pred %>%
  left_join(Params, by  = "id") %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA")) %>%
  group_by(Strategy,time) %>%
  summarise(Ab_5 = quantile(Ab, probs = 0.025),
            Ab_med = median(Ab),
            Ab_95 = quantile(Ab, probs = 0.975),
            S_5 = quantile(S, probs = 0.025),
            S_med = median(S),
            S_95 = quantile(S, probs = 0.975),
            L_5 = quantile(L, probs = 0.025),
            L_med = median(L),
            L_95 = quantile(L, probs = 0.975))
print("IC95% computed on compartment curves predictions up to 5 years")
write.csv(IC95, file = "Code/Estimation scripts/Simulations/Predictions/IC95 Compartment curves.csv")
print("Compartment results saved")

IC95_profiles_country <- all_pred %>%
  left_join(Params, by  = "id") %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA"),
         Age = case_match(age_class,
                          1 ~ "Adult",
                          c(2,3,4) ~ "Child"),
         Country = case_match(countryid,
                              1 ~ "Guinea",
                              2 ~ "Liberia",
                              3 ~ "Sierra Leone",
                              5 ~ "Mali"),
         Sex= ifelse(sex==1,"Men","Women"),
         Profile = ifelse(Strategy=="Ad26-MVA",Age,paste0(Age," ",Sex))) %>%
  select(id,time,Ab,S,L,trial,individual,Strategy,Profile,Country) %>%
  group_by(Strategy, time, Profile, Country) %>%
  summarise(Ab_5 = quantile(Ab, probs = 0.025),
            Ab_med = median(Ab),
            Ab_95 = quantile(Ab, probs = 0.975),
            S_5 = quantile(S, probs = 0.025),
            S_med = median(S),
            S_95 = quantile(S, probs = 0.975),
            L_5 = quantile(L, probs = 0.025),
            L_med = median(L),
            L_95 = quantile(L, probs = 0.975))
print("IC95% computed on compartment curves predictions up to 5 years")
write.csv(IC95_profiles_country, file = "Code/Estimation scripts/Simulations/Predictions/IC95 by profiles and country.csv")
print("Compartment results saved")

IC95_profiles <- all_pred %>%
  left_join(Params, by  = "id") %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA"),
         Age = case_match(age_class,
                          1 ~ "Adult",
                          c(2,3,4) ~ "Child"),
         Country = case_match(countryid,
                              1 ~ "Guinea",
                              2 ~ "Liberia",
                              3 ~ "Sierra Leone",
                              5 ~ "Mali"),
         Sex= ifelse(sex==1,"Men","Women"),
         Profile = ifelse(Strategy=="Ad26-MVA",Age,paste0(Age," ",Sex))) %>%
  select(id,time,Ab,S,L,trial,individual,Strategy,Profile) %>%
  group_by(Strategy, time, Profile) %>%
  summarise(Ab_5 = quantile(Ab, probs = 0.025),
            Ab_med = median(Ab),
            Ab_95 = quantile(Ab, probs = 0.975),
            S_5 = quantile(S, probs = 0.025),
            S_med = median(S),
            S_95 = quantile(S, probs = 0.975),
            L_5 = quantile(L, probs = 0.025),
            L_med = median(L),
            L_95 = quantile(L, probs = 0.975))
print("IC95% computed on compartment curves predictions up to 5 years")
write.csv(IC95_profiles, file = "Code/Estimation scripts/Simulations/Predictions/IC95 by profiles only.csv")
print("Compartment results saved")

IC95_profiles_trial <- all_pred %>%
  left_join(Params, by  = "id") %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA"),
         Age = case_match(age_class,
                          1 ~ "Adult",
                          c(2,3,4) ~ "Child"),
         Country = case_match(countryid,
                              1 ~ "Guinea",
                              2 ~ "Liberia",
                              3 ~ "Sierra Leone",
                              5 ~ "Mali"),
         Sex= ifelse(sex==1,"Men","Women"),
         Profile = ifelse(Strategy=="Ad26-MVA",Age,paste0(Age," ",Sex))) %>%
  select(id,time,Ab,S,L,trial,individual,Strategy,Profile,Country) %>%
  group_by(trial, Strategy, time, Profile, Country) %>%
  summarise(Ab_5 = quantile(Ab, probs = 0.025),
            Ab_med = median(Ab),
            Ab_95 = quantile(Ab, probs = 0.975),
            S_5 = quantile(S, probs = 0.025),
            S_med = median(S),
            S_95 = quantile(S, probs = 0.975),
            L_5 = quantile(L, probs = 0.025),
            L_med = median(L),
            L_95 = quantile(L, probs = 0.975))
print("IC95% computed on compartment curves predictions up to 5 years by trial")
write.csv(IC95_profiles_trial, file = "Code/Estimation scripts/Simulations/Predictions/IC95 by profiles and trial Compartment curves.csv")
print("Compartment results saved")

#### Function for survival calculation ####

# proba_IC95 <- function(df,Seuil, Profiles = F){
#   Seuil_min = 10^(log10(Seuil)-1.96*0.25)
#   Seuil_max = 10^(log10(Seuil)+1.96*0.25)
#   
#   df %>% count(Ab <= Seuil, Ab <= Seuil_min, Ab <= Seuil_max) %>%
#     pivot_wider(id_cols = c("trial","Strategy","time"), 
#                 names_from = c(`Ab <= Seuil_min`,`Ab <= Seuil`,`Ab <= Seuil_max`), values_from = n) %>%
#     rename(Over_thr_max = 'FALSE_FALSE_FALSE',
#            Over_thr_med = 'FALSE_FALSE_TRUE',
#            Over_thr_min = 'FALSE_TRUE_TRUE',
#            Under_thr_min = 'TRUE_TRUE_TRUE') %>%
#     mutate(Over_thr_max = ifelse(is.na(Over_thr_max),0,Over_thr_max),
#            Over_thr_med = ifelse(is.na(Over_thr_med),0,Over_thr_med),
#            Over_thr_min = ifelse(is.na(Over_thr_min),0,Over_thr_min),
#            Under_thr_min = ifelse(is.na(Under_thr_min),0,Under_thr_min),
#            Sample = (Over_thr_max + Over_thr_med + Over_thr_min + Under_thr_min),
#            Proba_max= Over_thr_max / Sample, # Probability of being over Y + 1.96*sigma
#            Proba_med= (Over_thr_med+Over_thr_max) / Sample,
#            Proba_min= (Over_thr_min+Over_thr_med+Over_thr_max) / Sample) %>%
#     ungroup(trial) %>%
#     summarise(Proba_low = quantile(Proba_max, probs = 0.025),
#               Proba_median = quantile(Proba_med, probs = 0.5),
#               Proba_high = quantile(Proba_min, probs = 0.975))
# }

proba_IC95 <- function(df,Seuil, Profiles = F){
  df %>% count(Ab <= Seuil) %>%
    pivot_wider(id_cols = c("trial","Strategy","time"), names_from = `Ab <= Seuil`, values_from = n) %>%
    rename(Over_thr = 'FALSE', Under_thr = 'TRUE') %>%
    mutate(Over_thr = ifelse(is.na(Over_thr),0,Over_thr),
           Under_thr = ifelse(is.na(Under_thr),0,Under_thr),
           Proba= Over_thr / (Over_thr + Under_thr)) %>%
    ungroup(trial) %>%
    summarise(Proba_low = quantile(Proba, probs = 0.025),
              Proba_median = quantile(Proba, probs = 0.5),
              Proba_high = quantile(Proba, probs = 0.975))
}


# proba_IC95_Profiles <- function(df,Seuil, Profiles = F){
#   Seuil_min = 10^(log10(Seuil)-1.96*0.25)
#   Seuil_max = 10^(log10(Seuil)+1.96*0.25)
#   
#   df %>% count(Ab <= Seuil, Ab <= Seuil_min, Ab <= Seuil_max) %>%
#     pivot_wider(id_cols = c("trial","Strategy","time","Profile"), 
#                 names_from = c(`Ab <= Seuil_min`,`Ab <= Seuil`,`Ab <= Seuil_max`), values_from = n) %>%
#     rename(Over_thr_max = 'FALSE_FALSE_FALSE',
#            Over_thr_med = 'FALSE_FALSE_TRUE',
#            Over_thr_min = 'FALSE_TRUE_TRUE',
#            Under_thr_min = 'TRUE_TRUE_TRUE') %>%
#     mutate(Over_thr_max = ifelse(is.na(Over_thr_max),0,Over_thr_max),
#            Over_thr_med = ifelse(is.na(Over_thr_med),0,Over_thr_med),
#            Over_thr_min = ifelse(is.na(Over_thr_min),0,Over_thr_min),
#            Under_thr_min = ifelse(is.na(Under_thr_min),0,Under_thr_min),
#            Sample = (Over_thr_max + Over_thr_med + Over_thr_min + Under_thr_min),
#            Proba_max= Over_thr_max / Sample,
#            Proba_med= (Over_thr_med+Over_thr_max) / Sample,
#            Proba_min= (Over_thr_min+Over_thr_med+Over_thr_max) / Sample) %>%
#     ungroup(trial) %>%
#     summarise(Proba_low = quantile(Proba_max, probs = 0.025),
#               Proba_median = quantile(Proba_med, probs = 0.5),
#               Proba_high = quantile(Proba_min, probs = 0.975))
# }

proba_IC95_Profiles <- function(df,Seuil, Profiles = F){ 
  df %>% count(Ab <= Seuil) %>%
    pivot_wider(id_cols = c("trial","Strategy","time","Profile"), names_from = `Ab <= Seuil`, values_from = n) %>%
    rename(Over_thr = 'FALSE', Under_thr = 'TRUE') %>%
    mutate(Over_thr = ifelse(is.na(Over_thr),0,Over_thr),
           Under_thr = ifelse(is.na(Under_thr),0,Under_thr),
           Proba= Over_thr / (Over_thr + Under_thr)) %>%
    ungroup(trial) %>%
    summarise(Proba_low = quantile(Proba, probs = 0.025),
              Proba_median = quantile(Proba, probs = 0.5),
              Proba_high = quantile(Proba, probs = 0.975))
}

#### Survival predictions by vaccine strategy ####

all_pred %>%
  left_join(Params, by  = "id") %>% 
  select(id,time,A,S,L,Ab,trial,individual,Strategy) %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA")) %>% 
  group_by(trial, Strategy, time) %>%
  count(Ab <= 200) %>%
  pivot_wider(id_cols = c("trial","Strategy","time"), names_from = `Ab <= 200`, values_from = n) %>%
  rename(Over_thr = 'FALSE', Under_thr = 'TRUE') %>%
  mutate(Over_thr = ifelse(is.na(Over_thr),0,Over_thr),
         Under_thr = ifelse(is.na(Under_thr),0,Under_thr),
         Proba= Over_thr / (Over_thr + Under_thr)) %>%
  ungroup(trial) %>%
  summarise(Proba_low = quantile(Proba, probs = 0.025),
            Proba_median = quantile(Proba, probs = 0.5),
            Proba_high = quantile(Proba, probs = 0.975)) %>% filter(time==366)

Survival_200 <- all_pred %>%
  left_join(Params, by  = "id") %>%
  select(id,time,A,S,L,Ab,trial,individual,Strategy) %>%
  group_by(trial, Strategy, time) %>%
  proba_IC95(200)
write.csv(Survival_200, file = "Code/Estimation scripts/Simulations/Survival/Proba 200 EU.csv")


Survival_200 %>% filter(time %in% c(366)) %>% 
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA"))%>%
  mutate("IC 95" = paste0("[",round(Proba_low,3),";",round(Proba_high,3),"]")) %>%
  select(Strategy, time, Proba = Proba_median, "IC 95")

Survival_200_table <- Survival_200 %>% filter(time %in% c(366,1866)) %>% 
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA"))%>%
  mutate("IC 95" = paste0("[",round(Proba_low,4),";",round(Proba_high,4),"]")) %>%
  select(Strategy, time, Proba = Proba_median, "IC 95")
write.csv(Survival_200_table, file = "Code/Estimation scripts/Simulations/Survival/Survival by strategy 200 EU.csv")

# Survival_600 <- all_pred %>%
#   left_join(Params, by  = "id") %>%
#   select(id,time,A,S,L,Ab,trial,individual,Strategy) %>%
#   group_by(trial, Strategy, time) %>%
#   count(Ab <= 600) %>%
#   pivot_wider(id_cols = c("trial","Strategy","time"), names_from = `Ab <= 600`, values_from = n) %>%
#   rename(Over_thr = 'FALSE', Under_thr = 'TRUE') %>%
#   mutate(Over_thr = ifelse(is.na(Over_thr),0,Over_thr),
#          Under_thr = ifelse(is.na(Under_thr),0,Under_thr),
#          Proba= Over_thr / (Over_thr + Under_thr)) %>%
#   ungroup(trial) %>%
#   summarise(Proba_low = quantile(Proba, probs = 0.025),
#             Proba_high = quantile(Proba, probs = 0.975))

Survival_600 <- all_pred %>%
  left_join(Params, by  = "id") %>%
  select(id,time,A,S,L,Ab,trial,individual,Strategy) %>%
  group_by(trial, Strategy, time) %>%
  proba_IC95(600)
write.csv(Survival_600, file = "Code/Estimation scripts/Simulations/Survival/Proba 600 EU.csv")

Survival_1000 <- all_pred %>%
  left_join(Params, by  = "id") %>%
  select(id,time,A,S,L,Ab,trial,individual,Strategy) %>%
  group_by(trial, Strategy, time) %>%
  proba_IC95(1000)
write.csv(Survival_1000, file = "Code/Estimation scripts/Simulations/Survival/Proba 1000 EU.csv")

print("Results saved")

#### Survival predictions by vaccine stragey and covariates profile ####
#### Profiles by Adult/Child and Sex ####

Survival_profiles <- all_pred %>%
  left_join(Params, by  = "id") %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA"),
         Age = case_match(age_class,
                          1 ~ "Adult",
                          c(2,3,4) ~ "Child"),
         Country = case_match(countryid,
                              1 ~ "Guinea",
                              2 ~ "Liberia",
                              3 ~ "Sierra Leone",
                              5 ~ "Mali"),
         Sex= ifelse(sex==1,"Men","Women"),
         Profile = ifelse(Strategy=="Ad26-MVA",Age,paste0(Age," ",Sex))) %>%
  select(id,time,Ab,trial,individual,Strategy,Profile) %>%
  group_by(trial, Strategy, time, Profile)

Survival_profiles%>% 
  count(Ab <= 200) %>%
  pivot_wider(id_cols = c("trial","Strategy","time","Profile"), names_from = `Ab <= 200`, values_from = n) %>%
  rename(Over_thr = 'FALSE', Under_thr = 'TRUE') %>%
  mutate(Over_thr = ifelse(is.na(Over_thr),0,Over_thr),
         Under_thr = ifelse(is.na(Under_thr),0,Under_thr),
         Proba= Over_thr / (Over_thr + Under_thr)) %>%
  ungroup(trial) %>%
  summarise(Proba_low = quantile(Proba, probs = 0.025),
            Proba_median = quantile(Proba, probs = 0.5),
            Proba_high = quantile(Proba, probs = 0.975)) %>% filter(time==366)

Survival_profiles_200 <- Survival_profiles %>%
  proba_IC95_Profiles(200)

Survival_profiles_600 <- Survival_profiles %>%
  proba_IC95_Profiles(600)

Survival_profiles_1000 <- Survival_profiles %>%
  proba_IC95_Profiles(1000)

Survival_profiles_table <- Survival_profiles_200 %>% mutate(Threshold = ">200") %>%
  rbind(Survival_profiles_600 %>% mutate(Threshold = ">600")) %>%
  rbind(Survival_profiles_1000 %>% mutate(Threshold = ">1000")) %>%
  mutate(across(c("Proba_low","Proba_median","Proba_high"), ~ round(.x * 100,2))) %>%
  filter(time %in% c(366,1866)) %>%
  mutate("IC 95" = paste0("[",Proba_low,";",Proba_high,"]")) %>%
  select(Strategy, time, Profile, Proba = Proba_median, "IC 95", Threshold) %>%
  pivot_wider(id_cols = c("Strategy","time","Profile"), names_from = Threshold, values_from = c(Proba,"IC 95"), names_sep = " ")

write.csv(Survival_profiles_table,"Code/Estimation scripts/Simulations/Survival/Survival_profiles.csv")

Survival_profiles_200_plot <- all_pred %>%
  left_join(Params, by  = "id") %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA"),
         Age = case_match(age_class,
                          1 ~ "Adult",
                          c(2,3,4) ~ "Child"),
         Country = case_match(countryid,
                              1 ~ "Guinea",
                              2 ~ "Liberia",
                              3 ~ "Sierra Leone",
                              5 ~ "Mali"),
         Sex= ifelse(sex==1,"Men","Women"),
         Profile = paste0(Age," ",Sex)) %>%
  select(id,time,Ab,trial,individual,Strategy,Profile) %>%
  group_by(trial, Strategy, time, Profile) %>%
  proba_IC95_Profiles(200)
write.csv(Survival_profiles_200_plot,"Code/Estimation scripts/Simulations/Survival/Survival_profiles_plot_200.csv")

#### Profiles by Adult/Child, Country and Sex ####

Survival_profiles_2 <- all_pred %>%
  left_join(Params, by  = "id") %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA"),
         Age = case_match(age_class,
                          1 ~ "Adult",
                          c(2,3,4) ~ "Child"),
         Country = case_match(countryid,
                              1 ~ "Guinea",
                              2 ~ "Liberia",
                              3 ~ "Sierra Leone",
                              5 ~ "Mali"),
         Sex= ifelse(sex==1,"Men","Women"),
         Profile = ifelse(Strategy=="Ad26-MVA",paste0(Age," ",Country),paste0(Age," ",Sex," ",Country))) %>%
  select(id,time,Ab,trial,individual,Strategy,Profile) %>%
  group_by(trial, Strategy, time, Profile)

Survival_profiles_2 %>% 
  count(Ab <= 200) %>%
  pivot_wider(id_cols = c("trial","Strategy","time","Profile"), names_from = `Ab <= 200`, values_from = n) %>%
  rename(Over_thr = 'FALSE', Under_thr = 'TRUE') %>%
  mutate(Over_thr = ifelse(is.na(Over_thr),0,Over_thr),
         Under_thr = ifelse(is.na(Under_thr),0,Under_thr),
         Proba= Over_thr / (Over_thr + Under_thr)) %>%
  ungroup(trial) %>%
  summarise(Proba_low = quantile(Proba, probs = 0.025),
            Proba_median = quantile(Proba, probs = 0.5),
            Proba_high = quantile(Proba, probs = 0.975)) %>% filter(time==366)

Survival_profiles_200_2 <- Survival_profiles_2 %>%
  proba_IC95_Profiles(200)

Survival_profiles_600_2 <- Survival_profiles_2 %>%
  proba_IC95_Profiles(600)

Survival_profiles_1000_2 <- Survival_profiles_2 %>%
  proba_IC95_Profiles(1000)

Survival_profiles_table_2 <- Survival_profiles_200_2 %>% mutate(Threshold = ">200") %>%
  rbind(Survival_profiles_600_2 %>% mutate(Threshold = ">600")) %>%
  rbind(Survival_profiles_1000_2 %>% mutate(Threshold = ">1000")) %>%
  mutate(across(c("Proba_low","Proba_median","Proba_high"), ~ round(.x * 100,2))) %>%
  filter(time %in% c(366,1866)) %>%
  mutate("IC 95" = paste0("[",Proba_low,";",Proba_high,"]")) %>%
  select(Strategy, time, Profile, Proba = Proba_median, "IC 95", Threshold) %>%
  pivot_wider(id_cols = c("Strategy","time","Profile"), names_from = Threshold, values_from = c(Proba,"IC 95"), names_sep = " ")

write.csv(Survival_profiles_table_2,"Code/Estimation scripts/Simulations/Survival/Survival_profiles_AdultChild_Country_Sex.csv")

#### Box plot data ####

# BoxplotData_profile <- all_pred %>% 
#   left_join(Params, by  = "id") %>%
#   mutate(Strategy = case_match(Strategy,
#                                0 ~ "rVSV",
#                                1 ~ "rVSV-booster",
#                                2 ~ "Ad26-MVA"),
#          Age = case_match(age_class,
#                           1 ~ "Adult",
#                           c(2,3,4) ~ "Child"),
#          Country = case_match(countryid,
#                               1 ~ "Guinea",
#                               2 ~ "Liberia",
#                               3 ~ "Sierra Leone",
#                               5 ~ "Mali"),
#          Sex= ifelse(sex==1,"Men","Women"),
#          Profile = paste0(Age," ",Sex),
#          Full_Profile = ifelse(Strategy=="Ad26-MVA",paste0(Age," ",Country),paste0(Age," ",Sex," ",Country))) %>% 
#   filter(time %in% c(366,1866)) %>% 
#   group_by(Strategy, time, Profile) %>%
#   summarise(Ab_5 = quantile(Ab, probs = 0.025),
#             Ab_25 = quantile(Ab, probs = 0.25),
#             Ab_med = median(Ab),
#             Ab_75 = quantile(Ab, probs = 0.75),
#             Ab_95 = quantile(Ab, probs = 0.975),
#             .groups = "drop")
# 
# BoxplotData_strat <- all_pred %>% 
#   left_join(Params, by  = "id") %>%
#   mutate(Strategy = case_match(Strategy,
#                                0 ~ "rVSV",
#                                1 ~ "rVSV-booster",
#                                2 ~ "Ad26-MVA"),
#          Age = case_match(age_class,
#                           1 ~ "Adult",
#                           c(2,3,4) ~ "Child"),
#          Country = case_match(countryid,
#                               1 ~ "Guinea",
#                               2 ~ "Liberia",
#                               3 ~ "Sierra Leone",
#                               5 ~ "Mali"),
#          Sex= ifelse(sex==1,"Men","Women"),
#          Profile = paste0(Age," ",Sex),
#          Full_Profile = ifelse(Strategy=="Ad26-MVA",paste0(Age," ",Country),paste0(Age," ",Sex," ",Country))) %>% 
#   filter(time %in% c(366,1866)) %>% 
#   group_by(Strategy, time) %>%
#   summarise(Ab_5 = quantile(Ab, probs = 0.025),
#             Ab_25 = quantile(Ab, probs = 0.25),
#             Ab_med = median(Ab),
#             Ab_75 = quantile(Ab, probs = 0.75),
#             Ab_95 = quantile(Ab, probs = 0.975),
#             .groups = "drop") %>% 
#   mutate(Profile = "Overall")
# 
# BoxplotData <- rbind(BoxplotData_profile,BoxplotData_strat)

BoxplotData <- all_pred %>% 
  left_join(Params, by  = "id") %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA"),
         Age = case_match(age_class,
                          1 ~ "Adult",
                          c(2,3,4) ~ "Child"),
         Country = case_match(countryid,
                              1 ~ "Guinea",
                              2 ~ "Liberia",
                              3 ~ "Sierra Leone",
                              5 ~ "Mali"),
         Sex= ifelse(sex==1,"Men","Women"),
         Profile = paste0(Age," ",Sex),
         Full_Profile = ifelse(Strategy=="Ad26-MVA",paste0(Age," ",Country),paste0(Age," ",Sex," ",Country))) %>% 
  filter(time %in% c(366,1866))

write.csv(BoxplotData,"Code/Estimation scripts/Simulations/Predictions/Boxplot data.csv")
