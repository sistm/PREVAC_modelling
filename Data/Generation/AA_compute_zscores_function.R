library(tidyverse)
library(readxl)
library(Rlabkey)

compute_zscore <- function(data) {
  library(readxl)
  #### Reference charts importation ####
  
  B0 <- read_excel("~/Nicolas_Volume/PREVAC Antibody Modelling/Data/Generation/BMI-for-age reference charts/Boys_under_5.xlsx")
  B5 <- read_excel("~/Nicolas_Volume/PREVAC Antibody Modelling/Data/Generation/BMI-for-age reference charts/Boys_5_to_19.xlsx")
  
  G0 <- read_excel("~/Nicolas_Volume/PREVAC Antibody Modelling/Data/Generation/BMI-for-age reference charts/Girls_under_5.xlsx")
  G5 <- read_excel("~/Nicolas_Volume/PREVAC Antibody Modelling/Data/Generation/BMI-for-age reference charts/Girls_5_to_19.xlsx")
  
  #### Tables preparation ####
  
  Zero_Five <- bind_rows(B0,G0,.id = "sex") %>% mutate(sex = ifelse(sex==1,"M","F"),
                                                       year = Day/365.25) %>% select(-Day)
  Five_Eighteen <- bind_rows(B5, G5, .id="sex") %>% mutate(sex = ifelse(sex==1,"M","F"),
                                                           year = Month/12) %>% select(-Month)
  References <- bind_rows(Zero_Five, Five_Eighteen) %>% 
    mutate(key_row = row_number())
  
  Patients <- data %>% select(patid, age, bmi, visit_code) %>% filter(visit_code == "D0") %>% filter(age<18)
  
  for (id in 1:length(Patients$age)) {
    Patients[id,"key_row"] = which.min(abs(References$year - Patients[id,2]))
  }
  
  #### Calculating z-score ####
  
  Zscores <- left_join(Patients, References, by = "key_row") %>% 
    mutate(z_temp = (((bmi/M)^L)-1)/(S*L) ) %>%
    mutate(z_score = case_when(
      z_temp > 3 ~ (3+ (bmi - SD3)/(SD3 - SD2)) ,
      z_temp < -3 ~ (-3 + (bmi - SD3neg)/(SD2neg - SD3neg)),
      abs(z_temp) <= 3 ~ z_temp
    )) %>% 
    select(patid,z_score)
  
  #### Joining new data to original dataframe
  
  left_join(data, Zscores, by = "patid") %>% mutate(toggle_bmi = ifelse(age>18,1,0))
}
