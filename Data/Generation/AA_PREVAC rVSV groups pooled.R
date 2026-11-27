library(tidyverse)
library(Rlabkey)
#source("Data/Generation/compute_zscores_function.R")
source("~/Nicolas_Volume/PREVAC Antibody Modelling/Data/Generation/AA_compute_zscores_function.R")

#load database
PREVAC_reduite <- labkey.selectRows(
  baseUrl="https://labk.bph.u-bordeaux.fr", 
  folderPath="PREVAC-UP/PREVAC (M12)/PREVAC_SAS (Base Gelée)", 
  schemaName="study", 
  queryName="PREVAC_reduite", 
  viewName="", 
  colSelect="PatID,PatientVisit/Visit,VISITNUM,VISIT_CODE,COUNTRYID,SITE_ID,LABID,ARM,SEX,AGE,WEIGHT,HEIGHT,BMI,MUAC,TEMP,TEMPTOT,PGIDECDATD1,DHDC,DHDATD1,CATDATD1,CANDATD1,CARDATD1,VSNDATD1,VACPERF,VACDATD1,MATESTYN,MATRTYN,LBB_LAB_DATD1,BTWBC,BTLYM,BTEOSI,BTPNN,BTHB,BTPTL,BTCREA,BTALAT,BTASAT,LBB_HIV_DATD1,LBB_HIV_RESULT,LBB_SYPHILIS_RESULT,BBDATD1,MED_EU,MED_EU_ALGO,ANTI_EBOV_GP_IGG,SD_EU,SD_EU_ALGO,CV_EU,CV_EU_ALGO,FLAG_LLOQ,FLAG_LOD,FLAG_ALGO_CHANGE,TEST1_DATE,TEST1_AVG_EU,TEST1_AVG_EU_ALGO,TEST1_FINAL,TEST1_FLAG,TEST2_DATE,TEST2_AVG_EU,TEST2_AVG_EU_ALGO,TEST2_FINAL,TEST2_FLAG,TEST3_DATE,TEST3_AVG_EU,TEST3_AVG_EU_ALGO,TEST3_FINAL,TEST3_FLAG,TEST4_DATE,TEST4_AVG_EU,TEST4_AVG_EU_ALGO,TEST4_FINAL,TEST4_FLAG,REAL_TIME,ANTI_EBOV_GP_IGG_LOG", 
  colFilter=NULL, 
  containerFilter=NULL, 
  colNameOpt="rname"
)
#summary(PREVAC_reduite$real_time)

#boost days
Boost_times <- PREVAC_reduite %>% 
  filter(visit_code=="D56") %>% 
  mutate(time_boost=real_time) %>%  
  mutate(time_boost=ifelse(arm==6,10000,time_boost)) %>%
  select(patid,time_boost)

#antibody at baseline
Ab_baseline <- PREVAC_reduite %>% 
  filter(visit_code=="D0") %>% 
  mutate(ab_baseline_log=anti_ebov_gp_igg_log,
         ab_baseline = anti_ebov_gp_igg) %>% 
  mutate(ab_baseline=ifelse(flag_lloq==1,10^-2,ab_baseline),
         ab0_L0=ifelse(flag_lloq==1,0,ab_baseline),
         ab_baseline_log=ifelse(flag_lloq==1,-2,ab_baseline_log)) %>% 
  select(patid,ab_baseline_log,ab0_L0,ab_baseline)

PREVAC_reduite %>% 
  left_join(Boost_times, by="patid") %>% 
  left_join(Ab_baseline, by="patid") %>% 
  select(patid, visit_code, real_time, time_boost, ab_baseline_log,ab0_L0,ab_baseline)

log10(66.96)

PREVAC_monolix <- PREVAC_reduite %>% 
  left_join(Boost_times, by="patid") %>% 
  left_join(Ab_baseline, by="patid") %>% 
  mutate(anti_ebov_gp_igg_log=ifelse(flag_lloq==1 & anti_ebov_gp_igg<66.96,
                                     log10(66.96),
                                     anti_ebov_gp_igg_log)) %>% 
  compute_zscore()

# PREVAC_monolix %>% filter(arm %in% c(6,7)) %>% 
#   select(patid,
#          real_time,
#          anti_ebov_gp_igg_log,bmi,z_score) %>%
#   filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
#   filter(!is.na(bmi)| !is.na(z_score)) %>% 
#   group_by(patid) %>% ## 1201 - 1194, 7 patient without any BMI or Zscore measurement
#   ungroup(patid) %>% 
#   select(patid, bmi, z_score) %>% 
#   unique()
# 
# PREVAC_reduite %>% filter(is.na(real_time))
# summary(PREVAC_reduite$anti_ebov_gp_igg)
# summary(PREVAC_reduite$anti_ebov_gp_igg_log)
# 
# PREVAC_monolix %>% filter(arm==6|arm==7) %>%
#   select(patid,
#          real_time,
#          anti_ebov_gp_igg_log,muac) %>%
#   filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
#   filter(!is.na(muac)) %>% 
#   group_by(patid) ## 1201 - 835, 366  patients without any muac information: dropping the covariate

#z score calculation for children
BMI_Z <- PREVAC_monolix %>% filter(arm %in% c(6,7)) %>% 
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,bmi,z_score) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(!is.na(bmi)| !is.na(z_score)) %>% 
  group_by(patid) %>% ## 1201 - 1194, 7 patient without any BMI or Zscore measurement
  ungroup(patid) %>% 
  select(patid) %>% 
  unique()


Weights <- PREVAC_monolix %>% filter(arm==6|arm==7) %>% 
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,weight) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(!is.na(weight)) %>% 
  group_by(patid) %>% ## 1201 - 1194, 7 patient without any weight measurement
  ungroup(patid) %>% 
  select(patid) %>% 
  unique()

BTWBC <- PREVAC_monolix %>% filter(arm==6|arm==7) %>% 
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,btwbc) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(!is.na(btwbc)) %>% 
  group_by(patid) %>% ## 1201 - 1182, 19 patients without any btwbc information
  ungroup(patid) %>% 
  select(patid) %>% 
  unique()

# PREVAC_monolix %>% filter(arm==6|arm==7) %>% 
#   select(patid,
#          real_time,
#          anti_ebov_gp_igg_log,bteosi) %>%
#   filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
#   filter(!is.na(bteosi)) %>% 
#   group_by(patid) ## 1201 - 881, 320 patients without any bteosi information: dropping the covariate for now
# 
# PREVAC_monolix %>% filter(arm==6|arm==7) %>% 
#   select(patid,
#          real_time,
#          anti_ebov_gp_igg_log,btpnn) %>%
#   filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
#   filter(!is.na(btpnn)) %>% 
#   group_by(patid) ## 1201 - 881, 320 patients without any btpnn information: dropping the covariate for now

Crea <- PREVAC_monolix %>% filter(arm==6|arm==7) %>% 
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,btcrea) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(!is.na(btcrea)) %>% 
  group_by(patid) %>%  ## 1201 -1189, 12 patients without any btcrea information
  ungroup(patid) %>% 
  select(patid) %>% 
  unique()

BTALAT <- PREVAC_monolix %>% filter(arm==6|arm==7) %>% 
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,btalat) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(!is.na(btalat)) %>% 
  group_by(patid) %>%  ##  1201 - 1041, 159 patients without any btalat information
  ungroup(patid) %>% 
  select(patid) %>% 
  unique()

BTASAT <- PREVAC_monolix %>% filter(arm==6|arm==7) %>% 
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,btasat) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(!is.na(btasat)) %>% 
  group_by(patid) %>%  ## 1201 - 1192, 9  patients without any btasat information
  ungroup(patid) %>% 
  select(patid) %>% 
  unique()

PREVAC_monolix %>% filter(arm==6|arm==7) %>%
  select(patid,
         real_time,
         arm,
         anti_ebov_gp_igg_log,
         flag_lloq,
         ab_baseline_log,
         ab0_L0,
         ab_baseline,
         time_boost,
         sex,age,weight, height,lbb_hiv_result,site_id, countryid) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(is.na(ab_baseline_log)) %>% select(patid,arm) %>% unique() %>%
  summarise(Single_Dose = sum(arm==6))

PREVAC_monolix %>% filter(arm==6|arm==7) %>%
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,
         flag_lloq,
         ab_baseline_log,
         arm, time_boost) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(!is.na(ab_baseline_log)) %>%  #15 patients without baseline Ab concentration
  select(patid, arm, time_boost) %>%
  unique() %>%
  filter(patid %in% BMI_Z$patid) %>% filter(is.na(time_boost)) %>% group_by(arm) %>% summarise(count = n())


PREVAC_monolix %>% filter(arm==6|arm==7) %>%
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,
         flag_lloq,
         ab_baseline_log,
         ab0_L0,
         ab_baseline,
         time_boost,
         sex,age,lbb_hiv_result,site_id, countryid, bmi, z_score, toggle_bmi) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(!is.na(ab_baseline_log)) %>%  #15 patients without baseline Ab concentration
  filter(patid %in% BMI_Z$patid) %>%
  mutate(bmi = ifelse(age<18,0,bmi-22),
         z_score = ifelse(age>=18,0,z_score),
         cov_ab0=ab_baseline,
         cov_ab0_yn=ifelse(ab_baseline>200,1,0),
         age_class=cut(age,breaks = c(0,4.9,11.9,17.9,100),labels = c(4,3,2,1))) %>% #filter(real_time==0 & !is.na(lbb_hiv_result))
  arrange(patid,real_time) %>%
  mutate(time_boost=ifelse(is.na(time_boost),10000,time_boost)) %>%
  select(-toggle_bmi) %>%
  filter(patid!=10206365) #%>% ## Patient administered Ad26/Placebo instead of rVSV/Placebo
  #write_csv("Data/Processed/Prevac_rVSV_pooled.csv", na= ".")

test <- PREVAC_monolix %>% filter(arm==6|arm==7) %>%
  select(patid, #arm,
         real_time,
         anti_ebov_gp_igg_log,
         flag_lloq,
         ab_baseline_log,
         ab0_L0,
         ab_baseline,
         time_boost,
         sex,age,lbb_hiv_result,site_id, countryid, bmi, z_score, toggle_bmi) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(!is.na(ab_baseline_log)) %>%  #15 patients without baseline Ab concentration
  filter(patid %in% BMI_Z$patid) %>%
  mutate(bmi = ifelse(age<18,0,bmi-22),
         z_score = ifelse(age>=18,0,z_score),
         cov_ab0=ab_baseline,
         cov_ab0_yn=ifelse(ab_baseline>200,1,0),
         age_class=cut(age,breaks = c(0,4.9,11.9,17.9,100),labels = c(4,3,2,1))) %>% #filter(real_time==0 & !is.na(lbb_hiv_result))
  arrange(patid,real_time) %>%
  mutate(time_boost=ifelse(is.na(time_boost),10000,time_boost)) %>%
  select(-toggle_bmi) %>%
  filter(patid!=10206365) #%>% ## Patient administered Ad26/Placebo instead of rVSV/Placebo
#write_csv("Data/Processed/Prevac_rVSV_pooled.csv", na= ".")

test %>% filter(patid==10206365) #retiré manuellement par Nico 

# test <- PREVAC_monolix %>% filter(arm==7) %>%
#   select(patid,
#          real_time,
#          anti_ebov_gp_igg_log,
#          flag_lloq,
#          ab_baseline_log,
#          ab0_L0,
#          ab_baseline,
#          time_boost,
#          sex,age,lbb_hiv_result,site_id, countryid, bmi, z_score, toggle_bmi) %>%
#   filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
#   filter(!is.na(ab_baseline_log)) %>%  #15 patients without baseline Ab concentration
#   filter(patid %in% BMI_Z$patid) %>%
#   mutate(bmi = ifelse(age<18,0,bmi-22),
#          z_score = ifelse(age>=18,0,z_score),
#          cov_ab0=ab_baseline,
#          cov_ab0_yn=ifelse(ab_baseline>200,1,0),
#          age_class=cut(age,breaks = c(0,4.9,11.9,17.9,100),labels = c(4,3,2,1))) %>% #filter(real_time==0 & !is.na(lbb_hiv_result))
#   arrange(patid,real_time) %>%
#  filter(is.na(time_boost))  %>% # summarise(count = n())
#  filter(patid!=10206365) #%>% ## Patient administered Ad26/Placebo instead of rVSV/Placebo
# 
# 
# length(unique(test$patid))
