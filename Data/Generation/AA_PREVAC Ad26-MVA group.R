library(tidyverse)
library(Rlabkey)
source("~/Nicolas_Volume/PREVAC Antibody Modelling/Data/Generation/compute_zscores_function.R")

# load database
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

# boost day
# add variable : time_boost
Boost_times <- PREVAC_reduite %>% 
  filter(visit_code=="D56") %>%
  mutate(time_boost=real_time) %>% 
  select(patid,time_boost)

# Antibody baseline table created
# add variables : ab_baseline_log, ab_baseline and ab0_L0
Ab_baseline <- PREVAC_reduite %>% 
  filter(visit_code=="D0") %>% #select j0
  mutate(ab_baseline_log=anti_ebov_gp_igg_log, #postpone log(Ab) at initial state
         ab_baseline = anti_ebov_gp_igg) %>% # postpone Ab at initial state
  mutate(ab_baseline=ifelse(flag_lloq==1,10^-2,ab_baseline), # in PREVAC_réduite, detection threshold put at 0.01 for Ab
         ab0_L0=ifelse(flag_lloq==1,0,ab_baseline), # idem : 0 for Ab
         ab_baseline_log=ifelse(flag_lloq==1,-2,ab_baseline_log)) %>% # idem : -2 for log(Ab)
  select(patid,ab_baseline_log,ab0_L0,ab_baseline)

# merge data created
PREVAC_reduite %>% 
  left_join(Boost_times, by="patid") %>% 
  left_join(Ab_baseline, by="patid") %>% 
  select(patid, visit_code, real_time, time_boost, ab_baseline_log,ab0_L0,ab_baseline)

log10(66.96)

# censorship of the database at 66.96 (Ab) like Prevac article
PREVAC_monolix <- PREVAC_reduite %>% 
  left_join(Boost_times, by="patid") %>% 
  left_join(Ab_baseline, by="patid") %>% 
  mutate(anti_ebov_gp_igg_log=ifelse(flag_lloq==1 & anti_ebov_gp_igg<66.96, # put censorship value for thereshold detection or low value of Ab
                                     log10(66.96),
                                     anti_ebov_gp_igg_log)) %>% 
  compute_zscore()


#PREVAC_reduite %>% filter(is.na(real_time))
#summary(PREVAC_reduite$anti_ebov_gp_igg)
#summary(PREVAC_reduite$anti_ebov_gp_igg_log)

# creation of BMI_Z score 
# find 2 patient without weight (they will be retire)
BMI_Z <- PREVAC_monolix %>% filter(arm==1) %>% 
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,bmi,z_score) %>%
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log)) %>%
  filter(!is.na(bmi)| !is.na(z_score)) %>% 
  group_by(patid) %>% ## 799 - 797, 2 patient without any weight measurement
  ungroup(patid) %>% 
  select(patid) %>% 
  unique()

PREVAC_monolix %>% filter(arm==1) %>% # selection of ad26-MVA group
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
  filter(patid %in% BMI_Z$patid) %>% filter(is.na(time_boost)) %>% group_by(arm)# %>% summarise(count = n())

Missing_MVA <- c(10100311,10101715,10102036,10102648,10107548,10110724,10113801,
10201663,10202042,10202257,10202992,20300539,20301370,20301461,20302402,
20306486,20307583,20307740,20308813,20310637,20310934,30400873,30401426,
30401590,30402093,30402200,30403315,30403877,30403885,30405203,30405435,
30405823,30406060,50502566,50502632)

PREVAC_monolix %>% filter(patid %in% BMI_Z$patid) %>% filter(patid %in% Missing_MVA) %>% group_by(patid) #21 patients without MVA vaccine

PREVAC_monolix %>% filter(!(patid %in% Missing_MVA) & is.na(time_boost)) %>% group_by(arm) %>% summarise(count = n())
# arm count
# <int> <int>
#   1     1     9
# 2     2   118
# 3     5    97
# 4     6   332
# 5     7   127
# 6    NA     3
PREVAC_monolix %>% filter(!(patid %in% Missing_MVA) & is.na(time_boost) & arm==1, ) %>% group_by(arm) %>% summarise(count = n())
# arm count
# <int> <int>
#   1     1     9


data<- PREVAC_monolix %>% filter(arm==1) %>%
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,
         flag_lloq,
         ab_baseline_log,
         ab0_L0,
         ab_baseline,
         time_boost,
         sex,age,lbb_hiv_result,site_id, countryid, bmi, z_score, toggle_bmi)  %>%
  mutate(time_boost=ifelse(patid %in% Missing_MVA,10000,time_boost))  %>% # for 21 patients without boost of MVA, put time boost at 10000  
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log) & !is.na(time_boost)) %>% # 1 patient 
  filter(!is.na(ab_baseline_log)) %>% #7 patients without baseline Ab concentration
  filter(patid %in% BMI_Z$patid) %>%
  mutate(bmi = ifelse(age<18,0,bmi-22),
         z_score = ifelse(age>=18,0,z_score),
         cov_ab0=ab_baseline,
         cov_ab0_yn=ifelse(ab_baseline>200,1,0),
         age_class=cut(age,breaks = c(0,4.9,11.9,17.9,100),labels = c(4,3,2,1))) %>%
  arrange(patid,real_time) %>%
  select(-toggle_bmi) %>%
  mutate(Boosted = ifelse(patid %in% Missing_MVA,0,1)) # %>%
#write_csv("Data/Processed/Prevac_Ad26_MVA.csv", na= ".")




test <- PREVAC_monolix %>% filter(arm==1) %>%
  select(patid,
         real_time,
         anti_ebov_gp_igg_log,
         flag_lloq,
         ab_baseline_log,
         ab0_L0,
         ab_baseline,
         time_boost,
         sex,age,lbb_hiv_result,site_id, countryid, bmi, z_score, toggle_bmi)  %>%
  mutate(time_boost=ifelse(patid %in% Missing_MVA,10000,time_boost))  %>% # for 21 patients without boost of MVA, put time boost at 10000  
  filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log) & !is.na(time_boost)) %>% # 1 patient 
  filter(!is.na(ab_baseline_log)) %>% #7 patients without baseline Ab concentration
  filter(patid %in% BMI_Z$patid) %>%
  mutate(bmi = ifelse(age<18,0,bmi-22),
         z_score = ifelse(age>=18,0,z_score),
         cov_ab0=ab_baseline,
         cov_ab0_yn=ifelse(ab_baseline>200,1,0),
         age_class=cut(age,breaks = c(0,4.9,11.9,17.9,100),labels = c(4,3,2,1))) %>%
  arrange(patid,real_time) %>%
  select(-toggle_bmi) %>%
  mutate(Boosted = ifelse(patid %in% Missing_MVA,0,1))  %>%
  #write_csv("Data/Processed/Prevac_Ad26_MVA.csv", na= ".")
  filter(patid != 10206357) #%>% ## Patient administered Ad26/Placebo instead of rVSV/Placebo
  #write_csv("Data/Processed/Prevac_Ad26_MVA_final.csv", na= ".")


test %>% filter(patid==10206357) # présent rVSV-MVA au lieu de Ad26-MVA /!\ à retirer
test %>% filter(patid==10206365) # pas présent Ad26 placebo au lieu de rVSV-placebo
test %>% filter(patid==30401889) # pas présent placebo-mva au lieu de placebo-placebo


# test2 <- PREVAC_monolix %>% filter(arm==1) %>%
#   select(patid,
#          real_time,
#          anti_ebov_gp_igg_log,
#          flag_lloq,
#          ab_baseline_log,
#          ab0_L0,
#          ab_baseline,
#          time_boost,
#          sex,age,lbb_hiv_result,site_id, countryid, bmi, z_score, toggle_bmi)  %>%
#   mutate(time_boost=ifelse(patid %in% Missing_MVA,10000,time_boost))
# 
# test3 <- PREVAC_monolix %>% filter(arm==1) %>%
#   select(patid,
#          real_time,
#          anti_ebov_gp_igg_log,
#          flag_lloq,
#          ab_baseline_log,
#          ab0_L0,
#          ab_baseline,
#          time_boost,
#          sex,age,lbb_hiv_result,site_id, countryid, bmi, z_score, toggle_bmi)  %>%
#   mutate(time_boost=ifelse(patid %in% Missing_MVA,10000,time_boost))  %>% # for 21 patients without boost of MVA, put time boost at 10000  
#   filter(!is.na(real_time)&!is.na(anti_ebov_gp_igg_log) & !is.na(time_boost))
# 
# test2 %>% anti_join(test3, by)