library(tidyverse) #v2.0.0 with R 4.5.3
library(tableone) #v0.13.2 with r 4.5.3

# with Ad26-rVSV
Prevac_Ad26_MVA <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Data/Processed/Prevac_Ad26_MVA.csv") %>% 
  mutate(arm="Ad26-MVA",
         arm2 = "Ad26-MVA")
#without Ad26-rVSV
Prevac_Ad26_MVA <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Data/Processed/Prevac_Ad26_MVA_final.csv") %>% 
  mutate(arm="Ad26-MVA",
         arm2 = "Ad26-MVA")


#Prevac_Ad26_MVA <- read.csv("Datasets/Prevac_arm1_withsingledose.csv") %>% mutate(arm="Ad26-MVA") # (AA) ne trouve pas la bdd
Prevac_rVSV_pooled <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Data/Processed/Prevac_rVSV_pooled.csv") %>% 
  mutate(arm="rVSV",
         arm2 = case_when(time_boost == 10000 ~ "rVSV",
                          time_boost != 10000 ~ "rVSV-Booster"))

PREVAC_TABLE <- bind_rows(Prevac_Ad26_MVA,Prevac_rVSV_pooled) %>% 
  group_by(patid) %>% 
  filter(row_number()==1) %>% 
  ungroup() %>% 
  mutate(Country = case_match(countryid,
                              1 ~ "Guinea",
                              2 ~ "Liberia",
                              3 ~ "Sierra Leone",
                              5 ~ "Mali"
                              ),
         Site= case_match(site_id,
                          1 ~ "Landreah",
                          2 ~ "Mafèrinyah",
                          3 ~ "Rdemption Hospital",
                          4 ~ "Mambolo",
                          5 ~ "UCRC",
                          6 ~ "CVD"
                          ),
         Age_cat = case_when(age < 5 ~ "[0 ; 5[",
                             age >= 5 & age < 12 ~ "[5 ; 12 [",
                             age >= 12 & age < 18 ~ "[12 ; 18[",
                             age >= 18 ~ "Adults"
         ),
         "HIV positivity"=ifelse(lbb_hiv_result==1,"Y","N"),
         bmi = as.double(bmi)+22, #car dans la bdd, BMI centré sur 22
         'BMI Z_score'=ifelse(age<18,z_score,NA)) %>% 
  select(Country, 
         Site,
         arm,
         arm2,
         Sex=sex, 
         Age=age,
         Age_cat,
         BMI=bmi,
         'BMI Z_score',
         "HIV positivity",
         "Baseline antibodies"=cov_ab0_yn) %>% 
  mutate(BMI=ifelse(Age<18,NA,BMI))

PREVAC_TABLE$Sex <- as.factor(PREVAC_TABLE$Sex)
PREVAC_TABLE$Age <- as.numeric(PREVAC_TABLE$Age)




CreateTableOne(data=PREVAC_TABLE, strata = "arm", vars = c("Sex", 
                                                           "Age",
                                                           "Age_cat",
                                                           "BMI", 
                                                           'BMI Z_score',
                                                           "Country", 
                                                           "Site", 
                                                           "HIV positivity",  
                                                           "Baseline antibodies"))

Table1 = CreateTableOne(data=PREVAC_TABLE, strata = "arm", vars = c("Sex", 
                                                                    "Age",
                                                                    "Age_cat",
                                                                    "BMI", 
                                                                    'BMI Z_score',
                                                                    "Country", 
                                                                    "Site", 
                                                                    "HIV positivity",  
                                                                    "Baseline antibodies"))

Tab1print <- print(Table1, noSpaces = TRUE)
#write.csv(Tab1print, file = "Output/Tables/Table 1.csv")


#all population
CreateTableOne(data=PREVAC_TABLE, strata = "arm", vars = c("Sex", 
                                                           "Age",
                                                           "Age_cat",
                                                           "BMI", 
                                                           'BMI Z_score',
                                                           "Country", 
                                                           "Site", 
                                                           "HIV positivity",  
                                                           "Baseline antibodies"))

Table2 = CreateTableOne(data=PREVAC_TABLE, vars = c("Sex",
                                                    "Age",
                                                    "Age_cat",
                                                    "BMI",
                                                    'BMI Z_score',
                                                    "Country", 
                                                    "Site", 
                                                    "HIV positivity",
                                                    "Baseline antibodies"))

Tab2print <- print(Table2, noSpaces = TRUE)

# rVSV and rVSV-Booster separeted


CreateTableOne(data=PREVAC_TABLE, strata = "arm2", vars = c("Sex", 
                                                           "Age",
                                                           "Age_cat",
                                                           "BMI", 
                                                           'BMI Z_score',
                                                           "Country", 
                                                           "Site", 
                                                           "HIV positivity",  
                                                           "Baseline antibodies"))

Table3 = CreateTableOne(data=PREVAC_TABLE, strata = "arm2", vars = c("Sex", 
                                                                    "Age",
                                                                    "Age_cat",
                                                                    "BMI", 
                                                                    'BMI Z_score',
                                                                    "Country", 
                                                                    "Site", 
                                                                    "HIV positivity",  
                                                                    "Baseline antibodies"))

Tab3print <- print(Table3, noSpaces = TRUE)

write.csv(Tab3print, file = "~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Tables/Table 1 final.csv")
