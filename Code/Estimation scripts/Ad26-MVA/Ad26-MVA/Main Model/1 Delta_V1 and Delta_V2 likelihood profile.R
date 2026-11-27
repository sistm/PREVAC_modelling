library(tidyverse)

setwd("/home/rstudio/PREVAC Antibody Modelling")

library(lixoftConnectors) 
initializeLixoftConnectors(software = "monolix", path = "/usr/local/Lixoft/MonolixSuite2023R1/")


delta_V1 <- data.frame(delta_V1=c(0.05,0.06,0.075,0.09,0.1,0.15,0.25,0.4,0.5))
delta_V2 <- data.frame(delta_V2=c(0.1,0.25,0.4,0.5,0.6,0.75,0.9,01))
delta_V1 %>% cross_join(delta_V2) %>% mutate(Id= row_number())
Params <- as.data.frame(delta_V1 %>% cross_join(delta_V2) %>% mutate(Id= row_number() ))
Params[,3]

for (id in 68:length(Params[,3])) { 

  newProject(modelFile = "Code/Models mlxtran code/Biphasic replicative heterologous.txt",
             data = list(dataFile= "Data/Processed/Prevac_Ad26_MVA.csv",
                         headerTypes = c("id",
                                         "time",
                                         "observation",
                                         "cens",
                                         "regressor",
                                         "regressor",
                                         "regressor",
                                         "regressor",
                                         "catcov",
                                         "contcov",
                                         "catcov",
                                         "catcov",
                                         "catcov",
                                         "contcov",
                                         "contcov",
                                         "contcov",
                                         "catcov",
                                         "catcov"
                         ),
                         observationTypes = "continuous",
                         mapping = list(list(data="1",
                                             prediction="log_Ab",
                                             model= "y1")))
  )

  project_name <- paste0("Output/Models/Exploratory/Ad26-MVA/Main model/Likelihood profiles/delta_V1 delta_V2 ",Params[id,3])
  print(project_name)
  print(paste0("Delta_V1 = ",Params[id,1]," Delta_V2 = ",Params[id,2]))
  saveProject(project_name)

  setPopulationParameterInformation(delta_V1_pop = list(initialValue =  Params[id,1], method = "FIXED"),
                                    delta_V2_pop = list(initialValue =  Params[id,2], method = "FIXED"),
                                    k_S1_pop = list(initialValue =  1, method = "MLE"),
                                    k_S2_pop = list(initialValue =  202, method = "MLE"),
                                    delta_S_pop = list(initialValue = 0.33, method = "FIXED"),
                                    k_L1_pop = list(initialValue =  1, method = "MLE"),
                                    k_L2_pop = list(initialValue =  0.08, method = "MLE"),
                                    delta_L_pop = list(initialValue =  0.000125, method = "FIXED"),
                                    v_pop = list(initialValue =  1.87, method = "MLE"),
                                    F_mu_LS_pop = list(initialValue =  1, method = "FIXED"),
                                    delta_Ab_pop = list(initialValue =  0.029, method = "FIXED")
  )
  
  setIndividualParameterVariability(delta_V1 = FALSE,
                                    delta_V2 = FALSE,
                                    k_S1 = TRUE,
                                    k_S2 = TRUE,
                                    k_L1 = TRUE,
                                    k_L2 = TRUE,
                                    delta_S = FALSE,
                                    delta_L = FALSE,
                                    v = TRUE,
                                    F_mu_LS = FALSE,
                                    delta_Ab = FALSE)
  setIndividualParameterDistribution(delta_V1 = "logNormal",
                                     delta_V2 = "logNormal",
                                     k_S1 = "logNormal",
                                     k_S2 = "logNormal",
                                     k_L1 = "logNormal",
                                     k_L2 = "logNormal",
                                     delta_S = "logNormal",
                                     delta_L = "logNormal",
                                     v = "logNormal",
                                     F_mu_LS = "logNormal",
                                     delta_Ab = "logNormal")
  setErrorModel(anti_ebov_gp_igg_log = "constant")

  saveProject()

  runPopulationParameterEstimation()
  iter <- getSAEMiterations()
  print(project_name)
  print(paste0("Iterations in exploratory phase: ",iter$iterationNumbers[1]))
  print(paste0("Iterations in smoothing phase: ",iter$iterationNumbers[2]))
  runConditionalModeEstimation()
  runConditionalDistributionSampling()
  runStandardErrorEstimation()
  runLogLikelihoodEstimation()

  saveProject()


}


