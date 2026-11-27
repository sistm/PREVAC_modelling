library(tidyverse)

setwd("/home/rstudio/PREVAC Antibody Modelling")

library(lixoftConnectors) 
initializeLixoftConnectors(software = "monolix", path = "/usr/local/Lixoft/MonolixSuite2024R1/")


delta_V <- data.frame(delta_V=c(0.01,0.025,0.05,0.075,0.1,0.125,0.15,0.2,0.3,0.4,0.5))
delta_S <- data.frame(delta_S=c(0.01,0.015,0.025,0.05,0.075,0.1,0.15,0.175,0.2))
delta_V %>% cross_join(delta_S) %>% mutate(Id= row_number())
Params <- as.data.frame(delta_V %>% cross_join(delta_S) %>% mutate(Id= row_number() ))
Params[,3]

for (id in 1:length(Params[,3])) { 

  newProject(modelFile = "Code/Models mlxtran code/Biphasic replicative one dose.txt",
             data = list(dataFile= "Data/Processed/Prevac_rVSV_single.csv",
                         headerTypes = c("id",
                                         "time",
                                         "observation",
                                         "cens",
                                         "regressor",
                                         "regressor",
                                         "regressor"),
                         observationTypes = "continuous",
                         mapping = list(list(data="1",
                                             prediction="log_Ab",
                                             model= "y1")))
  )

  project_name <- paste0("Output/Models/Exploratory/rVSV/Single dose/Main model/Likelihood profiles/delta_V delta_S ",Params[id,3])
  print(project_name)
  print(paste0("Delta_V = ",Params[id,1]," Delta_S = ",Params[id,2]))
  saveProject(project_name)

  setPopulationParameterInformation(delta_V_pop = list(initialValue =  Params[id,1], method = "FIXED"),
                                    k_S_pop = list(initialValue =  83.8, method = "MLE"),
                                    k_L_pop = list(initialValue =  4.99, method = "MLE"),
                                    delta_S_pop = list(initialValue =  Params[id,2], method = "FIXED"),
                                    delta_L_pop = list(initialValue =  0.000125, method = "FIXED"),
                                    v_pop = list(initialValue =  1, method = "FIXED"),
                                    F_mu_LS_pop = list(initialValue =  1, method = "FIXED"),
                                    delta_Ab_pop = list(initialValue =  0.029, method = "FIXED")
  )
  setIndividualParameterVariability(delta_V = FALSE,
                                    k_S = TRUE,
                                    k_L = TRUE,
                                    delta_S = FALSE,
                                    delta_L = FALSE,
                                    v = TRUE,
                                    F_mu_LS = FALSE,
                                    delta_Ab = FALSE)
  setIndividualParameterDistribution(delta_V = "logNormal",
                                     k_S = "logNormal",
                                     k_L = "logNormal",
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


