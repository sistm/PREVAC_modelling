library(tidyverse)

setwd("/home/rstudio/PREVAC Antibody Modelling")

library(lixoftConnectors) 
initializeLixoftConnectors(software = "monolix", path = "/usr/local/Lixoft/MonolixSuite2024R1/")


delta_V2 <- data.frame(delta_V2=c(0.01,0.05,0.1,0.125,0.15,0.175,0.2,0.25,0.3,0.35,0.4,0.45,0.5,0.55,0.6,0.7,1,5,10))
delta_V2 %>% mutate(Id= row_number())
Params <- as.data.frame(delta_V2 %>% mutate(Id= row_number() ))
Params[,2]

for (id in 1:length(Params[,2])) {
  
  newProject(modelFile = "Code/Models mlxtran code/Biphasic replicative boosted.txt",
             data = list(dataFile= "Data/Processed/Prevac_rVSV_pooled.csv",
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
  
  project_name <- paste0("Output/Models/Exploratory/rVSV/Pooled groups/Main model/Delta_V2 likelihood profiling/Delta_V2 ",Params[id,2])
  print(project_name)
  
  setPopulationParameterInformation(delta_V1_pop = list(initialValue =  0.1, method = "FIXED"), ## Set to best value as per likelihood profile
                                    delta_V2_pop = list(initialValue =  Params[id,1], method = "FIXED"),
                                    k_S1_pop = list(initialValue =  83.8, method = "MLE"),
                                    k_S2_pop = list(initialValue =  83.8, method = "MLE"),
                                    k_L1_pop = list(initialValue =  4.99, method = "MLE"),
                                    k_L2_pop = list(initialValue =  4.99, method = "MLE"),
                                    delta_S_pop = list(initialValue =  0.075, method = "FIXED"), ## Set to Jumbong's value
                                    delta_L_pop = list(initialValue =  0.0002, method = "FIXED"),
                                    v_pop = list(initialValue =  1, method = "FIXED"),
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
  getContinuousObservationModel()
  getPopulationParameterInformation()
  
  saveProject()
  
  runPopulationParameterEstimation()
  iter <- getSAEMiterations()
  print(paste0("Iterations in exploratory phase: ",iter$iterationNumbers[1]))
  print(paste0("Iterations in smoothing phase: ",iter$iterationNumbers[2]))
  runConditionalModeEstimation()
  runConditionalDistributionSampling()
  runStandardErrorEstimation()
  runLogLikelihoodEstimation()
  
  saveProject()
  
  print("Model run finished")
}