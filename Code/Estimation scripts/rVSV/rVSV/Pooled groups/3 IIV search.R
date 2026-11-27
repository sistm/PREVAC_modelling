library(tidyverse)

setwd("/home/rstudio/PREVAC Antibody Modelling")

library(lixoftConnectors) 
initializeLixoftConnectors(software = "monolix", path = "/usr/local/Lixoft/MonolixSuite2024R1/")

#### Step 1 ####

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

saveProject("Output/Models/Exploratory/rVSV/Pooled groups/Main model/IIV search/Step 1/IIV v")

isProjectLoaded()
getMapping()

setPopulationParameterInformation(delta_V1_pop = list(initialValue =  0.1, method = "FIXED"), ## Set to best value as per likelihood profile
                                  delta_V2_pop = list(initialValue =  5, method = "FIXED"),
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
                                  k_L2 = FALSE,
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

print("Model run finished: IIV on nu")

saveProject("Output/Models/Exploratory/rVSV/Pooled groups/Main model/IIV search/Step 1/IIV delta_S")
setIndividualParameterVariability(delta_V1 = FALSE,
                                  delta_V2 = FALSE,
                                  k_S1 = TRUE,
                                  k_S2 = TRUE,
                                  k_L1 = TRUE,
                                  k_L2 = FALSE,
                                  delta_S = TRUE,
                                  delta_L = FALSE,
                                  v = FALSE,
                                  F_mu_LS = FALSE,
                                  delta_Ab = FALSE)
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

print("Model run finished: IIV on delta_S")

saveProject("Output/Models/Exploratory/rVSV/Pooled groups/Main model/IIV search/Step 1/IIV delta_Ab")
setIndividualParameterVariability(delta_V1 = FALSE,
                                  delta_V2 = FALSE,
                                  k_S1 = TRUE,
                                  k_S2 = TRUE,
                                  k_L1 = TRUE,
                                  k_L2 = FALSE,
                                  delta_S = FALSE,
                                  delta_L = FALSE,
                                  v = FALSE,
                                  F_mu_LS = FALSE,
                                  delta_Ab = TRUE)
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
print("Model run finished: IIV on delta_Ab")

#### Step 2 ####

saveProject("Output/Models/Exploratory/rVSV/Pooled groups/Main model/IIV search/Step 2/IIV v minus IIV k_L1")
setIndividualParameterVariability(delta_V1 = FALSE,
                                  delta_V2 = FALSE,
                                  k_S1 = TRUE,
                                  k_S2 = TRUE,
                                  k_L1 = FALSE,
                                  k_L2 = FALSE,
                                  delta_S = FALSE,
                                  delta_L = FALSE,
                                  v = TRUE,
                                  F_mu_LS = FALSE,
                                  delta_Ab = FALSE)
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

print("Model run finished: IIV v minus IIV k_L1")

saveProject("Output/Models/Exploratory/rVSV/Pooled groups/Main model/IIV search/Step 2/IIV v minus IIV k_S2")

setIndividualParameterVariability(delta_V1 = FALSE,
                                  delta_V2 = FALSE,
                                  k_S1 = TRUE,
                                  k_S2 = FALSE,
                                  k_L1 = TRUE,
                                  k_L2 = FALSE,
                                  delta_S = FALSE,
                                  delta_L = FALSE,
                                  v = TRUE,
                                  F_mu_LS = FALSE,
                                  delta_Ab = FALSE)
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

print("Model run finished: IIV v minus IIV k_S2")

#### Step 3 ####

saveProject("Output/Models/Exploratory/rVSV/Pooled groups/Main model/IIV search/Step 3/IIV delta_S")

setIndividualParameterVariability(delta_V1 = FALSE,
                                  delta_V2 = FALSE,
                                  k_S1 = TRUE,
                                  k_S2 = TRUE,
                                  k_L1 = TRUE,
                                  k_L2 = FALSE,
                                  delta_S = TRUE,
                                  delta_L = FALSE,
                                  v = TRUE,
                                  F_mu_LS = FALSE,
                                  delta_Ab = FALSE)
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

print("Model run finished: IIV delta_S")

saveProject("Output/Models/Exploratory/rVSV/Pooled groups/Main model/IIV search/Step 3/IIV delta_Ab")

setIndividualParameterVariability(delta_V1 = FALSE,
                                  delta_V2 = FALSE,
                                  k_S1 = TRUE,
                                  k_S2 = TRUE,
                                  k_L1 = TRUE,
                                  k_L2 = FALSE,
                                  delta_S = FALSE,
                                  delta_L = FALSE,
                                  v = TRUE,
                                  F_mu_LS = FALSE,
                                  delta_Ab = TRUE)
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

print("Model run finished: IIV delta_Ab")

saveProject("Output/Models/Exploratory/rVSV/Pooled groups/Main model/IIV search/Step 3/IIV delta_Ab minus k_L1")

setIndividualParameterVariability(delta_V1 = FALSE,
                                  delta_V2 = FALSE,
                                  k_S1 = TRUE,
                                  k_S2 = TRUE,
                                  k_L1 = FALSE,
                                  k_L2 = FALSE,
                                  delta_S = FALSE,
                                  delta_L = FALSE,
                                  v = TRUE,
                                  F_mu_LS = FALSE,
                                  delta_Ab = TRUE)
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

print("Model run finished: IIV delta_Ab minus k_L1")

