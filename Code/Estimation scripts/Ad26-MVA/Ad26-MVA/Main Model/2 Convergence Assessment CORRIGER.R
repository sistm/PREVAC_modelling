library(tidyverse)

setwd("/home/rstudio/PREVAC Antibody Modelling")

library(lixoftConnectors) 
initializeLixoftConnectors(software = "monolix", path = "/usr/local/Lixoft/MonolixSuite2024R1/")

#### Initial Model run ####
print("Initial Model run")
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

saveProject("Output/Models/Exploratory/Ad26-MVA/Main model/Convergence Assessments/Step 1 Initial")

setPopulationParameterInformation(delta_V1_pop = list(initialValue =  0.1, method = "FIXED"),
                                  delta_V2_pop = list(initialValue =  0.4, method = "FIXED"),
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

#### Initial Model Convergence Assessment ####
print("Initial Model Assessment")
getAssessmentSettings()
Assess_Settings <- getAssessmentSettings()

print("Assessment settings pulled")

Assess_Settings$nbRuns = 5
print("Number of runs set")
Assess_Settings$extendedEstimation = T
print("Extended estimation [ON]")
Assess_Settings$initialParameters$fixed = c(T,T,
                                            F,F,
                                            T,
                                            F,F,
                                            T,
                                            T,
                                            T,T)
print("Parameters to assess set")
Assess_Settings$initialParameters$min = c(NA,NA,
                                          0.01,10,
                                          NA,
                                          0.1,0.01,
                                          NA,
                                          NA,
                                          NA,NA)
print("Lower boundary set")
Assess_Settings$initialParameters$max=c(NA,NA,
                                        100,1000,
                                        NA,
                                        100,100,
                                        NA,
                                        NA,
                                        NA,NA)
print("Upper boundary set")
print("Assessment settings loaded")
print(Assess_Settings)

runAssessment(settings = Assess_Settings)
saveProject()

# #### Mu fixed ####
# print("Mu fixed estimation run")
# 
# newProject(modelFile = "Code/Models mlxtran code/Biphasic replicative heterologous.txt",
#            data = list(dataFile= "Data/Processed/Prevac_Ad26_MVA.csv",
#                        headerTypes = c("id",
#                                        "time",
#                                        "observation",
#                                        "cens",
#                                        "regressor",
#                                        "regressor",
#                                        "regressor",
#                                        "regressor",
#                                        "catcov",
#                                        "contcov",
#                                        "catcov",
#                                        "catcov",
#                                        "catcov",
#                                        "contcov",
#                                        "contcov",
#                                        "contcov",
#                                        "catcov",
#                                        "catcov"
#                        ),
#                        observationTypes = "continuous",
#                        mapping = list(list(data="1",
#                                            prediction="log_Ab",
#                                            model= "y1")))
# )
# saveProject("Output/Models/Exploratory/Ad26-MVA/Main model/Convergence Assessments/Step 2 Mu fixed")
# setPopulationParameterInformation(delta_V1_pop = list(initialValue =  0.1, method = "FIXED"),
#                                   delta_V2_pop = list(initialValue =  0.4, method = "FIXED"),
#                                   k_S1_pop = list(initialValue =  1, method = "MLE"),
#                                   k_S2_pop = list(initialValue =  202, method = "MLE"),
#                                   delta_S_pop = list(initialValue = 0.33, method = "FIXED"),
#                                   k_L1_pop = list(initialValue =  1, method = "MLE"),
#                                   k_L2_pop = list(initialValue =  0.08, method = "MLE"),
#                                   delta_L_pop = list(initialValue =  0.000125, method = "FIXED"),
#                                   v_pop = list(initialValue =  1.87, method = "FIXED"),
#                                   F_mu_LS_pop = list(initialValue =  1, method = "FIXED"),
#                                   delta_Ab_pop = list(initialValue =  0.029, method = "FIXED")
# )
# 
# setIndividualParameterVariability(delta_V1 = FALSE,
#                                   delta_V2 = FALSE,
#                                   k_S1 = TRUE,
#                                   k_S2 = TRUE,
#                                   k_L1 = TRUE,
#                                   k_L2 = TRUE,
#                                   delta_S = FALSE,
#                                   delta_L = FALSE,
#                                   v = FALSE,
#                                   F_mu_LS = FALSE,
#                                   delta_Ab = FALSE)
# saveProject()
# setIndividualParameterDistribution(delta_V1 = "logNormal",
#                                    delta_V2 = "logNormal",
#                                    k_S1 = "logNormal",
#                                    k_S2 = "logNormal",
#                                    k_L1 = "logNormal",
#                                    k_L2 = "logNormal",
#                                    delta_S = "logNormal",
#                                    delta_L = "logNormal",
#                                    v = "logNormal",
#                                    F_mu_LS = "logNormal",
#                                    delta_Ab = "logNormal")
# setErrorModel(anti_ebov_gp_igg_log = "constant")
# 
# saveProject()
# 
# runPopulationParameterEstimation()
# iter <- getSAEMiterations()
# print(paste0("Iterations in exploratory phase: ",iter$iterationNumbers[1]))
# print(paste0("Iterations in smoothing phase: ",iter$iterationNumbers[2]))
# runConditionalModeEstimation()
# runConditionalDistributionSampling()
# runStandardErrorEstimation()
# runLogLikelihoodEstimation()
# 
# print("Mu fixed Assessment")
# runAssessment(settings = Assess_Settings)
# saveProject()
# 
# #### No IIV on k_L2 ####
# print("Mu and IIV k_L2 fixed estimation run")
# newProject(modelFile = "Code/Models mlxtran code/Biphasic replicative heterologous.txt",
#            data = list(dataFile= "Data/Processed/Prevac_Ad26_MVA.csv",
#                        headerTypes = c("id",
#                                        "time",
#                                        "observation",
#                                        "cens",
#                                        "regressor",
#                                        "regressor",
#                                        "regressor",
#                                        "regressor",
#                                        "catcov",
#                                        "contcov",
#                                        "catcov",
#                                        "catcov",
#                                        "catcov",
#                                        "contcov",
#                                        "contcov",
#                                        "contcov",
#                                        "catcov",
#                                        "catcov"
#                        ),
#                        observationTypes = "continuous",
#                        mapping = list(list(data="1",
#                                            prediction="log_Ab",
#                                            model= "y1")))
# )
# saveProject("Output/Models/Exploratory/Ad26-MVA/Main model/Convergence Assessments/Step 3 Mu and IIV k_L2 fixed")
# setPopulationParameterInformation(delta_V1_pop = list(initialValue =  0.1, method = "FIXED"),
#                                   delta_V2_pop = list(initialValue =  0.4, method = "FIXED"),
#                                   k_S1_pop = list(initialValue =  1, method = "MLE"),
#                                   k_S2_pop = list(initialValue =  202, method = "MLE"),
#                                   delta_S_pop = list(initialValue = 0.33, method = "FIXED"),
#                                   k_L1_pop = list(initialValue =  1, method = "MLE"),
#                                   k_L2_pop = list(initialValue =  0.08, method = "MLE"),
#                                   delta_L_pop = list(initialValue =  0.000125, method = "FIXED"),
#                                   v_pop = list(initialValue =  1.87, method = "FIXED"),
#                                   F_mu_LS_pop = list(initialValue =  1, method = "FIXED"),
#                                   delta_Ab_pop = list(initialValue =  0.029, method = "FIXED")
# )
# 
# setIndividualParameterVariability(delta_V1 = FALSE,
#                                   delta_V2 = FALSE,
#                                   k_S1 = TRUE,
#                                   k_S2 = TRUE,
#                                   k_L1 = TRUE,
#                                   k_L2 = FALSE,
#                                   delta_S = FALSE,
#                                   delta_L = FALSE,
#                                   v = FALSE,
#                                   F_mu_LS = FALSE,
#                                   delta_Ab = FALSE)
# saveProject()
# setIndividualParameterDistribution(delta_V1 = "logNormal",
#                                    delta_V2 = "logNormal",
#                                    k_S1 = "logNormal",
#                                    k_S2 = "logNormal",
#                                    k_L1 = "logNormal",
#                                    k_L2 = "logNormal",
#                                    delta_S = "logNormal",
#                                    delta_L = "logNormal",
#                                    v = "logNormal",
#                                    F_mu_LS = "logNormal",
#                                    delta_Ab = "logNormal")
# setErrorModel(anti_ebov_gp_igg_log = "constant")
# 
# saveProject()
# 
# runPopulationParameterEstimation()
# iter <- getSAEMiterations()
# print(paste0("Iterations in exploratory phase: ",iter$iterationNumbers[1]))
# print(paste0("Iterations in smoothing phase: ",iter$iterationNumbers[2]))
# runConditionalModeEstimation()
# runConditionalDistributionSampling()
# runStandardErrorEstimation()
# runLogLikelihoodEstimation()
# 
# print("Mu and IIV k_L2 fixed Assessment")
# runAssessment(settings = Assess_Settings)
# saveProject()
# 
# #### IIV on Mu ####
# print("Mu and IIV k_L2 fixed, IIV on Mu estimation run")
# newProject(modelFile = "Code/Models mlxtran code/Biphasic replicative heterologous.txt",
#            data = list(dataFile= "Data/Processed/Prevac_Ad26_MVA.csv",
#                        headerTypes = c("id",
#                                        "time",
#                                        "observation",
#                                        "cens",
#                                        "regressor",
#                                        "regressor",
#                                        "regressor",
#                                        "regressor",
#                                        "catcov",
#                                        "contcov",
#                                        "catcov",
#                                        "catcov",
#                                        "catcov",
#                                        "contcov",
#                                        "contcov",
#                                        "contcov",
#                                        "catcov",
#                                        "catcov"
#                        ),
#                        observationTypes = "continuous",
#                        mapping = list(list(data="1",
#                                            prediction="log_Ab",
#                                            model= "y1")))
# )
# saveProject("Output/Models/Exploratory/Ad26-MVA/Main model/Convergence Assessments/Step 4 Mu and IIV k_L2 fixed with IIV on Mu")
# setPopulationParameterInformation(delta_V1_pop = list(initialValue =  0.1, method = "FIXED"),
#                                   delta_V2_pop = list(initialValue =  0.4, method = "FIXED"),
#                                   k_S1_pop = list(initialValue =  1, method = "MLE"),
#                                   k_S2_pop = list(initialValue =  202, method = "MLE"),
#                                   delta_S_pop = list(initialValue = 0.33, method = "FIXED"),
#                                   k_L1_pop = list(initialValue =  1, method = "MLE"),
#                                   k_L2_pop = list(initialValue =  0.08, method = "MLE"),
#                                   delta_L_pop = list(initialValue =  0.000125, method = "FIXED"),
#                                   v_pop = list(initialValue =  1.87, method = "FIXED"),
#                                   F_mu_LS_pop = list(initialValue =  1, method = "FIXED"),
#                                   delta_Ab_pop = list(initialValue =  0.029, method = "FIXED")
# )
# 
# setIndividualParameterVariability(delta_V1 = FALSE,
#                                   delta_V2 = FALSE,
#                                   k_S1 = TRUE,
#                                   k_S2 = TRUE,
#                                   k_L1 = TRUE,
#                                   k_L2 = FALSE,
#                                   delta_S = FALSE,
#                                   delta_L = FALSE,
#                                   v = TRUE,
#                                   F_mu_LS = FALSE,
#                                   delta_Ab = FALSE)
# saveProject()
# setIndividualParameterDistribution(delta_V1 = "logNormal",
#                                    delta_V2 = "logNormal",
#                                    k_S1 = "logNormal",
#                                    k_S2 = "logNormal",
#                                    k_L1 = "logNormal",
#                                    k_L2 = "logNormal",
#                                    delta_S = "logNormal",
#                                    delta_L = "logNormal",
#                                    v = "logNormal",
#                                    F_mu_LS = "logNormal",
#                                    delta_Ab = "logNormal")
# setErrorModel(anti_ebov_gp_igg_log = "constant")
# 
# saveProject()
# 
# runPopulationParameterEstimation()
# iter <- getSAEMiterations()
# print(paste0("Iterations in exploratory phase: ",iter$iterationNumbers[1]))
# print(paste0("Iterations in smoothing phase: ",iter$iterationNumbers[2]))
# runConditionalModeEstimation()
# runConditionalDistributionSampling()
# runStandardErrorEstimation()
# runLogLikelihoodEstimation()
# 
# print("Mu and IIV k_L2 fixed IIV on k_L2 Assessment")
# runAssessment(settings = Assess_Settings)
# saveProject()
