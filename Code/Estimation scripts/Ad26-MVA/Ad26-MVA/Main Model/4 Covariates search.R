#library(tidyverse)

setwd("/home/rstudio/PREVAC Antibody Modelling")

library(lixoftConnectors) 
initializeLixoftConnectors(software = "monolix", path = "/usr/local/Lixoft/MonolixSuite2024R1/")
library(Rsmlx)
library(foreach)
library(doParallel)
library(sharp)
library(latex2exp)

#### Baseline model estimation ####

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
                                       "catcov",
                                       "catcov"
                       ),
                       observationTypes = "continuous",
                       mapping = list(list(data="1",
                                           prediction="log_Ab",
                                           model= "y1")))
)

saveProject("Output/Models/Exploratory/Ad26-MVA/Main model/Covariates search/Baseline")

setPopulationParameterInformation(delta_V1_pop = list(initialValue =  0.125, method = "FIXED"),
                                  delta_V2_pop = list(initialValue =  0.40, method = "FIXED"),
                                  k_S1_pop = list(initialValue =  1, method = "MLE"),
                                  k_S2_pop = list(initialValue =  202, method = "MLE"),
                                  delta_S1_pop = list(initialValue = 0.14, method = "FIXED"),
                                  delta_S2_pop = list(initialValue = 0.33, method = "FIXED"),
                                  k_L1_pop = list(initialValue =  1, method = "MLE"),
                                  k_L2_pop = list(initialValue =  0.08, method = "MLE"),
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
                                  delta_S1 = FALSE,
                                  delta_S2 = FALSE,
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
                                   delta_S1 = "logNormal",
                                   delta_S2 = "logNormal",
                                   delta_L = "logNormal",
                                   v = "logNormal",
                                   F_mu_LS = "logNormal",
                                   delta_Ab = "logNormal")
setErrorModel(anti_ebov_gp_igg_log = "constant")
getContinuousObservationModel()
getPopulationParameterInformation()

setPopulationParameterEstimationSettings(variability= "firstStage")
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

print("Model run finished: Ad26/MVA Baseline for covariates search estimated")

#### SAMBA rsmlx Lasso search ####

#detach("package:dplyr", unload = TRUE)
source("LassoSAMBA-master/scripts/modelBuildingFun/updateCov0.R")
source("LassoSAMBA-master/scripts/modelBuildingFun/modelFromSelection.R")
source("LassoSAMBA-master/scripts/modelBuildingFun/covariateModelSelection.reg.R")
source("LassoSAMBA-master/scripts/modelBuildingFun/covariateModelSelection.R")
source("LassoSAMBA-master/scripts/modelBuildingFun/covariateModelSelection.lasso.R")
source("LassoSAMBA-master/scripts/modelBuildingFun/applyMethodLasso.R")
source("LassoSAMBA-master/scripts/modelBuildingFun/buildmlx.R")
# library(LSAMBA)

Project <- "Output/Models/Exploratory/Ad26-MVA/Main model/Covariates search/Baseline.mlxtran"
Project_Lasso <- "Output/Models/Final/Ad26_MVA.mlxtran"

sink(file = "Output/Models/Exploratory/Ad26-MVA/Main model/Covariates search/Output SAMBA Lasso.txt")
buildmlx.res2 <- buildmlx(project = Project, final.project= Project_Lasso, model= "covariate", covToTest = c("sex","lbb_hiv_result","countryid","cov_ab0_yn","age_class","bmi","z_score"),
                          test= F, buildMethod="lasso", FDR_thr=0.25, p.max=1)
print(buildmlx.res2)

sink(file = NULL)
print("Rsmlx SAMBA Lasso search done")