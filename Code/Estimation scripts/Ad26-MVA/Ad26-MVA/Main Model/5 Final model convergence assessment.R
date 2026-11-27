library(tidyverse)

setwd("/home/rstudio/PREVAC Antibody Modelling")

library(lixoftConnectors) 
initializeLixoftConnectors(software = "monolix", path = "/usr/local/Lixoft/MonolixSuite2024R1/")

loadProject("Output/Models/Final/Ad26_MVA.mlxtran")

getAssessmentSettings()
Assess_Settings <- getAssessmentSettings()

print("Assessment settings pulled")

Assess_Settings$nbRuns = 5
print("Number of runs set")
Assess_Settings$extendedEstimation = T
print("Extended estimation [ON]")
Assess_Settings$initialParameters$fixed = c(T,T,
                                            F,F,
                                            T,T,
                                            F,F,
                                            T,
                                            T,
                                            T,T)
print("Parameters to assess set")
Assess_Settings$initialParameters$min = c(NA,NA,
                                          0.01,10,
                                          NA,NA,
                                          0.1,0.01,
                                          NA,
                                          NA,
                                          NA,NA)
print("Lower boundary set")
Assess_Settings$initialParameters$max=c(NA,NA,
                                        100,1000,
                                        NA,NA,
                                        100,100,
                                        NA,
                                        NA,
                                        NA,NA)
print("Upper boundary set")
print("Assessment settings loaded")
print(Assess_Settings)

runAssessment(settings = Assess_Settings)
saveProject()
