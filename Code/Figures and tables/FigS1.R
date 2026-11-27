rm(list=ls())


# --- PACKAGES --- #
library(deSolve)  # package for ODE
library(ggplot2)
library(tidyverse)
library(dplyr)
library(scales)
library(ggprism)
# ---------------- #


# Definition of new operator: not in
'%notin%' <- Negate('%in%') 


Replicative_Model <- function(t,state,parameters){
  if (t<56) {
    ti = t
    delta_Vi = parameters$delta_V1
    k_Si = parameters$k_S1
    k_Li = parameters$k_L1
  }else{
    ti = t - 56
    delta_Vi = parameters$delta_V2
    k_Si = parameters$k_S2
    k_Li = parameters$k_L2
  }
  with(as.list(c(state,parameters)),{
    #dA <- (1 * exp(-delta_Vi*ti)) - delta_Vi*((1 * exp(-delta_Vi*ti)) + (A - (1 * exp(-delta_Vi*ti))))
    dA <- (1 * exp(-delta_Vi*ti)) - delta_Vi*A
    dS <- k_Si * A - delta_S * S
    dL <- k_Li * A - delta_L * L
    dAb <- mu * (L+S) - delta_Ab * Ab
    list(c(dA,dS,dL,dAb))
  })
}

Init_conditions_function <- function(params,t){
  
  A_0 = 1
  S_0 = 0
  L_0 = 0
  Ab_0 = 0
  
  state <-c(A=A_0, S=S_0, L=L_0, Ab=Ab_0)
  return(state)
}

# ---------------------------------------------------------------- #
# ------------------------ DATA SIMULATION ----------------------- #
# ---------------------------------------------------------------- #


# Definition of times
# -------------------
T0 <- 0     # Initial time of data simulation
dt_ode <- 0.1  # resolution time used inside ode resolution function
dt_data <- 0.1  # Time interval for recorded data
Tf <- 365 # Final time of ode resolution
Times_ode <- seq(T0,Tf,by=dt_ode)
Times_data <- seq(T0,Tf,by=dt_data)

delta_V1 <- data.frame(delta_V1=c(0.125))
delta_V2 <- data.frame(delta_V2=c(0.40))
k_S1 <- data.frame(k_S1=c(0.50))
k_S2 <- data.frame(k_S2=c(173))
delta_S <- data.frame(delta_S=c(0.14))
k_L1 <- data.frame(k_L1=c(0.08))
k_L2 <- data.frame(k_L2=c(0.30))
delta_L <- data.frame(delta_L=c(0.0002))
mu <- data.frame(mu=c(1))
delta_Ab <- data.frame(delta_Ab=c(0.029))

Params <- data.frame(delta_V1,delta_V2,k_S1,k_S2,delta_S,k_L1,k_L2,delta_L,mu,delta_Ab)

Params_ref <- Params


# ---- Fonction Quentin adaptée :D
addParams <- function(params.df,params.ref, tested.params) {
  # params.df : data.frame avec la liste des paramètres à répliquer et auquel ajouter les nouveaux paramètres à tester
  # params.ref : data.frame avec la liste des paramètres à répoliquer de référence
  # fixed.params : liste ayant comme nom, le nom du paramètre dont on veut fixer la valeur pour les prochains tests
  # tested.params : liste ayant comme nom, le nom du paramètre dont on veut tester la sensibilité
  # la variable "var" et la variable "value" doivent être présentes dans le data frame et prennent la valeur du nom du 
  #   paramètre testé + la valeur du paramètre divisé par son maximum dans le vecteur de valeur à tester.
  

  prop <- c(0.2,0.5,1,2,5)
  
  tested_list <- prop*rep(tested.params[[1]],length(prop))
  
  if (length(tested_list) != 1) {
    
    nb_test <- length(tested_list)
    
    nb.strt <- nrow(params.df) + 1
    nb.end <- nrow(params.df) + nb_test
    # Upload dataframe
    params.df[nb.strt:nb.end,] <- params.df[nrow(params.ref), ]
    # Add new values
    
    params.df[nb.strt:nb.end, names(tested.params)] <- tested_list
    params.df[nb.strt:nb.end, "var"] <- names(tested.params)
    params.df[nb.strt:nb.end, "value"] <-  prop
    
    return(params.df)
  }
}

Params <- addParams(params.df = Params,
                    params.ref = Params_ref,
                    tested.params = delta_V1)
Params <- addParams(params.df = Params,
                    params.ref = Params_ref,
                    tested.params = delta_V2)
Params <- addParams(params.df = Params,
                    params.ref = Params_ref,
                    tested.params = k_S1)
Params <- addParams(params.df = Params,
                    params.ref = Params_ref,
                    tested.params = k_S2)
Params <- addParams(params.df = Params,
                    params.ref = Params_ref,
                    tested.params = delta_S)
Params <- addParams(params.df = Params,
                    params.ref = Params_ref,
                    tested.params = k_L1)
Params <- addParams(params.df = Params,
                    params.ref = Params_ref,
                    tested.params = k_L2)
Params <- addParams(params.df = Params,
                    params.ref = Params_ref,
                    tested.params = delta_L)
Params <- addParams(params.df = Params,
                    params.ref = Params_ref,
                    tested.params = mu)
Params <- addParams(params.df = Params,
                    params.ref = Params_ref,
                    tested.params = delta_Ab)


Params <- Params[-1,]


Params <- Params %>% mutate(Id = row_number())

Patients <- unique(Params$Id)

# Record variables 
# ----------------
Init_conditions <- as.data.frame(matrix(NA,ncol=5,nrow=length(Patients)))
colnames(Init_conditions) <- c("id","A","S","L","Ab")

Temporal_dynamics <- as.data.frame(matrix(NA,ncol=6,nrow=0))
colnames(Temporal_dynamics) <- c("id","time","A","S","L","Ab")

for(pat in 1:length(Patients)){
  
  params <- Params[pat,]
  print(pat)
  print(params)
  
  # Simulation of intial conditions
  state_pat <- Init_conditions_function(params,Times_ode[1])
  # Data simulation with ode
  out <- as.data.frame(lsoda(y=state_pat,times=Times_ode,func=Replicative_Model,parms=params,atol=1e-8,rtol=1e-6))
  # Addition of results based on ode results
  
  # Selection of data we want to record
  Dynamics <- out[which(out$time %in% Times_data),]
  
  # Merge of results
  Init_conditions$id[pat] <- Patients[pat]
  Init_conditions[pat,2:ncol(Init_conditions)] <- state_pat
  Temporal_dynamics <- rbind(Temporal_dynamics,
                             cbind(id=rep(Patients[pat],nrow(Dynamics)),
                                   Dynamics[,c("time","A","S","L","Ab")],stringsAsFactors=FALSE))
  print(dim(Temporal_dynamics))
}

# ---------------------------------------------------------------- #
# ----------------------------- PLOT ----------------------------- #
# ---------------------------------------------------------------- #

Temporal_dynamics$id <- factor(Temporal_dynamics$id)

Temporal_dynamics_plot <- Temporal_dynamics %>% 
  left_join(Params %>% mutate(id=as.factor(Id)) %>% select(-Id), by="id") %>%
  mutate(Vaccine= A,
         Delta=paste0("deltaV=",delta_V1))

custom_colors <- c(
#  "0.1" = "",
#  "0.13" = "",
  "0.2" = "#6F2DAB",
  "0.5" = "blue",
  "1" = "chartreuse3",
  "2" = "darkgoldenrod1",
  "5" = "darkorange"#,
#  "7.5" = "orange",
#  "10" = ""
)

Temporal_dynamics_plot$value <- as.factor(Temporal_dynamics_plot$value)

Plot <- ggplot(Temporal_dynamics_plot,aes(x=time,y=log10(Ab))) + 
  
  geom_line(aes(group=value ,color=value)) + 
  
  xlab("Time (days)") + 
  ylab("Antibodies IgG concentrations
       (log10 EU/mL)")+

  scale_x_continuous(breaks=seq(0,max(Times_data),by=100),labels=seq(0,max(Times_data),by=100)) + 
  coord_cartesian(ylim = c(1.5,5))+
  
  theme_prism(base_size = 12, border = FALSE) +
  
  theme(
    # ajoute seulement les axes X et Y
    axis.line = element_line(colour = "black", linewidth = 1),
    panel.border = element_blank(),      # pas de cadre
    panel.background = element_blank(),  # fond blanc
    panel.grid = element_blank(),        # pas de grille
    axis.ticks.length = unit(-0.15, "cm"), # ticks internes
    axis.text = element_text(size = 13, colour = "black"),
    axis.title = element_text(size = 13),
    legend.position = "right",
    legend.title = element_text(face = NULL, size=13),
    legend.text  = element_text(face = NULL, size = 13),
    plot.title = element_text(size = 12)
  ) +
  
  facet_wrap(~factor(var, levels = c("delta_V1","delta_V2","k_S1","k_S2","delta_S","k_L1","k_L2","delta_L","mu","delta_Ab")), axes = "all")+
  scale_color_manual(
    values = custom_colors,
    name = "Multiplier Coefficient"
  ) +
  theme(strip.text = element_text(size = 16),axis.title = element_text(size = 14))

Plot


ggsave(filename = "Output/Figures/FigS1.tiff", device = "tiff", plot = Plot, width = 30, height = 15, units = "cm", dpi = 600)

