rm(list=ls())


# --- PACKAGES --- #
library(deSolve)  # package for ODE
library(ggplot2)
library(tidyverse)
library(dplyr)
library(scales)
require(grid)
library(ggpubr)
# ---------------- #


# Definition of new operator: not in
'%notin%' <- Negate('%in%')


Replicative_Model <- function(t,state,parameters){
  with(as.list(c(state,parameters)),{
    #dA <- (1 * exp(-delta_Vi*ti)) - delta_Vi*((1 * exp(-delta_Vi*ti)) + (A - (1 * exp(-delta_Vi*ti))))
    dA <- (1 * exp(-delta_V*t)) - delta_V*A
    dS <- k_S * A - delta_S * S
    dL <- k_L * A - delta_L * L
    dAb <- nu * (L+S) - delta_Ab * Ab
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

delta_V <- data.frame(delta_V=c(0.1,0.125,5,0.4))
k_S <- data.frame(k_S=c(3.96))
delta_S <- data.frame(delta_S=c(0.23))
k_L <- data.frame(k_L=c(1.03))
delta_L <- data.frame(delta_L=c(0.0002))
nu <- data.frame(nu=c(2.755))
delta_Ab <- data.frame(delta_Ab=c(0.029))
Params <- data.frame(delta_V,k_S,delta_S,k_L,delta_L,nu,delta_Ab) %>%  mutate(Vaccine= c("rVSV primer","Ad26","rVSV booster","MVA"))

Params <- Params %>% mutate(Id= row_number())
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
power_0.25_trans <- trans_new(
  name = "power_0.25",
  transform = function(x) x^0.25,
  inverse = function(x) x^(1/0.25)  # inverse: x^4
)


Temporal_dynamics$id <- factor(Temporal_dynamics$id)

Temporal_dynamics_plot <- Temporal_dynamics %>% 
  left_join(Params %>% mutate(id=as.factor(Id)) %>% select(-Id), by="id") %>%
  mutate(Antigen= A,
         Vaccine = factor(Vaccine, levels = c("Ad26","MVA","rVSV primer","rVSV booster")))


fig3_plot <- ggplot(Temporal_dynamics_plot %>% filter(time<70),aes(x=time,y=Antigen, group = Vaccine)) + 
  geom_line(aes(col=Vaccine, linetype = Vaccine), linewidth = 2) + 
  xlab("Post-vaccination time (days)") + 
  ylab("Vaccine-induced antigens \n")+
  ggtitle(label = "a a1")+
  scale_x_continuous(breaks=seq(0,max(Times_data),by=10),labels=seq(0,max(Times_data),by=10)) +
  scale_y_continuous(trans = power_0.25_trans, breaks = c(0,0.5,1,2,3,4)) +
  scale_linetype_manual(values = c(Ad26 = 1, MVA = 3, "rVSV primer" = 1, "rVSV booster" = 3 ))+
  scale_color_manual(values = c(Ad26 = "#C7543C", MVA = "#C7543C", "rVSV primer" = "#5E88C3", "rVSV booster" = "#9FC66D" ))+
  theme_classic()+
  theme(axis.title = element_text(size = 19, face = "bold"),
        axis.text=element_text(size=17),
        plot.title = element_text(size = 22, hjust = -0.17, face = "bold"),
        legend.title=element_text(size=19),
        legend.text = element_text(size=17),
        legend.key.width = unit(1.5, "cm"),
        legend.position = c(0.8, 0.9))


fig3_plot

# ggsave(filename = "~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Figures/Figure 3/AA_figure3.png",
#        plot = fig3_plot, width = 12, height = 5,
#        dpi = 400, bg = "white")



group.colors <- c("Ad26-MVA" = "#C7543C", "rVSV" = "#5E88C3", "rVSV-booster" = "#9FC66D" )

IC95 <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Explorations simulation des paramètres/Simulations/Predictions/AA_IC95 Compartment curves.csv")
#IC95 <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Code/Estimation scripts/Simulations/Predictions/IC95 by profiles and trial Compartment curves.csv")


S_Cells_plot <- ggplot(IC95 %>% filter(time<=365) %>% mutate(S_trans= S_med^0.25) %>% filter(!is.na(S_trans)),aes(x=time)) +
  geom_ribbon(aes(ymin = S_5, ymax = S_95, group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=S_med, col=Strategy, linetype = Strategy), linewidth = 2) +
  theme_classic() +
  xlab("Time (days)") +
  ylab("Short-lived plasma cells \n (cell/ml)")+
  ggtitle(label = "b")+
  scale_x_continuous(breaks=seq(0,365,by=60),labels=seq(0,365,by=60)) +
  scale_y_continuous(trans = power_0.25_trans, breaks = c(0,1,10,100,500,1000,1500,2000)) +
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors) +
  scale_linetype_manual(values = c("Ad26-MVA" = 1, "rVSV" = 1, "rVSV-booster" = 2))+
  theme(axis.title = element_text(size = 19, face = "bold"),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 22, hjust = -0.2, face = "bold"),
        strip.text = element_text(size = 17),
        legend.title=element_text(size=19),
        legend.text = element_text(size=17),
        legend.key.width = unit(2, "cm"),
        legend.position = c(0.8, 0.9))
#coord_cartesian(ylim = c(1,5))
S_Cells_plot


L_Cells_plot <- ggplot(IC95 %>% filter(time<=365),aes(x=time)) +
  geom_ribbon(aes(ymin = L_5, ymax = L_95, group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=L_med, col=Strategy, linewidth = Strategy, linetype = Strategy)) +
  theme_classic()+
  xlab("Time (days)") +
  ylab("Long-lived plasma cells \n (cell/ml) \n")+
  ggtitle(label = "c")+
  scale_x_continuous(breaks=seq(0,365,by=60),labels=seq(0,365,by=60)) +
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  scale_linewidth_manual(values = c("Ad26-MVA" = 2, "rVSV" = 2, "rVSV-booster" = 2 )) +
  scale_linetype_manual(values = c("Ad26-MVA" = 1, "rVSV" = 1, "rVSV-booster" = 2)) +
  scale_y_continuous(trans = power_0.25_trans, breaks = c(0,1,5,10,25,50,80)) +
  theme(axis.title = element_text(size = 19, face = "bold"),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 22, hjust = -0.2, face = "bold"),
        strip.text = element_text(size = 17),
        legend.title=element_text(size=19),
        legend.text = element_text(size=17))
#coord_cartesian(ylim = c(1,80))+
L_Cells_plot


# 
# Ab_Cells_plot <- ggplot(IC95 %>% filter(time<=365),aes(x=time)) +
#   geom_ribbon(aes(ymin = log10(Ab_5), ymax = log10(Ab_95), group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
#   geom_line(aes(y=log10(Ab_med), col=Strategy, linewidth = Strategy, linetype = Strategy)) +
#   theme_classic()+
#   xlab("Time (days)") +
#   ylab("Antibody (log EU/ml) \n")+
#   ggtitle(label = "C")+
#   scale_x_continuous(breaks=seq(0,365,by=60),labels=seq(0,365,by=60)) +
#   scale_color_manual(values=group.colors) +
#   scale_fill_manual(values=group.colors)+
#   scale_linewidth_manual(values = c("Ad26-MVA" = 2, "rVSV" = 2, "rVSV-booster" = 2 )) +
#   scale_linetype_manual(values = c("Ad26-MVA" = 1, "rVSV" = 1, "rVSV-booster" = 2)) +
#   scale_y_continuous(breaks=seq(0,5,by=1)) +
#   coord_cartesian(ylim = c(0,5)) +
#   theme(axis.title = element_text(size = 19, face = "bold"),
#         axis.text = element_text(size = 17),
#         plot.title = element_text(size = 22, hjust = -0.1, face = "bold"),
#         strip.text = element_text(size = 17),
#         legend.title=element_text(size=19),
#         legend.text = element_text(size=17))
# #coord_cartesian(ylim = c(1,80))+
# Ab_Cells_plot


# S_L_V_Cells_plots <- ggarrange(fig3_plot, S_Cells_plot + rremove("xlab"), Ab_Cells_plot  + rremove("legend"), L_Cells_plot + rremove("legend"),
#                              ncol = 2, nrow = 2)
# 
# 
# 
# ggsave(filename = "~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Figures/Figure 3 and 4/AA_figure3_4.png",
#        plot = S_L_V_Cells_plots, width = 14, height = 10,
#        dpi = 400, bg = "white")
# 

#####

IC95$A_5_borne <- IC95$A_5
IC95$A_5_borne[which(IC95$A_5_borne <= 0)] <- 1e-16
A_Cells_plot <- ggplot(IC95 %>% filter(time<=365) %>% mutate(A_trans= A_med^0.25) %>% filter(!is.na(A_trans)),aes(x=time)) +
  geom_ribbon(aes(ymin = A_5_borne, ymax = A_95, group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=A_med, col=Strategy, linetype = Strategy), linewidth = 2) +
  theme_classic() +
  xlab("Time (days)") +
  ylab("Vaccine-induced antigens \n")+
  ggtitle(label = "a2")+
  scale_x_continuous(breaks=seq(0,365,by=60),labels=seq(0,365,by=60)) +
  scale_y_continuous(trans = power_0.25_trans, breaks = c(0,0.5,1,2,3,4)) +
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors) +
  scale_linetype_manual(values = c("Ad26-MVA" = 1, "rVSV" = 1, "rVSV-booster" = 2))+
  theme(axis.title = element_text(size = 19, face = "bold"),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 22, hjust = -0.12, face = "bold"),
        strip.text = element_text(size = 17),
        legend.title=element_text(size=19),
        legend.text = element_text(size=17),
        legend.key.width = unit(1, "cm"),
        legend.position = c(0.8, 0.9))
#coord_cartesian(ylim = c(1,5))
A_Cells_plot



S_L_V_Cells_plots <- ggarrange(fig3_plot, S_Cells_plot, A_Cells_plot  + rremove("legend"), L_Cells_plot + rremove("legend"),
                               ncol = 2, nrow = 2)

S_L_V_Cells_plots_final <- annotate_figure(
  S_L_V_Cells_plots
)


ggsave(filename = "~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Figures/Fig3.tiff",
       device = "tiff",
       plot = S_L_V_Cells_plots_final, width = 14, height = 10,
       dpi = 400, bg = "white")


