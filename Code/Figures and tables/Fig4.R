## Figures 5 et 6 (predictions at 5 years)

#packages
library(tidyverse) #v 2.0.0
library(scales) #v 1.4.0
require(grid) #v 4.4.0
library(ggpubr) #v 0.6.0
library(ggplot2) #v 4.0.2
library(dplyr)

#colors
group.colors <- c("Ad26-MVA" = "#C7543C", "rVSV" = "#5E88C3", "rVSV-booster" = "#9FC66D" )

#data
IC95 <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Explorations simulation des paramètres/Simulations/Predictions/IC95 Compartment curves.csv")
BoxplotData <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Explorations simulation des paramètres/Simulations/Predictions/Boxplot data.csv")
Survival_strat_200 <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Explorations simulation des paramètres/Simulations/Survival/Proba 200 EU.csv") %>% 
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA"),
         Profile = "Overall")
Survival_profiles_200_plot <-read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Explorations simulation des paramètres/Simulations/Survival/Survival_profiles_plot_200.csv")
Survival_200 <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Explorations simulation des paramètres/Simulations/Survival/Proba 200 EU.csv")
# pbm Simulation profiles lax -> Simulations
#  Survival_old -> Survival


## boxplot, figure A ##

BoxplotData2 <- BoxplotData %>% mutate(Profile = "Overall") %>% rbind(BoxplotData)

Box_Ab_profiles_5_years <- ggplot(BoxplotData2 %>% filter(time==1866))+
  geom_boxplot(aes(x =str_wrap(factor(Profile, levels = c("Adult Men","Adult Women", "Child Men", "Child Women", "Overall")), 5), y = log10(Ab), fill= Strategy), outliers = F, linewidth = 1.2)+
  scale_fill_manual(values=group.colors) +
  scale_y_log10()+
  xlab("Patient Profile")+
  ylab("Ab concentration at 5 years \n (log EU/ml)")+
  ggtitle(label = "c")+
  theme_classic()+
  theme(axis.title = element_text(size = 19, face = "bold"),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 22, hjust = -0.1, face = "bold"),
        strip.text = element_text(size = 17),
        legend.title=element_text(size=17),
        legend.text = element_text(size=17))+
  guides(fill = guide_legend(
    override.aes = list(
      shape = 22,      # carré
      linetype = 0,    # supprime les lignes
      color = NA       # pas de contour noir
    )
  ))

Box_Ab_profiles_5_years

## diagramme, figure d ##

Bar_Surv_profiles_5years <- ggplot(data = Survival_profiles_200_plot %>% rbind(Survival_strat_200) %>% filter(time==1866))+
  geom_col(aes(x = str_wrap(factor(Profile, levels = c("Adult Men","Adult Women", "Child Men", "Child Women","Overall")), 5), 
               y = Proba_median*100 , fill = Strategy),position = position_dodge(width = 0.8))+
  geom_errorbar(aes(x= str_wrap(factor(Profile, levels = c("Adult Men","Adult Women", "Child Men", "Child Women","Overall")), 5), 
                    ymax = Proba_high*100, ymin = Proba_low*100, group = Strategy),position = position_dodge(width = 0.8), linewidth = 1.2)+
  scale_fill_manual(values=group.colors)+
  theme_classic()+
  xlab("Patient Profile")+
  ylab("Probability to remain \n Ab > 200 EU/ml at 5 years (%)") +
  ggtitle("d") +
  theme(axis.title = element_text(size = 19, face = "bold"),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 22, hjust = -0.1, face = "bold"),
        strip.text = element_text(size = 17),
        legend.title=element_text(size=17),
        legend.text = element_text(size=17))

#Bar_Surv_profiles_5years

# Ab circulant 5 ans a
Plot_IC95_5years <- ggplot(IC95,aes(x=time/365)) +
  geom_ribbon(aes(ymin = log10(Ab_5), ymax = log10(Ab_95), group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=log10(Ab_med), col=Strategy), linewidth = 2) +
  xlab("Time (years)") +
  ylab("Circulating Ab (log EU/ml) \n")+
  ggtitle("a")+
  scale_x_continuous(breaks=seq(0,5,by=1),labels=seq(0,5,by=1)) +
  #scale_y_log10()+
  coord_cartesian(ylim = c(0,5))+
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  theme_classic() +
  theme(axis.title = element_text(size = 19, face = "bold"),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 22, hjust = -0.1, face = "bold"),
        strip.text = element_text(size = 17),
        legend.title=element_text(size=17),
        legend.text = element_text(size=17))+
  guides(fill = guide_legend(
    override.aes = list(
      shape = 0,      # carré
      linetype = 2,    # supprime les lignes
      color = NA,
      alpha = 1       # pas de contour noir
    )
  ))
Plot_IC95_5years

# proba sup 200 b
Plot_Survival <- Survival_200 %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA")) %>%
  filter(time>=67) %>%
  ggplot(aes(x = time/365))+
  geom_ribbon(aes(ymin = Proba_low*100, ymax = Proba_high*100, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y = Proba_median*100, col=Strategy), linewidth = 2)+
  xlab("Time (years)") +
  ylab("Probability to remain \n Ab > 200 EU/ml (%)")+
  ggtitle("b") +
  coord_cartesian(ylim = c(50,100))+
  scale_x_continuous(breaks=seq(0,5,by=1),labels=seq(0,5,by=1)) +
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  theme_classic() +
  theme(axis.title = element_text(size = 19, face = "bold"),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 22, hjust = -0.1, face = "bold"),
        strip.text = element_text(size = 17),
        legend.title=element_text(size=17),
        legend.text = element_text(size=17))
#Plot_Survival


years5_plots <- ggarrange(Plot_IC95_5years, Plot_Survival, Box_Ab_profiles_5_years + rremove("xlab"), Bar_Surv_profiles_5years + rremove("xlab"), 
                             ncol = 2, nrow = 2,
                             common.legend = TRUE, legend = "right")


years5_plots

ggsave(filename = "~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Figures/Fig4.tiff",
       device = "tiff",
       plot = years5_plots, width = 14, height = 10,
       dpi = 400, bg = "white")

#probability of maintaining an antibody level above