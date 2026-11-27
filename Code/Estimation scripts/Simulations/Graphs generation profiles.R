library(tidyverse)

group.colors <- c("Ad26-MVA" = "#C7543C", "rVSV" = "#5E88C3", "rVSV-booster" = "#9FC66D" )

IC95 <- read.csv("Code/Estimation scripts/Simulations/Predictions/IC95 Compartment curves.csv")
IC95_profiles <- read.csv("Code/Estimation scripts/Simulations/Predictions/IC95 by profiles only.csv")

BoxplotData <- read.csv("Code/Estimation scripts/Simulations/Predictions/Boxplot data.csv")

#### 1 year curves ####

ggplot(IC95 %>% filter(time<=365),aes(x=time)) +
  geom_ribbon(aes(ymin = log10(Ab_5), ymax = log10(Ab_95), group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=log10(Ab_med), col=Strategy)) +
  xlab("Time (days)") +
  ylab("Circulating Antibodies concentrations
       (log10 EU/mL)")+
  scale_x_continuous(breaks=seq(0,365,by=60),labels=seq(0,365,by=60)) +
  coord_cartesian(ylim = c(1,5))+
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  theme_bw()

Bar_Ab_1_year <- ggplot(BoxplotData %>% filter(time==366))+
  geom_boxplot(aes(x =  Strategy, y = Ab, col = Strategy))+
  #geom_errorbar(data = IC95 %>% filter(time==366), aes(x = Strategy, ymin = Ab_5, ymax = Ab_95, col = Strategy))+
  scale_color_manual(values=group.colors) +
  scale_y_log10()+
  ylab("Circulating Antibodies concentrations
       at 1 year (EU/mL)")+
  theme_bw()

Violin_Ab_1_year <- ggplot(BoxplotData %>% filter(time==366))+
  geom_violin(aes(x =  Strategy, y = Ab, fill= Strategy),scale = "width",draw_quantiles = c(0.025, 0.5, 0.975))+
  scale_fill_manual(values=group.colors, guide = "none") +
  scale_y_log10()+
  ylab("Circulating Antibodies concentrations
       at 1 year (EU/mL)")+
  theme(legend.position = "none")+
  theme_bw()
Violin_Ab_1_year
ggsave(filename = "Output/Figures/Figure 5 panels/A.png", plot = Violin_Ab_1_year, width = 7.62, height = 7.14, units = "cm", dpi = 600)


ggplot(IC95 %>% filter(time<=365),aes(x=time)) +
  geom_ribbon(aes(ymin = S_5, ymax = S_95, group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=S_med, col=Strategy)) +
  xlab("Time (days)") +
  ylab("Short-lived plasma cells
       (AU/mL)")+
  scale_x_continuous(breaks=seq(0,365,by=60),labels=seq(0,365,by=60)) +
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  #coord_cartesian(ylim = c(1,5))+
  theme_bw()

ggplot(IC95 %>% filter(time<=365),aes(x=time)) +
  geom_ribbon(aes(ymin = L_5, ymax = L_95, group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=L_med, col=Strategy)) +
  xlab("Time (days)") +
  ylab("Long-lived plasma cells
       (AU/mL)")+
  scale_x_continuous(breaks=seq(0,365,by=60),labels=seq(0,365,by=60)) +
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  #coord_cartesian(ylim = c(1,5))+
  theme_bw()

#### 5 years graphs ####

Plot_IC95_5years <- ggplot(IC95,aes(x=time)) +
  geom_ribbon(aes(ymin = Ab_5, ymax = Ab_95, group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=Ab_med, col=Strategy)) +
  xlab("Time (days)") +
  ylab("Circulating Antibodies 
    concentrations (EU/mL)")+
  scale_x_continuous(breaks=seq(0,1826,by=365),labels=seq(0,1826,by=365)) +
  scale_y_log10()+
  coord_cartesian(ylim = c(10^1.5,10^4.75))+
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  theme_bw()
Plot_IC95_5years
ggsave(filename = "Output/Figures/Figure 5 panels/A_bis.png", plot = Plot_IC95_5years, width = 19.05, height = 7.14, units = "cm", dpi = 600)


Violin_Ab_5_year <- ggplot(BoxplotData %>% filter(time==1866))+
  geom_violin(aes(x =  Strategy, y = Ab, fill= Strategy),scale = "width",draw_quantiles = c(0.025, 0.5, 0.975))+
  scale_fill_manual(values=group.colors) +
  scale_y_log10()+
  ylab("Circulating Antibodies concentrations
       at 5 years (EU/mL)")+
  theme_bw()
Violin_Ab_5_year
ggsave(filename = "Output/Figures/Figure 5 panels/B.png", plot = Violin_Ab_5_year, width = 11.43, height = 7.14, units = "cm", dpi = 600)



ggplot(IC95,aes(x=time)) +
  geom_ribbon(aes(ymin = L_5, ymax = L_95, group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=L_med, col=Strategy)) +
  xlab("Time (days)") +
  ylab("Long-lived plasma cells
       (AU/mL)")+
  scale_x_continuous(breaks=seq(0,1826,by=365),labels=seq(0,1826,by=365)) +
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  #coord_cartesian(ylim = c(1,5))+
  theme_bw()

ggplot(IC95 %>% filter(time<=365),aes(x=time)) +
  geom_ribbon(aes(ymin = log10(L_5), ymax = log10(L_95), group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y = log10(L_med), col=Strategy)) +
  xlab("Time (days)") +
  ylab("Long-lived plasma cells
       log10(AU/mL)")+
  scale_x_continuous(breaks=seq(0,1826,by=365),labels=seq(0,1826,by=365)) +
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  coord_cartesian(ylim = c(0,2))+
  theme_bw()

#### Compartment curves by profiles ####

IC95_profiles <- read.csv("Code/Estimation scripts/Simulations/Predictions/IC95 by profiles Compartment curves.csv")

ggplot(IC95_profiles %>% filter(time<366),aes(x=time)) +
  geom_ribbon(aes(ymin = log10(Ab_5), ymax = log10(Ab_95), group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=log10(Ab_med), col=Strategy)) +
  xlab("Time (days)") +
  ylab("Circulating Antibodies concentrations
       (log10 EU/mL)")+
  scale_x_continuous(breaks=seq(0,365,by=60),labels=seq(0,365,by=60)) +
  coord_cartesian(ylim = c(1,5))+
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  facet_grid(cols = vars(Profile), rows = vars(Country))+
  theme_bw()

ggplot(IC95_profiles,aes(x=time)) +
  geom_ribbon(aes(ymin = log10(Ab_5), ymax = log10(Ab_95), group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=log10(Ab_med), col=Strategy)) +
  xlab("Time (days)") +
  ylab("Circulating Antibodies concentrations
       (log10 EU/mL)")+
  scale_x_continuous(breaks=seq(0,1826,by=365),labels=seq(0,1826,by=365)) +
  coord_cartesian(ylim = c(1,5))+
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  facet_grid(cols = vars(Profile), rows = vars(Country))+
  theme_bw()

ggplot(IC95_profiles_trial %>% filter(time<366 & trial==2),aes(x=time)) +
  geom_ribbon(aes(ymin = log10(Ab_5), ymax = log10(Ab_95), group = Strategy, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y=log10(Ab_med), col=Strategy)) +
  xlab("Time (days)") +
  ylab("Circulating Antibodies concentrations
       (log10 EU/mL)")+
  scale_x_continuous(breaks=seq(0,365,by=60),labels=seq(0,365,by=60)) +
  coord_cartesian(ylim = c(1,5))+
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  facet_grid(cols = vars(Profile), rows = vars(Country))+
  theme_bw()

Box_Ab_profiles_1_year <- ggplot(BoxplotData %>% filter(time==366))+
  geom_boxplot(aes(x =  reorder(str_wrap(Profile, 5), Ab), y = Ab, fill= Strategy), outliers = F)+
  scale_fill_manual(values=group.colors, guide = "none") +
  scale_y_log10()+
  xlab("Patient Profile")+
  ylab("Circulating Antibodies concentrations
       at 1 year (EU/mL)")+
  theme(legend.position = "none")+
  theme_bw()
Box_Ab_profiles_1_year
ggsave(filename = "Output/Figures/Figure 5 alternatives/A.png", plot = Box_Ab_profiles_1_year, width = 7.62, height = 7.14, units = "cm", dpi = 600)

Box_Ab_profiles_5_years <- ggplot(BoxplotData %>% filter(time==1866))+
  geom_boxplot(aes(x =  reorder(str_wrap(Profile, 5), Ab), y = Ab, fill= Strategy), outliers = F)+
  scale_fill_manual(values=group.colors) +
  scale_y_log10()+
  xlab("Patient Profile")+
  ylab("Circulating Antibodies concentrations
       at 1 year (EU/mL)")+
  theme_bw()
Box_Ab_profiles_5_years
ggsave(filename = "Output/Figures/Figure 5 alternatives/B.png", plot = Box_Ab_profiles_5_years, width = 11.43, height = 7.14, units = "cm", dpi = 600)



#### Survival curve ###

Survival_200 <- read.csv("Code/Estimation scripts/Simulations/Survival_old/Proba 200 EU.csv")

Plot_Survival <- Survival_200 %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA")) %>%
  filter(time>=67) %>%
  ggplot(aes(x = time))+
  geom_ribbon(aes(ymin = Proba_low, ymax = Proba_high, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y = Proba_median, col=Strategy))+
  xlab("Time (days)") +
  ylab("Probability to remain
  over 200 EU/mL")+
  coord_cartesian(ylim = c(0.5,1))+
  scale_x_continuous(breaks=seq(0,1826,by=365),labels=seq(0,1826,by=365))+
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  theme_bw()
Plot_Survival
ggsave(filename = "Output/Figures/Figure 5 panels/B_bis.png", plot = Plot_Survival, width = 19.05, height = 7.14, units = "cm", dpi = 600)

Bar_Surv_1_year <- ggplot(data = Survival_200 %>% filter(time==366)%>%
                             mutate(Strategy = case_match(Strategy,
                                                          0 ~ "rVSV",
                                                          1 ~ "rVSV-booster",
                                                          2 ~ "Ad26-MVA")))+
  geom_col(aes(x = Strategy, 
               y = Proba_median , fill = Strategy),position = position_dodge(width = 0.8))+
  geom_errorbar(aes(x= Strategy, 
                    ymax = Proba_high, ymin = Proba_low, group = Strategy),position = position_dodge(width = 0.8))+
  scale_fill_manual(values=group.colors)+
  theme_bw()+
  theme(legend.position = "none")+
  ylab("Probability Ab>200 EU/mL")
Bar_Surv_1_year
ggsave(filename = "Output/Figures/Figure 5 panels/C.png", plot = Bar_Surv_1_year, width = 7.62, height = 7.14, units = "cm", dpi = 600)

Bar_Surv_5_year <- ggplot(data = Survival_200 %>% filter(time==1866)%>%
         mutate(Strategy = case_match(Strategy,
                                      0 ~ "rVSV",
                                      1 ~ "rVSV-booster",
                                      2 ~ "Ad26-MVA")))+
  geom_col(aes(x = Strategy, 
               y = Proba_median , fill = Strategy),position = position_dodge(width = 0.8))+
  geom_errorbar(aes(x= Strategy, 
                    ymax = Proba_high, ymin = Proba_low, group = Strategy),position = position_dodge(width = 0.8))+
  scale_fill_manual(values=group.colors)+
  theme_bw()+
  ylab("Probability Ab>200 EU/mL")
Bar_Surv_5_year
ggsave(filename = "Output/Figures/Figure 5 panels/D.png", plot = Bar_Surv_5_year, width = 11.43, height = 7.14, units = "cm", dpi = 600)


#### Survival curves by profiles ####

Survival_profiles_200_plot <-read.csv("Code/Estimation scripts/Simulations/Survival/Survival_profiles_plot_200.csv")

Bar_Surv_profiles_1year <- ggplot(data = Survival_profiles_200_plot %>% filter(time==366))+
  geom_col(aes(x = reorder(str_wrap(Profile, 5), Proba_median), 
               y = Proba_median , fill = Strategy),position = position_dodge(width = 0.8))+
  geom_errorbar(aes(x= reorder(str_wrap(Profile, 5), Proba_high), 
                    ymax = Proba_high, ymin = Proba_low, group = Strategy),position = position_dodge(width = 0.8))+
  scale_fill_manual(values=group.colors)+
  theme_bw()+
  theme(legend.position = "none")+
  xlab("Patient Profile")+
  ylab("Probability Ab>200 EU/mL")
Bar_Surv_profiles_1year
ggsave(filename = "Output/Figures/Figure 5 alternatives/C.png", plot = Bar_Surv_profiles_1year, width =  7.62, height = 7.14, units = "cm", dpi = 600)


Bar_Surv_profiles_5years <- ggplot(data = Survival_profiles_200_plot %>% filter(time==1866))+
  geom_col(aes(x = reorder(str_wrap(Profile, 5), Proba_median), 
               y = Proba_median , fill = Strategy),position = position_dodge(width = 0.8))+
  geom_errorbar(aes(x= reorder(str_wrap(Profile, 5), Proba_high), 
                    ymax = Proba_high, ymin = Proba_low, group = Strategy),position = position_dodge(width = 0.8))+
  scale_fill_manual(values=group.colors)+
  theme_bw()+
  xlab("Patient Profile")+
  ylab("Probability Ab>200 EU/mL")
Bar_Surv_profiles_5years
ggsave(filename = "Output/Figures/Figure 5 alternatives/D.png", plot = Bar_Surv_profiles_5years, width = 11.43, height = 7.14, units = "cm", dpi = 600)


Survival_profiles_200 <- read.csv("Code/Estimation scripts/Simulations/Survival/Survival_profiles_plot_200.csv")

Survival_profiles_200 %>%
  filter(time>=67) %>%
  ggplot(aes(x = time))+
  geom_ribbon(aes(ymin = Proba_low, ymax = Proba_high, fill = Strategy), alpha = 0.2, na.rm = T)+
  geom_line(aes(y = Proba_median, col=Strategy))+
  xlab("Time (days)") +
  ylab("Probability to remain
  over 200 EU/mL(%)")+
  coord_cartesian(ylim = c(0.5,1))+
  scale_x_continuous(breaks=seq(0,1826,by=365),labels=seq(0,1826,by=365))+
  scale_color_manual(values=group.colors) +
  scale_fill_manual(values=group.colors)+
  facet_grid(rows = vars(Profile))+
  theme_bw()

#### Survival tables ####

Proba_200_EU <- read.csv("Code/Estimation scripts/Simulations/Survival/Proba 200 EU.csv")
Proba_600_EU <- read.csv("Code/Estimation scripts/Simulations/Survival/Proba 600 EU.csv")
Proba_1000_EU <- read.csv("Code/Estimation scripts/Simulations/Survival/Proba 1000 EU.csv")

Survival_Strategy_table <- Proba_200_EU %>% mutate(Threshold = ">200") %>%
  rbind(Proba_600_EU %>% mutate(Threshold = ">600")) %>%
  rbind(Proba_1000_EU %>% mutate(Threshold = ">1000")) %>%
  mutate(Strategy = case_match(Strategy,
                               0 ~ "rVSV",
                               1 ~ "rVSV-booster",
                               2 ~ "Ad26-MVA")) %>% 
  mutate(across(c("Proba_low","Proba_median","Proba_high"), ~ round(.x * 100,2))) %>%
  filter(time %in% c(366,1866)) %>%
  mutate("IC 95" = paste0("[",Proba_low,";",Proba_high,"]")) %>%
  select(Strategy, time, Proba = Proba_median, "IC 95", Threshold) %>%
  pivot_wider(id_cols = c("Strategy","time"), names_from = Threshold, values_from = c(Proba,"IC 95"), names_sep = " ")
Survival_Strategy_table
write.csv(Survival_Strategy_table, file = "Code/Estimation scripts/Simulations/Survival/Survival by strategy table.csv")

Survival_profiles <- read.csv("Code/Estimation scripts/Simulations/Survival/Survival_profiles.csv")
Survival_profiles %>% filter(time == 366)

