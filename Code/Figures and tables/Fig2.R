library(tidyverse)
library(lixoftConnectors)
require(grid)
library(ggpubr)
initializeLixoftConnectors(software = "monolix", path = "/usr/local/Lixoft/MonolixSuite2024R1.1")

loadProject("~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Models/Final/rVSV Pooled.mlxtran")

computeChartsData(plot = "indfits")

rVSV <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Models/Final/rVSV Pooled/ChartsData/IndividualFits/anti_ebov_gp_igg_log_observations.txt")

loadProject("~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Models/Final/Ad26_MVA.mlxtran")

computeChartsData(plot = "indfits")

Ad26_MVA <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Models/Final/Ad26_MVA/ChartsData/IndividualFits/anti_ebov_gp_igg_log_observations.txt")


ID_rVSV <- rVSV$ID %>% unique() %>% sort()
ID_Ad26_MVA <- Ad26_MVA$ID %>% unique() %>% sort()

ID <- c(ID_rVSV,ID_Ad26_MVA)

Mix = data.frame(ID = sort(ID), new_ID = 1:1976)

# ## en commenté
# Prevac_rVSV_pooled <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Data/Processed/Prevac_rVSV_pooled.csv") %>%
#  mutate(group= ifelse(time_boost == 10000, "single", "boost")) %>%
#  select(id=patid,group) %>%
#  unique()
# 
# individualLL_rVSV <- read.csv("~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Models/Final/rVSV Pooled/LogLikelihood/individualLL.txt")
# 
# Selected_rVSV <-individualLL_rVSV %>%
#  left_join(Prevac_rVSV_pooled,by="id") %>%
#  mutate(quartile= ntile(importanceSampling,4)) %>%
#  group_by(group,quartile) %>%
#  slice_sample(n = 2)
# 
# Selected_Q1 <- Selected_rVSV %>% filter(quartile==1)
# Selected_Q2 <- Selected_rVSV %>% filter(quartile==2)
# Selected_Q3 <- Selected_rVSV %>% filter(quartile==3)
# Selected_Q4 <- Selected_rVSV %>% filter(quartile==4)

loadProject("~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Models/Final/rVSV Pooled.mlxtran")

Selected_Q1_single <- c(10110674,30406318)
Selected_Q1_boost <- c(10208809,20307385)
Selected_Q2_single <- c(30401673,10109973)
Selected_Q2_boost <- c(30404008,50600378)
Selected_Q3_single <- c(20309431,50501543)
Selected_Q3_boost <- c(10111888,20310728)
Selected_Q4_single <- c(10206134,20309134)
Selected_Q4_boost <- c(30406631,50502335)

Selected_Q1_Ad26 <- c(10110054,30402648)
Selected_Q2_Ad26 <- c(20307054,20308441)
Selected_Q3_Ad26 <- c(10113959,50502574)
Selected_Q4_Ad26 <- c(20311445,50601335)


Patients <- c(Selected_Q1_single,Selected_Q1_boost,Selected_Q1_Ad26,
         Selected_Q2_single,Selected_Q2_boost,Selected_Q2_Ad26,
         Selected_Q3_single,Selected_Q3_boost,Selected_Q3_Ad26,
         Selected_Q4_single,Selected_Q4_boost,Selected_Q4_Ad26)

Mix %>% filter(ID %in% Patients)

Mix %>% filter(ID %in% Selected_Q1_single)

RS1 <- plotIndividualFits(settings = list(xlim = c(0,365), ylim = c(0,5), ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE),
                          stratify = list(individualSelection = list(ids = Selected_Q1_single)),
                          preferences = list(obs = list(color = "#5E88C3", radius = 3),
                                             indivFits = list(color = "#5E88C3", lineWidth = 1.5),
                                             piPercentile = list(fill = "#5E88C3", opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "rVSV") +
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("10110674" = "ID 158","30406318"="ID 1464")))

RS1

facet_wrap(~ group, labeller = as_labeller(c("18" = "ID 43","29"="ID 52")))

Mix %>% filter(ID %in% Selected_Q1_boost)
RB1 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q1_boost)),
                   preferences = list(obs=list(color = "#9FC66D", radius = 3),
                                      indivFits =list(color = "#9FC66D", lineWidth = 1.5),
                                      piPercentile=list(fill = "#9FC66D",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "rVSV-booster")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("10208809"="ID 617","20307385"="ID 752")))

Mix %>% filter(ID %in% Selected_Q2_single)
RS2 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q2_single)),
                   preferences = list(obs=list(color = "#5E88C3", radius = 3),
                                      indivFits =list(color = "#5E88C3", lineWidth = 1.5),
                                      piPercentile=list(fill = "#5E88C3",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "rVSV")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("10109973"="ID 114","30401673"="ID 1147")))

Mix %>% filter(ID %in% Selected_Q2_boost)
RB2 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q2_boost)),
                   preferences = list(obs=list(color = "#9FC66D", radius = 3),
                                      indivFits =list(color = "#9FC66D", lineWidth = 1.5),
                                      piPercentile=list(fill = "#9FC66D",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "rVSV-booster")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("30404008"="ID 1307","50600378"="ID 1780")))

Mix %>% filter(ID %in% Selected_Q3_single)
RS3 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q3_single)),
                   preferences = list(obs=list(color = "#5E88C3", radius = 3),
                                      indivFits =list(color = "#5E88C3", lineWidth = 1.5),
                                      piPercentile=list(fill = "#5E88C3",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "rVSV")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("20309431"="ID 891","50501543"="ID 1648")))

Mix %>% filter(ID %in% Selected_Q3_boost)
RB3 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q3_boost)),
                   preferences = list(obs=list(color = "#9FC66D", radius = 3),
                                      indivFits =list(color = "#9FC66D", lineWidth = 1.5),
                                      piPercentile=list(fill = "#9FC66D",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "rVSV-booster")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("10111888"="ID 236","20310728"="ID 973")))

Mix %>% filter(ID %in% Selected_Q4_single)
RS4 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q4_single)),
                   preferences = list(obs=list(color = "#5E88C3", radius = 3),
                                      indivFits =list(color = "#5E88C3", lineWidth = 1.5),
                                      piPercentile=list(fill = "#5E88C3",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "rVSV")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("10206134"="ID 440","20309134"="ID 870")))

Mix %>% filter(ID %in% Selected_Q4_boost)
RB4 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q4_boost)),
                   preferences = list(obs=list(color = "#9FC66D", radius = 3),
                                      indivFits =list(color = "#9FC66D", lineWidth = 1.5),
                                      piPercentile=list(fill = "#9FC66D",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "rVSV-booster")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("30406631"="ID 1485","50502335"="ID 1701")))


loadProject("~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Models/Final/Ad26_MVA.mlxtran")


Selected_Q1_Ad26 <- c(10110054,30402648)
Selected_Q2_Ad26 <- c(20307054,20308441)
Selected_Q3_Ad26 <- c(10113959,50502574)
Selected_Q4_Ad26 <- c(20311445,50601335)


Mix %>% filter(ID %in% Selected_Q1_Ad26)
A1 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q1_Ad26)),
                   preferences = list(obs=list(color = "#C7543C", radius = 3),
                                      indivFits =list(color = "#C7543C", lineWidth = 1.5),
                                      piPercentile=list(fill = "#C7543C",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "Ad26 - MVA")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("10110054"="ID 120","30402648"="ID 1214")))

Mix %>% filter(ID %in% Selected_Q2_Ad26)
A2 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q2_Ad26)),
                   preferences = list(obs=list(color = "#C7543C", radius = 3),
                                      indivFits =list(color = "#C7543C", lineWidth = 1.5),
                                      piPercentile=list(fill = "#C7543C",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "Ad26 - MVA")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("20307054"="ID 728","20308441"="ID 824")))

Mix %>% filter(ID %in% Selected_Q3_Ad26)
A3 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q3_Ad26)),
                   preferences = list(obs=list(color = "#C7543C", radius = 3),
                                      indivFits =list(color = "#C7543C", lineWidth = 1.5),
                                      piPercentile=list(fill = "#C7543C",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "Ad26 - MVA")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("10113959"="ID 362","50502574"="ID 1716")))

Mix %>% filter(ID %in% Selected_Q4_Ad26)
A4 <- plotIndividualFits(settings = list(xlim=c(0,365) ,ylim=c(0,5),ncol = 2, xlab = "Time (days)", ylab = "Antibodies Log10(EU/mL)", predInterval = TRUE, grid = FALSE) ,
                   stratify= list(individualSelection = list(ids=Selected_Q4_Ad26)),
                   preferences = list(obs=list(color = "#C7543C", radius = 3),
                                      indivFits =list(color = "#C7543C", lineWidth = 1.5),
                                      piPercentile=list(fill = "#C7543C",opacity = 0.3),
                                             censObsIntervals = list(lineWidth = 2, color="#000000", opacity = 0.4))) +
  #ggtitle(label = "Ad26 - MVA")+
  theme(axis.title = element_text(size = 19),
        axis.text = element_text(size = 17),
        plot.title = element_text(size = 19),
        strip.text = element_text(size = 17, colour = "darkgrey")) +
  facet_wrap(~ group, labeller = as_labeller(c("20311445"="ID 1021","50601335"="ID 1847")))



# =========================
# TEST avec titre sur lignes
# =========================
library(ggpubr)
library(grid)

#titre des colonnes
col_titles <- ggarrange(
  textGrob("Ad26-MVA",  gp = gpar(fontface = "bold", cex = 1.8)),
  textGrob("rVSV", gp = gpar(fontface = "bold", cex = 1.8)),
  textGrob("rVSV-booster", gp = gpar(fontface = "bold", cex = 1.8)),
  ncol = 3
)


# Fonction pour chaque ligne
make_row <- function(p1, p2, p3, title){
  
  row <- ggarrange(
    p1 + rremove("ylab") + rremove("xlab"),
    p2 + rremove("ylab") + rremove("xlab"),
    p3 + rremove("ylab") + rremove("xlab"),
    ncol = 3
  )
  
  row <- annotate_figure(
    row,
    top = textGrob(
      title,
      x = 0,
      hjust = 0,
      gp = gpar(fontface = "bold.italic", cex = 1.6)
    )
  )
  
  return(row)
}


# Création des lignes avec leur titre
row1 <- make_row(A1, RS1, RB1, "Among quartile 0 - 25 %")
row2 <- make_row(A2, RS2, RB2, "Among quartile 25 - 50 %")
row3 <- make_row(A3, RS3, RB3, "Among quartile 50 - 75 %")
row4 <- make_row(A4, RS4, RB4, "Among quartile 75 - 100 %")


# Compilation
tot_graph <- ggarrange(
  col_titles,
  row1,
  row2,
  row3,
  row4,
  ncol = 1,
  heights = c(0.2, 1, 1, 1, 1),  # hauteur plus petite pour les titres
  align = "v"
)

main_grid <- annotate_figure(
  tot_graph,
  left = textGrob(
    "Antibody concentration (log10 EU/ml) \n",
    rot = 90,
    vjust = 1,
    gp = gpar(fontface = "bold", cex = 1.8)
  ),
  bottom = textGrob(
    "Time (days)",
    gp = gpar(fontface = "bold", cex = 1.8)
  )
)

#main_grid




#### Saving the plots ####

# ggsave(filename = "Q1 rVSV.png", plot = RS1, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# ggsave(filename = "Q1 rVSV-booster.png", plot = RB1, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# ggsave(filename = "Q1 Ad26-MVA.png", plot = A1, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# 
# ggsave(filename = "Q2 rVSV.png", plot = RS2, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# ggsave(filename = "Q2 rVSV-booster.png", plot = RB2, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# ggsave(filename = "Q2 Ad26-MVA.png", plot = A1, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# 
# ggsave(filename = "Q3 rVSV.png", plot = RS3, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# ggsave(filename = "Q3 rVSV-booster.png", plot = RB3, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# ggsave(filename = "Q3 Ad26-MVA.png", plot = A3, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# 
# ggsave(filename = "Q4 rVSV.png", plot = RS4, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# ggsave(filename = "Q4 rVSV-booster.png", plot = RB4, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")
# ggsave(filename = "Q4 Ad26-MVA.png", plot = A4, device = "png", path = "Output/Figures/Figure 2 panels", width = 8.45, height = 5, units = "cm")

ggsave(filename = "~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Figures/Fig2.tiff",
       device = "tiff",
       plot = main_grid, width = 15, height = 10,
       dpi = 400, bg = "white")

