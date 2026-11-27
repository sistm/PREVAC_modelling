library(tidyverse)
library(lixoftConnectors)
initializeLixoftConnectors(software = "monolix", path = "/usr/local/Lixoft/MonolixSuite2024R1.1")

loadProject("Output/Models/Final/rVSV Pooled.mlxtran")

# plotVpc(settings = list(ylim=c(1,5), level = 98, higherPercentile = 98), 
#         stratify = list(groups = list(name= "age_class", 
#                                       definition = list(c("1"),c("2","3","4"))
#                                       ),
#                         split = "age_class"))+
#   ggtitle(label = "rVSV & rVSV-booster : VPC by age class")
# 
# plotVpc(settings = list(ylim=c(1,5)), 
#         stratify = list(groups = list(name= "age_class", 
#                                       definition = list(c("1"),c("2","3","4"))
#         ),
#         split = "age_class"))+
#   ggtitle(label = "rVSV & rVSV-booster : VPC by age class")
# 
# vpc <- plotVpc(settings = list(ylim=c(1,5)), 
#         stratify = list(groups = list(name= "age_class", 
#                                       definition = list(c("1"),c("2","3","4"))
#         ),
#         split = c("age_class","sex")))+
#   ggtitle(label = "rVSV & rVSV-booster : VPC by sex and age class")
# 
# ggsave(filename = "~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Figures/Supplementary Figures/vpc_pooled_rVSV.png",
#        plot = vpc, width = 8, height = 4,
#        dpi = 400, bg = "white")
# 
# 
# loadProject("Output/Models/Final/Ad26_MVA.mlxtran")
# 
# plotVpc(settings = list(ylim=c(1,5), level = 98, higherPercentile = 98), 
#         stratify = list(groups = list(name= "age_class", 
#                                       definition = list(c("1"),c("2","3","4"))
#         ),
#         split = "age_class"))+
#   ggtitle(label = "Ad26 - MVA : VPC by age class")
# 
# vpc2 <- plotVpc(settings = list(ylim=c(1,5)), 
#         stratify = list(groups = list(name= "age_class", 
#                                       definition = list(c("1"),c("2","3","4"))
#         ),
#         split = "age_class"))+
#   ggtitle(label = "Ad26 - MVA : VPC by age class")
# 
# ggsave(filename = "~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Figures/Supplementary Figures/vpc_ad26_MVA.png",
#        plot = vpc2, width = 8, height = 4,
#        dpi = 400, bg = "white")


### article AA ###
library(scales)
require(grid)
library(ggpubr)
#rVSV poolé
loadProject("~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Models/Final/rVSV Pooled.mlxtran")

vpc_rVSV <- plotVpc(
  settings = list(ylim = c(1, 5)),
  stratify = list(
    groups = list(
      name = "age_class",
      definition = list(c("1"), c("2", "3", "4"))
    ),
    split = c("age_class", "sex")
  )
)

vpc_rVSV$facet$params$labeller <- ggplot2::as_labeller(c(
  "#age_class:1#sex:1"     = "Adult Male",
  "#age_class:1#sex:2"     = "Adult Female",
  "#age_class:2-3-4#sex:1" = "Child Male",
  "#age_class:2-3-4#sex:2" = "Child Female"
))

vpc_rVSV <- vpc_rVSV +
  ggtitle(label = "a. rVSV & rVSV-booster")+
  xlab("Time (days)") + 
  ylab("Antibody concentration \n (log10 EU/ml)")+
  theme_classic()+
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      size = 16,
      face = "bold"
    ),
    axis.title = element_text(size = 16, face = "bold"),
    axis.text=element_text(size=17),
    plot.title = element_text(size = 22, hjust = 0, face = "bold"),
  )
  
vpc_rVSV <- vpc_rVSV + rremove("legend")
  
loadProject("~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Models/Final/Ad26_MVA.mlxtran")

vpc_Ad26 <- plotVpc(settings = list(ylim=c(1,5)), 
        stratify = list(groups = list(name= "age_class", 
                                      definition = list(c("1"),c("2","3","4"))
        ),
        split = "age_class"))

vpc_Ad26$facet$params$labeller <- ggplot2::as_labeller(c(
  "#age_class:1"     = "Adult",
  "#age_class:2-3-4"     = "Child"
))


vpc_Ad26 <- vpc_Ad26 +
  ggtitle(label = "b. Ad26-MVA")+
  xlab("Time (days)") + 
  ylab("Antibody concentration \n (log10 EU/ml)")+
  theme_classic()+
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      size = 16,
      face = "bold"
    ),
    axis.title = element_text(size = 16, face = "bold"),
    axis.text = element_text(size=17),
    plot.title = element_text(size = 22, hjust = 0, face = "bold"),
    legend.text = element_text(size = 17)
  )

vpc_Ad26


vpc_tot <- ggarrange(vpc_rVSV + rremove("legend"),vpc_Ad26,
                               ncol = 1, nrow = 2, widths = c(1,0.5))
vpc_tot

ggsave(filename = "~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Figures/FigS2a.tiff",
       device = "tiff",
       plot = vpc_rVSV, width = 13, height = 5,
       dpi = 400, bg = "white")

ggsave(filename = "~/Nicolas_Volume/PREVAC Antibody Modelling/Output/Figures/FigS2b.tiff",
       device = "tiff",
       plot = vpc_Ad26, width = 9.5, height = 5,
       dpi = 400, bg = "white")


