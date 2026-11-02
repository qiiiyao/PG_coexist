### Clear work place ###
rm(list = ls())

setwd("D:/R projects/Park Grass")
load("D:/R projects/Park Grass/results analysing prior/Plot_code_2023_11/inter_all_merge_sp_clear.rdata")

source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')
library(lme4)
library(lmerTest)
library(ggeffects)
library(MuMIn)
library(ggplot2)
library(dplyr)

##### Draw effects of fertilizer and soil acidification using original data points
unique(inter_all_merge_sp_clear$treat)

inter_all_merge_sp_clear_ck_a = inter_all_merge_sp_clear %>% filter(treat == 'Nil' & subplot == 'a')%>% 
                                  summarise_at(vars(nd,lgfd, ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))
inter_all_merge_sp_clear_ck_d = inter_all_merge_sp_clear %>% filter(treat == 'Nil' & subplot == 'd')%>% 
  summarise_at(vars(nd,lgfd, ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))

inter_all_merge_sp_clear_NH4 = inter_all_merge_sp_clear %>% filter(N_type == 'NH4' & P == 0)
min(inter_all_merge_sp_clear_NH4$pH)
inter_all_merge_sp_clear_NH4_d = inter_all_merge_sp_clear %>% filter(N_type == 'NH4' & P == 0 & subplot == 'd')%>% 
                                  summarise_at(vars(nd,lgfd,ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))
inter_all_merge_sp_clear_NH4_a = inter_all_merge_sp_clear %>% filter(N_type == 'NH4' & P == 0 & subplot == 'a')%>% 
                                  summarise_at(vars(nd,lgfd,ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))
inter_all_merge_sp_clear_NO3_a = inter_all_merge_sp_clear %>% filter(N_type == 'NO3' & P == 0 & subplot == 'a')%>% 
                                  summarise_at(vars(nd,lgfd,ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))
inter_all_merge_sp_clear_NO3_d = inter_all_merge_sp_clear %>% filter(N_type == 'NO3' & P == 0 & subplot == 'd')%>% 
                                  summarise_at(vars(nd,lgfd,ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))
inter_all_merge_sp_clear_P_a = inter_all_merge_sp_clear %>% filter(P == 1 & N_type == 'Control' & subplot == 'a')%>% 
                                  summarise_at(vars(nd,lgfd,ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))
inter_all_merge_sp_clear_P_d = inter_all_merge_sp_clear %>% filter(P == 1 & N_type == 'Control' & subplot == 'd')%>% 
                                  summarise_at(vars(nd,lgfd,ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))
inter_all_merge_sp_clear_PNH4_a = inter_all_merge_sp_clear %>% filter(P == 1 & N_type == 'NH4' & subplot == 'a')%>% 
                                  summarise_at(vars(nd,lgfd,ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))
inter_all_merge_sp_clear_PNH4_d = inter_all_merge_sp_clear %>% filter(P == 1 & N_type == 'NH4' & subplot == 'd')%>% 
                                  summarise_at(vars(nd,lgfd,ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))
inter_all_merge_sp_clear_PNO3_a = inter_all_merge_sp_clear %>% filter(P == 1 & N_type == 'NO3' & subplot == 'a')%>% 
                                  summarise_at(vars(nd,lgfd,ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))
inter_all_merge_sp_clear_PNO3_d = inter_all_merge_sp_clear %>% filter(P == 1 & N_type == 'NO3' & subplot == 'd')%>% 
                                  summarise_at(vars(nd,lgfd,ablgfd, pH), c(mean = mean, sd = sd, function(x) {mean(unique(x))}))

dat_fertilizer_ph = cbind(treat = c('Control', 'Control', 'NH4', 'NH4', 'NO3', 'NO3', 'P',
                                    'P', 'NH4 & P', 'NH4 & P', 'NO3 & P','NO3 & P'
                                    ),
                          subplot = c('a','d', 'a', 'd', 'a', 'd', 'a', 'd', 'a', 'd', 'a', 'd'
                                      ),
                          rbind(inter_all_merge_sp_clear_ck_a,
                                inter_all_merge_sp_clear_ck_d,
                          inter_all_merge_sp_clear_NH4_a,
                          inter_all_merge_sp_clear_NH4_d,
                          inter_all_merge_sp_clear_NO3_a,
                          inter_all_merge_sp_clear_NO3_d,
                          inter_all_merge_sp_clear_P_a,
                          inter_all_merge_sp_clear_P_d,
                          inter_all_merge_sp_clear_PNH4_a,
                          inter_all_merge_sp_clear_PNH4_d,
                          inter_all_merge_sp_clear_PNO3_a,
                          inter_all_merge_sp_clear_PNO3_d
                          )) %>% select('treat','subplot', 'nd_mean',
                                        'nd_sd','lgfd_mean','lgfd_sd',
                                        'ablgfd_mean','ablgfd_sd','pH_fn1')
colnames(dat_fertilizer_ph)[9] = 'pH'
dat_fertilizer_ph$pH_round = round(dat_fertilizer_ph$pH)
dat_fertilizer_ph$pH_round = factor(dat_fertilizer_ph$pH_round) 

#### Draw plot for ck_fertilizer_ph
spss.f = function(x) log10(1-x)
x = seq(-1, 100, 0.001)
spss.ff = function(x) -log10(1-x)

(Fig.3 = ggplot(NULL) +
    geom_pointrange(data = dat_fertilizer_ph, aes(x = nd_mean, y = ablgfd_mean,
                                                  ymin = ablgfd_mean-ablgfd_sd,
                                                  ymax = ablgfd_mean+ablgfd_sd,
                                                  color = treat,
                                                  shape = subplot),
                    alpha = 0.5, fatten = 80, linewidth = 8)+
    geom_pointrange(data = dat_fertilizer_ph, aes(x = nd_mean, y = ablgfd_mean,
                                                  xmin = nd_mean-nd_sd,
                                                  xmax = nd_mean+nd_sd,
                                                  color = treat,
                                                  shape = subplot),
                    alpha = 0.5, fatten = 80, linewidth = 8)+
    scale_color_brewer(palette="Set2")+
    scale_fill_brewer(palette="Set2")+
    scale_shape_manual(values = c(15, 16)) + 
    #geom_hline(yintercept=0, linetype="dashed", linewidth=3) +
    #geom_vline(xintercept=0, linetype="dashed", linewidth=3) +
    xlab("Niche difference") +
    ylab(expression(paste(log[10],
                          "(Fitness difference)",
                          sep=' ')))+
    #stat_function(fun=spss.f, colour="black", size = 5)+
    stat_function(fun=spss.ff, colour="black", size = 5)+
    xlim(0.5, 1) + 
    ylim(0, 0.8)+
    #scale_x_continuous(breaks=c(-1, 1)) +
    #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
    guides(colour=guide_legend(title='Fertilizer',
                               override.aes = list(size = 10)),
           shape = guide_legend(title='Lime',
                                override.aes = list(size = 10))) +
    theme_custom()+
    theme(legend.position = 'right',
          legend.key.height = unit(5, "cm"),
          legend.spacing.x = unit(5, "cm"),
          legend.margin = margin(t = 10, r = 10, b = 10, l = 50)))


ggsave('results analysing prior/Main_plot_202311/Fig.3.svg',
     plot = Fig.3, 
     width = 120, height = 90, dpi = 600, units = 'cm',
     limitsize = F)

