### Clear work place ###
rm(list = ls())

setwd("D:/R projects/Park Grass")

source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')
library(lme4)
library(lmerTest)
library(ggeffects)
library(MuMIn)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(stringr)

load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_l.rdata")

colors_2d = c('#0072b2',"#CC79A7")
colors_3d = c('#0072b2', "#019E74", "#CC79A7")

## Analyzing the data derived from best model: ricker_log
inter_all_merge_sp_clear = as.data.frame(inter_all_merge_sp_clear_l$ricker_log)
inter_all_merge_justclear = as.data.frame(inter_all_merge_justclear_l$ricker_log)

rm(inter_all_merge_justclear_l)
rm(inter_all_merge_sp_clear_l)


#### Selecting FYM treatment ####
inter_all_fym_sp_clear = inter_all_merge_sp_clear %>%
  filter((str_detect(treat, "FYM") | treat == 'Nil') & !str_detect(treat, "PK")  )
unique(inter_all_fym_sp_clear$plot)
unique(inter_all_fym_sp_clear$treat)
inter_all_fym_sp_clear$FYM = 1
inter_all_fym_sp_clear[inter_all_fym_sp_clear$treat == 'Nil',]$FYM = 0

# Excluding FYM treatment
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% filter(!is.na(dim))

inter_all_merge_sp_clear$plot_sp_pair = paste(inter_all_merge_sp_clear$plot,
                                             inter_all_merge_sp_clear$sp_bio_pair,
                                             sep = '_')
inter_all_merge_sp_clear$ablgfd = abs(inter_all_merge_sp_clear$lgfd)
inter_all_merge_sp_clear$ffg_ij1 = as.factor(inter_all_merge_sp_clear$fg_ij1)


#### Community level #####
### nd fd for normal treatment #######
####### nd ########
inter_all_merge_sp_clear$ffg_ij2 = as.factor(inter_all_merge_sp_clear$fg_ij2)
mod_nd_forfg_reml = lmer(nd ~ N_type + 
                           P + pH + N_type:pH+ ffg_ij2 +
                           N_type:ffg_ij2 +
                           P:ffg_ij2 + pH:ffg_ij2 +
                           (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear, REML = T,
                         na.action=na.fail)

summary(mod_nd_forfg_reml)
lrt_test = drop1_me(mod_nd_forfg_reml, test = 'Chisq')

## draw the effects
### draw mod_nd_forfg_reml model effects
pre_nd_forfg_N = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                         terms=c("ffg_ij2",
                                                 "N_type"),
                                         type = 'fixed'))
colnames(pre_nd_forfg_N)[6] = 'N_type'
colnames(pre_nd_forfg_N)[1] = 'fg'
pre_nd_forfg_N = pre_nd_forfg_N %>% filter(fg %in% c('Grass-Forb',
                                                     'Grass-Legume',
                                                     'Forb-Legume'))
pre_nd_forfg_N$fg = factor(pre_nd_forfg_N$fg,
                           levels = c('Grass-Forb',
                                      'Grass-Legume',
                                      'Forb-Legume'))

pre_nd_forfg_P = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                         terms=c("ffg_ij2",
                                                 "P"), type = 'fixed'))
colnames(pre_nd_forfg_P)[6] = 'P'
colnames(pre_nd_forfg_P)[1] = 'fg'
pre_nd_forfg_P = pre_nd_forfg_P %>% filter(fg %in% c('Grass-Forb',
                                                     'Grass-Legume',
                                                     'Forb-Legume'))
pre_nd_forfg_P$fg = factor(pre_nd_forfg_P$fg,
                           levels = c('Grass-Forb',
                                      'Grass-Legume',
                                      'Forb-Legume'))

v = seq(min(inter_all_merge_sp_clear$pH), max(inter_all_merge_sp_clear$pH),
        length.out = 3)
v = round(v, 2)
pre_nd_forfg_pH = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                          terms=c("ffg_ij2",
                                                  "pH[v]"),
                                          type = 'fixed'))
colnames(pre_nd_forfg_pH)[6] = 'pH'
colnames(pre_nd_forfg_pH)[1] = 'fg'
pre_nd_forfg_pH = pre_nd_forfg_pH %>% filter(fg %in% c('Grass-Forb',
                                                       'Grass-Legume',
                                                       'Forb-Legume'))
pre_nd_forfg_pH$fg = factor(pre_nd_forfg_pH$fg,
                           levels = c('Grass-Forb',
                                      'Grass-Legume',
                                      'Forb-Legume'))
(nd.fg.N_type = ggplot() + 
    geom_point(data = pre_nd_forfg_N,
               aes(x = fg, y = predicted,
                   color = N_type, fill = N_type),
               shape=21, 
               size=4.5,
               position = position_dodge(width = 0.4))+
    geom_pointrange(data = pre_nd_forfg_N,
                  aes(x = fg, ymin = conf.low,
                      ymax = conf.high, y = predicted,
                      color = N_type),
                  linewidth = 1.5,
                  position = position_dodge(width = 0.4))+
    annotate("text", x = 2, y = 0.885,
             label = "LRT = 181.51\np < 0.001***"
             #,size = 35
             )+
    scale_x_discrete() +
    scale_color_manual(labels=c('Control',
                                expression("NH"["4"]^"+"),
                                expression("NO"["3"]^"-")),
                       values=colors_3d)+
    scale_fill_manual(labels=c('Control',
                               expression("NH"["4"]^"+"),
                               expression("NO"["3"]^"-")),
                      values=colors_3d)+
    labs(x = NULL, y = "Niche differences (ND)")+
    scale_y_continuous(limits = c(0.78, 0.89), breaks = seq(0.78, 0.88, 0.02)) +
    guides(colour=guide_legend(title = ''
                               #, override.aes = list(size = 0.5)
                               ),
           fill=guide_legend(title = ''
                             #,override.aes = list(size = 0.5)
                             )) +
   # theme_test()
    theme_for_longlabel()+
    theme(legend.position = 'top',
          axis.text.x = element_blank(),
          legend.key.spacing.x = unit(0.1, 'cm')
          ,legend.text = element_text(size = 10,
                                      margin = margin(l = -2.5, unit = "pt"))
          ))


(nd.fg.P = ggplot() + 
    geom_point(data = pre_nd_forfg_P,
               aes(x = fg, y = predicted,
                   color = P, fill = P),
               shape=21, 
               size=4.5,
               position = position_dodge(width = 0.4))+
    geom_pointrange(data = pre_nd_forfg_P,
                    aes(x = fg, ymin = conf.low,
                        ymax = conf.high, y = predicted,
                        color = P),
                    linewidth = 1.5,
                    position = position_dodge(width = 0.4))+
    scale_y_continuous(limits = c(0.78, 0.89), breaks = seq(0.78, 0.88, 0.02)) +
    scale_color_manual(labels=c('Control',
                                "P"),values=colors_2d)+
    scale_fill_manual(labels=c('Control',
                               "P"),values=colors_2d)+
    annotate("text", x = 2, y = 0.885,
             label = "LRT = 58.41\np < 0.001***"
             #,size = 35
             )+
    labs(x = NULL, y = NULL)+
    guides(colour=guide_legend(title = ''),
           fill=guide_legend(title = '')) +
    theme_for_longlabel()+ 
    #theme_test()+
    theme(legend.position = 'top',
          axis.text.x = element_blank()
          ,legend.text = element_text(size = 10,
                                      margin = margin(l = -3, unit = "pt"))))

(nd.fg.pH = ggplot() +
    geom_point(data = pre_nd_forfg_pH,
               aes(x = fg, y = predicted,
                   color = pH, fill = pH),
               shape=21, size=4.5,
               position = position_dodge(width = 0.4))+
    geom_pointrange(data = pre_nd_forfg_pH,
                    aes(x = fg, ymin = conf.low,
                        ymax = conf.high, y = predicted,
                        color = pH),
                    linewidth = 1.5,
                    position = position_dodge(width = 0.4))+
    scale_y_continuous(limits = c(0.78, 0.89),
                       breaks = seq(0.78, 0.88, 0.02)) +
    scale_color_manual(labels=c('3.47',
                                "5.23", "7"),
                       values=rev(colors_3d))+
    scale_fill_manual(labels=c('3.47',
                               "5.23", "7"),
                      values=rev(colors_3d))+
    annotate("text", x = 2, y = 0.885,
             label = "LRT = 59.94\np < 0.001***"
             #,size = 35
             )+
    labs(x = NULL, y = NULL)+
    guides(colour=guide_legend(title = 'pH'),
           fill=guide_legend(title = 'pH')) +
    theme_for_longlabel()+
    theme(legend.position = 'top',
          axis.text.x = element_blank(),
          legend.key.spacing.x = unit(0.01, 'cm')
          ,legend.text = element_text(size = 10,
                                      margin = margin(l = -3, unit = "pt"))))


### fd #######
inter_all_merge_sp_clear_intra_fg = inter_all_merge_sp_clear %>% 
  filter(fg_ij2 %in% c('Grass-Grass',
                       'Forb-Forb',
                       'Legume-Legume'))

inter_all_merge_sp_clear_intra_fg = arrange(inter_all_merge_sp_clear_intra_fg,
                                            inter_all_merge_sp_clear_intra_fg$sp_bio_pair,
                                            inter_all_merge_sp_clear_intra_fg$dim,
                                            inter_all_merge_sp_clear_intra_fg$subplot)

inter_all_merge_sp_clear_intra_fg_1 = inter_all_merge_sp_clear_intra_fg %>%
  group_by(sp_bio_pair) %>%
  filter(fd[1] > 1)

inter_all_merge_sp_clear_inter_fg_1 = inter_all_merge_sp_clear %>% 
  filter(fg_ij1 %in% c('Grass-Forb',
                       'Grass-Legume',
                       'Forb-Legume')) %>% 
  arrange(ablgfd)


inter_all_merge_sp_clear_forfg = rbind(inter_all_merge_sp_clear_intra_fg_1,
                                       inter_all_merge_sp_clear_inter_fg_1)


##### Get the model effects
## FD
mod_fd_forfg_reml = lmer(lgfd ~ N_type + P + pH + ffg_ij1 +
                           N_type:pH+
                           N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1 + (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear_forfg, REML = T)
summary(mod_fd_forfg_reml)
lrt_test_fd = drop1_me(mod_fd_forfg_reml, test = 'Chisq')


##### Predict
pre_fd_forfg_N_type = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                              terms=c("ffg_ij1",
                                                      "N_type"),
                                              type = 'fixed'))
colnames(pre_fd_forfg_N_type)[c(1,6)] = c('fg','N_type')
pre_fd_forfg_N_type = pre_fd_forfg_N_type %>% filter(fg %in% c('Grass-Forb', 'Grass-Legume',
                                                               'Forb-Legume'))
pre_fd_forfg_N_type$fg = factor(pre_fd_forfg_N_type$fg,
                            levels = c('Grass-Forb',
                                       'Grass-Legume',
                                       'Forb-Legume'))


pre_fd_forfg_P = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                         terms=c("ffg_ij1",
                                                 "P"), type = 'fixed'))
colnames(pre_fd_forfg_P)[6] = 'P'
colnames(pre_fd_forfg_P)[1] = 'fg'
pre_fd_forfg_P = pre_fd_forfg_P %>% filter(fg %in% c('Grass-Forb', 'Grass-Legume',
                                                     'Forb-Legume'))
pre_fd_forfg_P$fg = factor(pre_fd_forfg_P$fg,
                                levels = c('Grass-Forb',
                                           'Grass-Legume',
                                           'Forb-Legume'))

v = seq(min(inter_all_merge_sp_clear$pH), max(inter_all_merge_sp_clear$pH),
        length.out = 3)
v = round(v, 2)
pre_fd_forfg_pH = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                          terms=c("ffg_ij1",
                                                  "pH[v]"), type = 'fixed'))
colnames(pre_fd_forfg_pH)[6] = 'pH'
colnames(pre_fd_forfg_pH)[1] = 'fg'
pre_fd_forfg_pH = pre_fd_forfg_pH %>% filter(fg %in% c('Grass-Forb', 'Grass-Legume',
                                                       'Forb-Legume'))
pre_fd_forfg_pH$fg = factor(pre_fd_forfg_pH$fg,
                           levels = c('Grass-Forb',
                                      'Grass-Legume',
                                      'Forb-Legume'))

##### Draw plots
(fd.fg.N_type = ggplot() + 
    geom_point(data = pre_fd_forfg_N_type,
               aes(x = fg, y = predicted,
                   color = N_type, fill = N_type),
               shape=21, size=4.5,
               position = position_dodge(width = 0.4))+
    geom_pointrange(data = pre_fd_forfg_N_type,
                    aes(x = fg, ymin = conf.low,
                        ymax = conf.high, y = predicted,
                        color = N_type),
                    linewidth = 1.5,
                    position = position_dodge(width = 0.4))+
    scale_x_discrete() +
    scale_y_continuous(limits = c(-0.1, 0.24), breaks = seq(-0.1, 0.2, 0.05))+
    scale_color_manual(labels=c('Control',
                                expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                       values=colors_3d)+
    scale_fill_manual(labels=c('Control',
                               expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                      values=colors_3d)+
    annotate("text", x = 2.05, y = 0.22,
             label = "LRT = 220.08\np < 0.001***"
             #,size = 35
             )+
    labs(x = '  ', y = 'Fitness differences (FD)')+
    #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
    guides(colour=guide_legend(title = ''),
           fill=guide_legend(title = '')) +
    theme_for_longlabel())

(fd.fg.P = ggplot() + 
    geom_point(data = pre_fd_forfg_P,
               aes(x = fg, y = predicted,
                   color = P, fill = P),
               shape=21, size=4.5,
               position = position_dodge(width = 0.4))+
    geom_pointrange(data = pre_fd_forfg_P,
                    aes(x = fg, ymin = conf.low,
                        ymax = conf.high, y = predicted,
                        color = P),
                    linewidth = 1.5,
                    position = position_dodge(width = 0.4))+
    scale_x_discrete() +
    scale_y_continuous(limits = c(-0.1, 0.24), breaks = seq(-0.1, 0.2, 0.05))+
    scale_color_manual(labels=c('Control',
                                "P"),values=colors_2d)+
    scale_fill_manual(labels=c('Control',
                               "P"),values=colors_2d)+
    labs(x = '  ', y = NULL)+
    annotate("text", x = 2, y = 0.22,
             label = "LRT = 120.11\np < 0.001***"
             #,size = 35
             )+
    guides(colour=guide_legend(title = ''),
           fill=guide_legend(title = '')) +
    theme_for_longlabel())

(fd.fg.pH = ggplot() +
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = pre_fd_forfg_pH,
               aes(x = fg, y = predicted,
                   color = pH, fill = pH),
               shape=21, size=4.5,
               position = position_dodge(width = 0.4))+
    geom_pointrange(data = pre_fd_forfg_pH,
                    aes(x = fg, ymin = conf.low,
                        ymax = conf.high, y = predicted,
                        color = pH),
                    linewidth = 1.5,
                    position = position_dodge(width = 0.4))+
    scale_y_continuous(limits = c(-0.1, 0.24), breaks = seq(-0.1, 0.2, 0.05))+
    scale_color_manual(labels=c('3.47',
                                "5.23", "7"),
                       values=rev(colors_3d))+
    scale_fill_manual(labels=c('3.47',
                               "5.23", "7"),
                      values=rev(colors_3d))+
    labs(x = '  ', y = NULL)+
    annotate("text", x = 2, y = 0.22,
             label = "LRT = 34.36\np < 0.001***"
             #,size = 35
             )+
    guides(colour=guide_legend(override.aes = list(size = 5))) +
    theme_for_longlabel())


### nd fd for transient treatment #####
load("model_comparison/species_level/code/merge_inter_intra/inter_all_recent_trans_clear_l.rdata")

## Analyzing the data derived from best model: ricker_log(n)
inter_all_trans_clear = inter_all_recent_trans_clear_l$ricker_log
rm(inter_all_recent_trans_clear_l)

inter_all_trans_clear$ffg_ij2 = as.factor(inter_all_trans_clear$fg_ij2)
inter_all_trans_clear$ffg_ij1 = as.factor(inter_all_trans_clear$fg_ij1)
inter_all_trans_clear_unlimed = inter_all_trans_clear %>% filter(lime == 0)
inter_all_trans_clear_limed = inter_all_trans_clear %>% filter(lime == 1)
inter_all_trans_clear$ablgfd = abs(inter_all_trans_clear$lgfd)
source('results analysing prior/plot_function.R')
library(lme4)
library(lmerTest)
library(MuMIn)

######## nd ##########
#mod_nd_forfg_reml = lmer(nd ~ transient + N_type + pH + ffg_ij2 +
#                         transient:N_type + transient:ffg_ij2 + 
#                         transient:pH + (1|sp_bio_pair),
#                       REML = T,
#                       data = inter_all_trans_clear)
#summary(mod_nd_forfg_reml)
#lrt_test_nd_trans = drop1_me(mod_nd_forfg_reml, test = 'Chisq')
#plot(inter_all_trans_clear$transient, inter_all_trans_clear$nd)

mod_nd_forfg_reml = lmer(nd ~ transient + ffg_ij2 + 
                           transient:ffg_ij2+ (1|sp_bio_pair),
                         REML = T,
                         data = inter_all_trans_clear)
summary(mod_nd_forfg_reml)


lrt_test_nd_trans = drop1_me(mod_nd_forfg_reml, test = 'Chisq')
#plot(inter_all_trans_clear$transient, inter_all_trans_clear$nd)


#### Get the model predictive value
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

dd = insight::get_data(mod_nd_forfg_reml, source = "frame")
#ggpredict(mod_nd_forfg_reml, terms = 'pH')
#newdat_transient_Ntype = data.frame(transient = rep(unique(dd$transient),each = 2),
#N_type = rep(unique(dd$N_type), 2), pH = mean(dd$pH),ffg_ij2 = unique(dd$ffg_ij2)[1])

#pre_nd_transient_Ntype = predict_me(mod_nd_forfg_reml,newdata = newdat_transient_Ntype,
#                                    terms = c('transient','N_type'))
#colnames(pre_nd_transient_Ntype)[3] = 'predicted'

newdat_transient_fg = data.frame(transient = rep(unique(dd$transient),
                                                 each = 6),
                                 ffg_ij2 = rep(unique(dd$ffg_ij2),2))

pre_nd_transient_fg = predict_me(mod_nd_forfg_reml,
                                 newdata = newdat_transient_fg,
                                 terms = c('transient',
                                           'ffg_ij2'))

pre_nd_transient_fg_1 = pre_nd_transient_fg %>% 
  filter(ffg_ij2 %in% c('Grass-Legume',
                        'Grass-Forb',
                        'Forb-Legume'))
colnames(pre_nd_transient_fg_1)[c(2,3)] = c('fg', 'predicted')
pre_nd_transient_fg_1$transient = as.factor(pre_nd_transient_fg_1$transient)
pre_nd_transient_fg_1$fg = factor(pre_nd_transient_fg_1$fg,
                            levels = c('Grass-Forb',
                                       'Grass-Legume',
                                       'Forb-Legume'))
### Draw plots
(nd.trans.fg = ggplot() + 
    geom_point(data = pre_nd_transient_fg_1,
               aes(x = fg, y = predicted,
                   color = transient, fill = transient),
               shape=21, size=4.5,
               position = position_dodge(width = 0.4))+
    geom_pointrange(data = pre_nd_transient_fg_1,
                    aes(x = fg, ymin = conf.low,
                        ymax = conf.high, y = predicted,
                        color = transient),
                    linewidth = 1.5,
                    position = position_dodge(width = 0.4))+
    annotate("text", x = 2, y = 0.94,
             label = paste("ns")
             #, size = 35
             )+
    scale_x_discrete() +
    scale_color_manual(labels=c('N',
                                'N withheld'),values=c(colors_3d[2], colors_2d[1]))+
    scale_fill_manual(labels=c('N',
                               'N withheld'),values=c(colors_3d[2], colors_2d[1]))+
    
    labs(x = NULL, y = NULL)+
    scale_y_continuous(limits = c(0.74, 0.94), breaks = seq(0.75, 0.90, 0.05)) +
    guides(colour=guide_legend(title = ''),
           fill=guide_legend(title = '')) +
    theme_for_longlabel()+
    theme(legend.position = 'top',
          axis.text.x = element_blank()
          ,legend.text = element_text(size = 10,
                                      margin = margin(l = -3, unit = "pt"))))


######## fd #######
### modify data
inter_all_trans_clear_intra_fg = inter_all_trans_clear %>% 
  filter(fg_ij2 %in% c('Grass-Grass',
                       'Forb-Forb',
                       'Legume-Legume'))

inter_all_trans_clear_intra_fg = arrange(inter_all_trans_clear_intra_fg,
                                         inter_all_trans_clear_intra_fg$sp_bio_pair,
                                         inter_all_trans_clear_intra_fg$dim,
                                         inter_all_trans_clear_intra_fg$subplot)

inter_all_trans_clear_intra_fg_1 = inter_all_trans_clear_intra_fg %>%
  group_by(sp_bio_pair) %>%
  filter(fd[1] > 1)

inter_all_trans_clear_inter_fg_1 = inter_all_trans_clear %>% 
  filter(fg_ij1 %in% c('Grass-Forb',
                       'Grass-Legume',
                       'Forb-Legume')) %>% 
  arrange(ablgfd)


inter_all_trans_clear_forfg = rbind(inter_all_trans_clear_intra_fg_1,
                                    inter_all_trans_clear_inter_fg_1)
inter_all_trans_clear_forfg_unlimed = inter_all_trans_clear_forfg %>% filter(lime == 0)
inter_all_trans_clear_forfg_limed = inter_all_trans_clear_forfg %>% filter(lime == 1)

## modelling
#mod_fd_forfg_reml = lmer(lgfd ~ transient + N_type + pH + ffg_ij1 +
#                          transient:N_type + transient:ffg_ij1 + 
#                     transient:pH + (1|sp_bio_pair),
#                      REML = T,
#                 data = inter_all_trans_clear_forfg)
#car::vif(mod_fd_forfg_reml)
#summary(mod_fd_forfg_reml)

#mod_fd_forNtype_reml = lmer(lgfd ~ transient + N_type + 
#                                 transient:N_type+ (1|sp_bio_pair),
#                           REML = T,
#                        data = inter_all_trans_clear_forfg)
#summary(mod_fd_forNtype_reml_unlime)


mod_fd_forfg_reml = lmer(lgfd ~ transient + ffg_ij1 + 
                           transient:ffg_ij1 + (1|sp_bio_pair),
                         REML = T,
                         data = inter_all_trans_clear_forfg)
summary(mod_fd_forfg_reml)
drop1_me(mod_fd_forfg_reml, test = 'Chisq')

#### Get the model predictive value
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

dd = insight::get_data(mod_fd_forfg_reml, source = "frame")

newdat_transient_fg = data.frame(transient = rep(unique(dd$transient),
                                                 each = 6),
                                 ffg_ij1 = rep(unique(dd$ffg_ij1),2)
                                 #N_type = unique(dd$N_type)[1],
                                 #pH = mean(dd$pH)
                                 
)

pre_fd_transient_fg = predict_me(mod_fd_forfg_reml,
                                 newdata = newdat_transient_fg,
                                 terms = c('transient',
                                           'ffg_ij1'))

pre_fd_transient_fg_1 = pre_fd_transient_fg %>% 
  filter(ffg_ij1 %in% c('Grass-Legume',
                        'Grass-Forb',
                        'Forb-Legume'))
colnames(pre_fd_transient_fg_1)[c(2,3)] = c('fg', 'predicted')
pre_fd_transient_fg_1$transient = as.factor(pre_fd_transient_fg_1$transient)
pre_fd_transient_fg_1$fg = factor(pre_fd_transient_fg_1$fg,
                                  levels = c('Grass-Forb',
                                             'Grass-Legume',
                                             'Forb-Legume'))
### Draw plots
(fd.trans.fg = ggplot() + 
    geom_point(data = pre_fd_transient_fg_1,
               aes(x = fg, y = predicted,
                   color = transient, fill = transient),
               shape=21, size=4.5,
               position = position_dodge(width = 0.4))+
    geom_pointrange(data = pre_fd_transient_fg_1,
                    aes(x = fg, ymin = conf.low,
                        ymax = conf.high, y = predicted,
                        color = transient),
                    linewidth = 1.5,
                    position = position_dodge(width = 0.4))+
    annotate("text", x = 2, y = 0.32,
             label = "LRT = 59.37\np < 0.001***"
             #,size = 35
             )+
    scale_x_discrete() +
    scale_color_manual(labels=c('N',
                                'N withheld'),values=c(colors_3d[2], colors_2d[1]))+
    scale_fill_manual(labels=c('N',
                               'N withheld'),values=c(colors_3d[2], colors_2d[1]))+
    
    labs(x = '  ', y = NULL)+
    scale_y_continuous(limits = c(-0.4, 0.36),
                       breaks = seq(-0.40, 0.30, 0.10),
                       labels = scales::label_number(accuracy = 0.01)) +
    guides(colour=guide_legend(title = ''),
           fill=guide_legend(title = '')) +
    theme_for_longlabel())




### nd fd for FYM treatment #####
#### nd ####
inter_all_fym_sp_clear$plot_sp_pair = paste(inter_all_fym_sp_clear$plot,
                                            inter_all_fym_sp_clear$sp_bio_pair,
                                            sep = '_')
inter_all_fym_sp_clear$ablgfd = abs(inter_all_fym_sp_clear$lgfd)
inter_all_fym_sp_clear$ffg_ij1 = as.factor(inter_all_fym_sp_clear$fg_ij1)
inter_all_fym_sp_clear$ffg_ij2 = as.factor(inter_all_fym_sp_clear$fg_ij2)

mod_nd_forfg_reml = lmer(nd ~  FYM + pH + ffg_ij2 +
                           FYM:ffg_ij2 + pH:ffg_ij2 +
                           (1|sp_bio_pair),
                         data = inter_all_fym_sp_clear, REML = T,
                         na.action=na.fail)

summary(mod_nd_forfg_reml)
lrt_test = drop1_me(mod_nd_forfg_reml, test = 'Chisq')

## draw the effects
pre_nd_forfg_FYM = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                           terms=c("ffg_ij2",
                                                   "FYM"), type = 'fixed'))
colnames(pre_nd_forfg_FYM)[6] = 'FYM'
colnames(pre_nd_forfg_FYM)[1] = 'fg'
pre_nd_forfg_FYM = pre_nd_forfg_FYM %>% filter(fg %in% c('Grass-Forb',
                                                         'Grass-Legume',
                                                         'Forb-Legume'))
pre_nd_forfg_FYM$fg = factor(pre_nd_forfg_FYM$fg,
                                  levels = c('Grass-Forb',
                                             'Grass-Legume',
                                             'Forb-Legume'))
(nd.fg.FYM = ggplot() + 
    geom_point(data = pre_nd_forfg_FYM,
               aes(x = fg, y = predicted,
                   color = FYM, fill = FYM),
               shape=21, size=4.5,
               position = position_dodge(width = 0.4))+
    geom_pointrange(data = pre_nd_forfg_FYM,
                    aes(x = fg, ymin = conf.low,
                        ymax = conf.high, y = predicted,
                        color = FYM),
                    linewidth = 1.5,
                    position = position_dodge(width = 0.4))+
    annotate("text", x = 2, y = 0.885,
             label = "LRT = 17.95\np = 0.003**"
             #,size = 35
             )+
    scale_color_manual(labels=c('Control',
                                'FYM'),
                       values=colors_2d)+
    scale_fill_manual(labels=c('Control',
                               'FYM'),
                      values=colors_2d)+
    
    scale_x_discrete() +
    labs(x = NULL, y = NULL)+
    scale_y_continuous(limits = c(0.78, 0.89), breaks = seq(0.78, 0.88, 0.02)) +
    guides(colour=guide_legend(title = ''),
           fill=guide_legend(title = '')) +
    # theme_test()
    theme_for_longlabel()+
    theme(legend.position = 'top',
          axis.text.x = element_blank()
          ,legend.text = element_text(size = 10,
                                      margin = margin(l = -3, unit = "pt"))))



#### fd ####
inter_all_fym_sp_clear_intra_fg = inter_all_fym_sp_clear %>% 
  filter(fg_ij2 %in% c('Grass-Grass',
                       'Forb-Forb',
                       'Legume-Legume'))

inter_all_fym_sp_clear_intra_fg = arrange(inter_all_fym_sp_clear_intra_fg,
                                          inter_all_fym_sp_clear_intra_fg$sp_bio_pair,
                                          inter_all_fym_sp_clear_intra_fg$dim,
                                          inter_all_fym_sp_clear_intra_fg$subplot)

inter_all_fym_sp_clear_intra_fg_1 = inter_all_fym_sp_clear_intra_fg %>%
  group_by(sp_bio_pair) %>%
  filter(fd[1] > 1)

inter_all_fym_sp_clear_inter_fg_1 = inter_all_fym_sp_clear %>% 
  filter(fg_ij1 %in% c('Grass-Forb',
                       'Grass-Legume',
                       'Forb-Legume')) %>% 
  arrange(ablgfd)


inter_all_fym_sp_clear_forfg = rbind(inter_all_fym_sp_clear_intra_fg_1,
                                     inter_all_fym_sp_clear_inter_fg_1)


##### Get the model effects
## FD
mod_fd_forfg_reml = lmer(lgfd ~ FYM + pH + ffg_ij2 +
                           FYM:ffg_ij2 + pH:ffg_ij2 +
                           (1|sp_bio_pair),
                         data = inter_all_fym_sp_clear_forfg, REML = T,
                         na.action=na.fail)
summary(mod_fd_forfg_reml)
lrt_test_fd = drop1_me(mod_fd_forfg_reml, test = 'Chisq')


##### Predict
pre_fd_forfg_FYM = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                           terms=c("ffg_ij2",
                                                   "FYM"), type = 'fixed'))
colnames(pre_fd_forfg_FYM)[6] = 'FYM'
colnames(pre_fd_forfg_FYM)[1] = 'fg'
pre_fd_forfg_FYM = pre_fd_forfg_FYM %>% filter(fg %in% c('Grass-Forb', 'Grass-Legume',
                                                         'Forb-Legume'))
pre_fd_forfg_FYM$fg = factor(pre_fd_forfg_FYM$fg,
                             levels = c('Grass-Forb',
                                        'Grass-Legume',
                                        'Forb-Legume'))
##### Draw plots
(fd.fg.FYM = ggplot() + 
    geom_point(data = pre_fd_forfg_FYM,
               aes(x = fg, y = predicted,
                   color = FYM, fill = FYM),
               shape=21, size=4.5,
               position = position_dodge(width = 0.4))+
    geom_pointrange(data = pre_fd_forfg_FYM,
                    aes(x = fg, ymin = conf.low,
                        ymax = conf.high, y = predicted,
                        color = FYM),
                    linewidth = 1.5,
                    position = position_dodge(width = 0.4))+
    scale_x_discrete() +
    scale_y_continuous(limits = c(-0.15, 0.24), breaks = seq(-0.1, 0.2, 0.05))+
    scale_color_manual(labels=c('Control',
                                "FYM"),values=colors_2d)+
    scale_fill_manual(labels=c('Control',
                               "FYM"),values=colors_2d)+
    labs(x = '  ', y = NULL)+
    annotate("text", x = 2, y = 0.22,
             label = "LRT = 21.00\np < 0.001***"
             #,size = 35
             )+
    guides(colour=guide_legend(title = ''),
           fill=guide_legend(title = '')) +
    theme_for_longlabel())


####### Merge normal and transient plots ######
library(cowplot)
library(ggpubr)

width = round(1/(4+1.1), 3)
gap = ggplot(NULL)+theme_void()
Fig.3 = ggdraw() +
  draw_plot(nd.fg.N_type, 0.007, .555, width*1.06, .445) +
  draw_plot(nd.trans.fg, 0.014+width*1.06, .55, width*0.96, .445) +
  draw_plot(nd.fg.P, 0.014+width*1.06+width*0.94+0.012, .55, width*0.96, .445) +
  draw_plot(nd.fg.FYM, 0.014+width*1.06+2*(width*0.94)+0.024, .555, width*0.96, .445) +
  draw_plot(nd.fg.pH, 0.014+width*1.06+3*(width*0.94)+0.036, .555, width*0.96, .445) +
  draw_plot(fd.fg.N_type, 0, 0, width*1.1, .55) +
  draw_plot(fd.trans.fg, 0+width*1.1, 0, width, .55) +
  draw_plot(fd.fg.P, 0+width*1.1+width, 0, width, .55) +
  draw_plot(fd.fg.FYM, 0+width*1.1+2*width, 0, width, .55) +
  draw_plot(fd.fg.pH, 0+width*1.1+3*width, 0, width, .55) +
  draw_plot_label(c("a", "b", "c", "d", "e",
                    "f", "g", "h", "i", "j"),
                  c(0.035, 0.017+width*1.04, 0.03+width*1.04+width*0.94, 0.023+width*1.04+2*(width*0.94)+0.018, 0.023+width*1.04+3*(width*0.94)+0.033,
                    0.035, 0.017+width*1.04, 0.03+width*1.04+width*0.94, 0.023+width*1.04+2*(width*0.94)+0.024, 0.023+width*1.04+3*(width*0.94)+0.036),
                  c(0.95, 0.95, 0.95, 0.95, 0.95,
                    0.56, 0.56, 0.56, 0.56, 0.56),
                  size = 18)+ 
  draw_plot_label("Functional group", fontface = 'plain',
                  size = 18,
                  x = 0.33, y = 0.05)
# Fig.3
setwd("D:/R projects/Park Grass")
ggsave('results analysing prior/Main_plot_202412/Fig.3_ricker_log.svg',
       plot = Fig.3, 
       width = 25*1.2, height = 16*1.2, dpi = 600, units = 'cm',
       limitsize = F)

