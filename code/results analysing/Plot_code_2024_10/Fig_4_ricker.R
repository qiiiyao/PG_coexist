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

load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_l.rdata")

## Analyzing the data derived from best model: ricker
inter_all_merge_sp_clear = as.data.frame(inter_all_merge_sp_clear_l$ricker)
inter_all_merge_justclear = as.data.frame(inter_all_merge_justclear_l$ricker)

rm(inter_all_merge_justclear_l)
rm(inter_all_merge_sp_clear_l)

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

pre_nd_forfg_P = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                         terms=c("ffg_ij2",
                                                 "P"), type = 'fixed'))
colnames(pre_nd_forfg_P)[6] = 'P'
colnames(pre_nd_forfg_P)[1] = 'fg'
pre_nd_forfg_P = pre_nd_forfg_P %>% filter(fg %in% c('Grass-Forb', 'Grass-Legume',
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
pre_nd_forfg_pH = pre_nd_forfg_pH %>% filter(fg %in% c('Grass-Forb', 'Grass-Legume',
                                                       'Forb-Legume'))

(nd.fg.N_type = ggplot() + 
    geom_point(data = pre_nd_forfg_N,
               aes(x = fg, y = predicted,
                   color = N_type, fill = N_type),
               shape=21, size=24,
               position = position_dodge(width = 0.3))+
    geom_errorbar(data = pre_nd_forfg_N,
                  aes(x = fg, ymin = conf.low,
                      ymax = conf.high, color = N_type),
                  width = 0.4,linewidth = 4,
                  position = position_dodge(width = 0.3))+
    annotate("text", x = 2, y = 0.795,
             label = paste("LRT = 120.18, p <", '0.001', "***"),
             size = 35)+
    scale_x_discrete() +
    scale_color_manual(labels=c('Control',
                                expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                       values=c("#666666", "aquamarine4","darkolivegreen3"))+
    scale_fill_manual(labels=c('Control',
                               expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                      values=c("#666666", "aquamarine4","darkolivegreen3"))+
    
    labs(x = NULL, y = "ND")+
    scale_y_continuous(limits = c(0.55, 0.80), breaks = seq(0.55, 0.75, 0.05)) +
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    theme(text = element_text(size = 180),
          axis.text.x = element_blank(),
          axis.title = element_text(face = 'bold'),
          legend.title = element_blank(),
          legend.key = element_rect(fill = 'white', color = 'white'),
          legend.text = element_text(size = 85),
          legend.position = 'top'))

(nd.fg.P = ggplot() + 
    geom_point(data = pre_nd_forfg_P,
               aes(x = fg, y = predicted,
                   color = P, fill = P),
               shape=21, size=24,
               position = position_dodge(width = 0.3))+
    geom_errorbar(data = pre_nd_forfg_P,
                  aes(x = fg, ymin = conf.low,
                      ymax = conf.high, color = P),
                  width = 0.4,linewidth = 4,
                  position = position_dodge(width = 0.3))+
    scale_y_continuous(limits = c(0.55, 0.80), breaks = seq(0.55, 0.75, 0.05)) +
    scale_color_manual(labels=c('Control',
                                "P"),values=c("#666666", "lightgoldenrod1"))+
    scale_fill_manual(labels=c('Control',
                               "P"),values=c("#666666", "lightgoldenrod1"))+
    annotate("text", x = 2, y = 0.795,
             label = paste("LRT = 33.55, p <", '0.001', "***"),
             size = 35)+
    labs(x = NULL, y = NULL)+
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+ 
    theme(text = element_text(size = 180),
          axis.text.x = element_blank(),
          axis.title = element_text(face = 'bold'),
          legend.title = element_blank(),
          legend.key = element_rect(fill = 'white', color = 'white'),
          legend.text = element_text(size = 85),
          legend.position = 'top'))

(nd.fg.pH = ggplot() +
    geom_point(data = pre_nd_forfg_pH,
               aes(x = fg, y = predicted,
                   color = pH, fill = pH),
               shape=21, size=24,
               position = position_dodge(width = 0.3))+
    geom_errorbar(data = pre_nd_forfg_pH,
                  aes(x = fg, ymin = conf.low,
                      ymax = conf.high, color = pH),
                  width = 0.4,linewidth = 4,
                  position = position_dodge(width = 0.3))+
    scale_y_continuous(limits = c(0.55, 0.87), breaks = seq(0.55, 0.80, 0.05)) +
    scale_color_manual(labels=c('3.47',
                                "5.23", "7"),
                       values=c("#B85042", "#4A708B","#DDC3A5"))+
    scale_fill_manual(labels=c('3.47',
                               "5.23", "7"),
                      values=c("#B85042", "#4A708B","#DDC3A5"))+
    annotate("text", x = 2, y = 0.865,
             label = paste("LRT = 43.42, p <", '0.001', "***"),
             size = 35)+
    labs(x = NULL, y = NULL)+
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    theme(text = element_text(size = 180),
          axis.text.x = element_blank(),
          axis.title = element_text(face = 'bold'),
          legend.title = element_text(size = 85),
          legend.key = element_rect(fill = 'white', color = 'white'),
          legend.text = element_text(size = 85),
          legend.position = 'top'))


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

pre_fd_forfg_P = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                         terms=c("ffg_ij1",
                                                 "P"), type = 'fixed'))
colnames(pre_fd_forfg_P)[6] = 'P'
colnames(pre_fd_forfg_P)[1] = 'fg'
pre_fd_forfg_P = pre_fd_forfg_P %>% filter(fg %in% c('Grass-Forb', 'Grass-Legume',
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

##### Draw plots
(fd.fg.N_type = ggplot() + 
    geom_point(data = pre_fd_forfg_N_type,
               aes(x = fg, y = predicted,
                   color = N_type, fill = N_type),
               shape=21, size=24,
               position = position_dodge(width = 0.3))+
    geom_errorbar(data = pre_fd_forfg_N_type,
                  aes(x = fg, ymin = conf.low,
                      ymax = conf.high, color = N_type),
                  width = 0.4,linewidth = 4,
                  position = position_dodge(width = 0.3))+
    scale_x_discrete() +
    scale_y_continuous(limits = c(-0.2, 0.31), breaks = seq(-0.2, 0.2, 0.1),
                       labels = scales::label_number(accuracy = 0.01))+
    scale_color_manual(labels=c('Control',
                                expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                       values=c("#666666", "aquamarine4","darkolivegreen3"))+
    scale_fill_manual(labels=c('Control',
                               expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                      values=c("#666666", "aquamarine4","darkolivegreen3"))+
    annotate("text", x = 2, y = 0.29,
             label = paste("LRT = 110.45, p <", '0.001', "***"),
             size = 35)+
    labs(x = '  ', y = 'log(FD)')+
    #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    #theme(legend.position = 'top')+
    theme(text = element_text(size = 180),
          legend.title = element_text(size = 85),
          legend.text = element_text(size = 85)))

(fd.fg.P = ggplot() + 
    geom_point(data = pre_fd_forfg_P,
               aes(x = fg, y = predicted,
                   color = P, fill = P),
               shape=21, size=24,
               position = position_dodge(width = 0.3))+
    geom_errorbar(data = pre_fd_forfg_P,
                  aes(x = fg, ymin = conf.low,
                      ymax = conf.high, color = P),
                  width = 0.4,linewidth = 4,
                  position = position_dodge(width = 0.3))+
    scale_x_discrete() +
    scale_y_continuous(limits = c(-0.2, 0.31), breaks = seq(-0.2, 0.2, 0.1),
                       labels = scales::label_number(accuracy = 0.01))+
    scale_color_manual(labels=c('Control',
                                "P"),values=c("#666666", "lightgoldenrod1"))+
    scale_fill_manual(labels=c('Control',
                               "P"),values=c("#666666", "lightgoldenrod1"))+
    labs(x = '  ', y = NULL)+
    annotate("text", x = 2, y = 0.29,
             label = paste("LRT = 58.05, p <", '0.001', "***"),
             size = 35)+
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    #theme(legend.position = 'top')+
    theme(text = element_text(size = 180),
          legend.title = element_text(size = 85),
          legend.text = element_text(size = 85)))

(fd.fg.pH = ggplot() +
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = pre_fd_forfg_pH,
               aes(x = fg, y = predicted,
                   color = pH, fill = pH),
               shape=21, size=24,
               position = position_dodge(width = 0.3))+
    geom_errorbar(data = pre_fd_forfg_pH,
                  aes(x = fg, ymin = conf.low,
                      ymax = conf.high, color = pH),
                  width = 0.4,linewidth = 4,
                  position = position_dodge(width = 0.3))+
    scale_y_continuous(limits = c(-0.2, 0.31), breaks = seq(-0.2, 0.2, 0.1),
                       labels = scales::label_number(accuracy = 0.01))+
    scale_color_manual(labels=c('3.47',
                                "5.23", "7"),
                       values=c("#B85042", "#4A708B","#DDC3A5"))+
    scale_fill_manual(labels=c('3.47',
                               "5.23", "7"),
                      values=c("#B85042", "#4A708B","#DDC3A5"))+
    labs(x = '  ', y = NULL)+
    annotate("text", x = 2, y = 0.29,
             label = paste("LRT = 47.77, p <", '0.001', "***"),
             size = 35)+
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    #theme(legend.position = 'top')+
    theme(text = element_text(size = 180),
          legend.title = element_text(size = 85),
          legend.text = element_text(size = 85)))


### nd fd for transient treatment #####
load("model_comparison/species_level/code/merge_inter_intra/inter_all_recent_trans_clear_l.rdata")
inter_all_trans_clear = inter_all_recent_trans_clear_l$ricker
source('results analysing prior/plot_function.R')
library(lme4)
library(lmerTest)
library(MuMIn)

inter_all_trans_clear$ffg_ij2 = as.factor(inter_all_trans_clear$fg_ij2)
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

### Draw plots
(nd.trans.fg = ggplot() + 
    geom_point(data = pre_nd_transient_fg_1,
               aes(x = fg, y = predicted,
                   color = transient, fill = transient),
               shape=21, size=24,
               position = position_dodge(width = 0.3))+
    geom_errorbar(data = pre_nd_transient_fg_1,
                  aes(x = fg, ymin = conf.low,
                      ymax = conf.high, color = transient),
                  width = 0.4,linewidth = 4,
                  position = position_dodge(width = 0.3))+
    annotate("text", x = 2, y = 0.795,
             label = paste("LRT = 10.26, p <", '0.036', "*"),
             size = 35)+
    scale_x_discrete() +
    scale_color_manual(labels=c('N',
                                'N withheld'),values=c("aquamarine4", "#666666"))+
    scale_fill_manual(labels=c('N',
                               'N withheld'),values=c("aquamarine4", "#666666"))+
    
    labs(x = NULL, y = NULL)+
    scale_y_continuous(limits = c(0.55, 0.80), breaks = seq(0.55, 0.75, 0.05)) +
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    theme(text = element_text(size = 180),
          axis.text.x = element_blank(),
          axis.title = element_text(face = 'bold'),
          legend.title = element_blank(),
          legend.key = element_rect(fill = 'white', color = 'white'),
          legend.text = element_text(size = 85),
          legend.position = 'top'))


######## fd #######
### modify data\
inter_all_trans_clear$ablgfd = abs(inter_all_trans_clear$lgfd)
inter_all_trans_clear$ffg_ij1 = as.factor(inter_all_trans_clear$fg_ij1)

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

### Draw plots
(fd.trans.fg = ggplot() + 
    geom_point(data = pre_fd_transient_fg_1,
               aes(x = fg, y = predicted,
                   color = transient, fill = transient),
               shape=21, size=24,
               position = position_dodge(width = 0.3))+
    geom_errorbar(data = pre_fd_transient_fg_1,
                  aes(x = fg, ymin = conf.low,
                      ymax = conf.high, color = transient),
                  width = 0.4,linewidth = 4,
                  position = position_dodge(width = 0.3))+
    annotate("text", x = 2, y = 0.29,
             label = paste("LRT = 33.52, p <", '0.001', "***"),
             size = 35)+
    scale_x_discrete() +
    scale_color_manual(labels=c('N',
                                'N withheld'),values=c("aquamarine4", "#666666"))+
    scale_fill_manual(labels=c('N',
                               'N withheld'),values=c("aquamarine4", "#666666"))+
    
    labs(x = '  ', y = NULL)+
    scale_y_continuous(limits = c(-0.2, 0.31), breaks = seq(-0.2, 0.2, 0.1),
                       labels = scales::label_number(accuracy = 0.01))+
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    #theme(legend.position = 'top')+
    theme(text = element_text(size = 180),
          legend.title = element_text(size = 85),
          legend.text = element_text(size = 85)))


####### Merge normal and transient plots ######
library(cowplot)
library(ggpubr)
gap = ggplot(NULL)+theme_void()
#### Merge plots ####
library(cowplot)
Fig.4 = ggdraw() +
  draw_plot(nd.fg.N_type, 0.012, .60, .248, .39) +
  draw_plot(nd.trans.fg, .281, .60, .224, .39) +
  draw_plot(nd.fg.P, .526, .60, .224, .39) +
  draw_plot(nd.fg.pH, 0.771, .60, .224, .39) +
  draw_plot(fd.fg.N_type, 0, 0, .26, .595) +
  draw_plot(fd.trans.fg, .27, 0, .235, .595) +
  draw_plot(fd.fg.P, .515, 0, .235, .595) +
  draw_plot(fd.fg.pH, 0.76, 0, .235, .595) +
  draw_plot_label(c("a)", "b)", "c)", "d)", "e)", "f)", "g)", "h)"),
                  c(0.026, 0.272, .526-0.009,0.771-0.009, 0.03, 0.275, 0.518, 0.763),
                  c(0.98, 0.98, 0.98, 0.98, 0.60, 0.60, 0.60, 0.60),
                  size = 120) + 
  draw_plot_label("Functional group", fontface = 'bold',
                  size = 150,
                  x = 0.33, y = 0.05)

setwd("D:/R projects/Park Grass")
ggsave('results analysing prior/Main_plot_202410/Fig.4_ricker.svg',
       plot = Fig.4, 
       width = 250, height = 160, dpi = 600, units = 'cm',
       limitsize = F)

