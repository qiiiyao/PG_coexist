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

colors_2d = c("grey50","#CC79A7")
colors_3d_1 = c("grey50", "#009E73", "#f2c949")
colors_3d_2 = c("#48a3a5", "#f2c949", "#CC79A7")

load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_l.rdata")

## Analyzing the data derived from best and reasonable model: ricker_log
inter_all_merge_sp_clear = inter_all_merge_sp_clear_l$ricker_log
inter_all_merge_justclear = inter_all_merge_justclear_l$ricker_log

rm(inter_all_merge_justclear_l)
rm(inter_all_merge_sp_clear_l)

#### Selecting FYM treatment ####
inter_all_fym_sp_clear = inter_all_merge_sp_clear %>%
  filter((str_detect(treat, "FYM") | treat == 'Nil') & !str_detect(treat, "PK")  )
unique(inter_all_fym_sp_clear$plot)
unique(inter_all_fym_sp_clear$treat)
inter_all_fym_sp_clear$FYM = 1
inter_all_fym_sp_clear[inter_all_fym_sp_clear$treat == 'Nil',]$FYM = 0

#### r ####
source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')
library(lme4)
library(lmerTest)
library(ggeffects)
library(MuMIn)
library(ggplot2)

inter_all_fym_sp_clear_s = inter_all_fym_sp_clear %>%
  group_by(FYM, pH,
           fg_i,
           plot, subplot, sp_bio_i) %>%
  summarise_at(vars('r_i'),
               mean, na.rm = T)

inter_all_fym_sp_clear_s$sqrt.r_i = sqrt(inter_all_fym_sp_clear_s$r_i)
inter_all_fym_sp_clear_s$fg_i = factor(inter_all_fym_sp_clear_s$fg_i, levels = c('Grass',
                                                                                     'Forb',
                                                                                     'Legume'))
inter_all_fym_sp_clear_s$FYM = as.factor(inter_all_fym_sp_clear_s$FYM)

## modelling
mod_r_i_single_lme_reml = lmer(r_i ~ FYM + pH
                               + (1|sp_bio_i),
                               data = inter_all_fym_sp_clear_s, REML = T)
lrt_test = drop1_me(mod_r_i_single_lme_reml, test = 'Chisq')
summary(mod_r_i_single_lme_reml)

### FYM * functional group
mrg.forfg_reml = lmer(r_i ~ FYM + pH + fg_i+
                        FYM:fg_i+
                        pH:fg_i
                      +(1|sp_bio_i),
                      data = inter_all_fym_sp_clear_s,
                      REML = T)

summary(mrg.forfg_reml)
drop1_me(mrg.forfg_reml, test = 'Chisq')

#### Get the model predictive value
mod_r_i_single_lme_FYM_pre = ggpredict(mod_r_i_single_lme_reml,
                                     type = 'fixed', terms = 'FYM')
mod_r_i_single_lme_FYM_pre$x = as.factor(mod_r_i_single_lme_FYM_pre$x)

##### Draw single factor plot
(r.FYM = ggplot()+
    geom_jitter(data = inter_all_fym_sp_clear_s, mapping = aes(x = FYM,
                                                                 y = r_i,
                                                                 color = FYM),
                width = 0.3,shape = 21, stroke = 4, size = 15,
                alpha = 0.15)+
    geom_violin(data = inter_all_fym_sp_clear_s, mapping = aes(x = FYM,
                                                                 y = r_i,
                                                                 color = FYM),
                width = 1,alpha = 0
                ,size = 3
    )+
    geom_errorbar(data = mod_r_i_single_lme_FYM_pre,
                  mapping = aes(x = x, ymin = conf.low, ymax = conf.high, color = x)
                  ,width = 0.2, linewidth = 4
    )+
    scale_color_manual(values = colors_2d)+
    #geom_pointrange(data = mod_r_i_single_lme_FYM_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    #ggplot()+
    labs(x = '  ', y = 'r'
         , fontface = 'bold'
    ) +
    annotate("text", x = 1.5, y = 5.2,
             label = paste("LRT = 2.977, p", '= 0.084', "."), size = 18)+
    scale_x_discrete(labels = c("Control",
                                "FYM")) +
    scale_y_continuous(limits = c(0.5, 5.2), breaks = c(1, 2, 3, 4, 5)) +
    theme_custom())

#### ND ####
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
pre_nd_forfg_P = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                         terms=c("ffg_ij2",
                                                 "P"), type = 'fixed'))
colnames(pre_nd_forfg_P)[6] = 'P'
colnames(pre_nd_forfg_P)[1] = 'fg'
pre_nd_forfg_P = pre_nd_forfg_P %>% filter(fg %in% c('Grass-Forb',
                                                     'Grass-Legume',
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
    annotate("text", x = 2, y = 0.888,
             label = paste("LRT = 181.51, p <", '0.001', "***"),
             size = 35)+
    scale_x_discrete() +
    scale_color_manual(labels=c('Control',
                                expression("NH"["4"]^"+"),
                                expression("NO"["3"]^"-")),
                       values=colors_3d_1)+
    scale_fill_manual(labels=c('Control',
                               expression("NH"["4"]^"+"),
                               expression("NO"["3"]^"-")),
                      values=colors_3d_1)+
    
    labs(x = NULL, y = "ND")+
    scale_y_continuous(limits = c(0.78, 0.89), breaks = seq(0.78, 0.88, 0.02)) +
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    # theme_test()
    theme_longlabel()+
    theme(text = element_text(size = 180),
          axis.text.x = element_blank(),
          axis.title = element_text(face = 'bold'),
          legend.title = element_blank(),
          legend.key = element_rect(fill = 'white', color = 'white'),
          legend.text = element_text(size = 85),
          legend.position = 'top'))



#### FD ####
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
mod_fd_forfg_reml = lmer(lgfd ~ N_type + P + pH + ffg_ij1 +
                           N_type:pH+
                           N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1 + (1|sp_bio_pair),
                         data = inter_all_fym_sp_clear_forfg, REML = T)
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

v = seq(min(inter_all_fym_sp_clear$pH), max(inter_all_fym_sp_clear$pH),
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
    scale_y_continuous(limits = c(-0.1, 0.24), breaks = seq(-0.1, 0.2, 0.05))+
    scale_color_manual(labels=c('Control',
                                expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                       values=colors_3d_1)+
    scale_fill_manual(labels=c('Control',
                               expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                      values=colors_3d_1)+
    annotate("text", x = 2, y = 0.23,
             label = paste("LRT = 220.08, p <", '0.001', "***"),size = 35)+
    labs(x = '  ', y = 'log10(FD)')+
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
    scale_y_continuous(limits = c(-0.1, 0.24), breaks = seq(-0.1, 0.2, 0.05))+
    scale_color_manual(labels=c('Control',
                                "P"),values=colors_2d)+
    scale_fill_manual(labels=c('Control',
                               "P"),values=colors_2d)+
    labs(x = '  ', y = NULL)+
    annotate("text", x = 2, y = 0.23,
             label = paste("LRT = 120.11, p <", '0.001', "***"),
             size = 35)+
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    #theme(legend.position = 'top')+
    theme(text = element_text(size = 180),
          legend.title = element_text(size = 85),
          legend.text = element_text(size = 85)))
