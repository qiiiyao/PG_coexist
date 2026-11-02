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

inter_all_merge_sp_clear$plot_sp_pair = paste(inter_all_merge_sp_clear$plot,
                                             inter_all_merge_sp_clear$sp_bio_pair,
                                             sep = '_')
inter_all_merge_sp_clear_new$plot_sp_pair = paste(inter_all_merge_sp_clear_new$plot,
                                                  inter_all_merge_sp_clear_new$sp_bio_pair,
                                              sep = '_')
inter_all_merge_sp_clear_2 = inter_all_merge_sp_clear %>% left_join(inter_all_merge_sp_clear_new[,c('plot_sp_pair', 'nd', 'fd')],
                                                                    join_by('plot_sp_pair'))


plot(inter_all_merge_sp_clear_2$nd.x, inter_all_merge_sp_clear_2$nd.y)
plot(inter_all_merge_sp_clear_2$fd.x, inter_all_merge_sp_clear_2$fd.y)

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
             label = paste("LRT = 59.58, p <", '0.001', "***"),
             size = 35)+
    scale_x_discrete() +
    scale_color_manual(labels=c('Control',
                                expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
    scale_fill_manual(labels=c('Control',
                               expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
    
    labs(x = NULL, y = expression("ND"))+
    scale_y_continuous(limits = c(0.695, 0.80), breaks = c(0.72, 0.74, 0.76, 0.78)) +
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    theme(text = element_text(size = 180),
          axis.text.x = element_blank(),
          legend.title = element_blank(),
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
    scale_y_continuous(limits = c(0.695, 0.80), breaks = c(0.72, 0.74, 0.76, 0.78)) +
    scale_color_manual(labels=c('Control',
                                "P"),values=c("#00ba38", "#56b4e9"))+
    scale_fill_manual(labels=c('Control',
                               "P"),values=c("#00ba38", "#56b4e9"))+
    annotate("text", x = 2, y = 0.795,
             label = paste("LRT = 68.87, p <", '0.001', "***"),
             size = 35)+
    labs(x = NULL, y = NULL)+
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+ 
    theme(text = element_text(size = 180),
          axis.text.x = element_blank(),
          legend.title = element_blank(),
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
    scale_y_continuous(limits = c(0.65, 0.99), breaks = c(0.65, 0.70, 0.75,
                                                          0.80, 0.85, 0.90,
                                                          0.95))+
    scale_color_manual(labels=c('3.47',
                                "5.23", "7"),
                       values=c("#00ba38", "#56b4e9","#e69f00"))+
    scale_fill_manual(labels=c('3.47',
                               "5.23", "7"),
                      values=c("#00ba38", "#56b4e9","#e69f00"))+
    annotate("text", x = 2, y = 0.98,
             label = paste("LRT = 24.07, p <", '0.001', "***"),
             size = 35)+
    labs(x = NULL, y = NULL)+
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    theme(text = element_text(size = 180),
          axis.text.x = element_blank(),
          legend.title =  element_text(size = 85),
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
    scale_y_continuous(limits = c(-0.2, 0.15), breaks = c(-0.15, -0.10,
                                                          -0.05, 0, 0.05, 0.10))+
    scale_color_manual(labels=c('Control',
                                expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                       values=c("#00ba38", "#56b4e9","#e69f00"))+
    scale_fill_manual(labels=c('Control',
                               expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                      values=c("#00ba38", "#56b4e9","#e69f00"))+
    annotate("text", x = 2, y = -0.18,
             label = paste("LRT = 61.80, p <", '0.001', "***"),
             size = 35)+
    labs(x = 'Functional group', y = 'log(fd)')+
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
    scale_y_continuous(limits = c(-0.2, 0.15), breaks = c(-0.15, -0.10,
                                                          -0.05, 0, 0.05, 0.10))+
    scale_color_manual(labels=c('Control',
                                "P"),values=c("#00ba38", "#56b4e9"))+
    scale_fill_manual(labels=c('Control',
                               "P"),values=c("#00ba38", "#56b4e9"))+
    labs(x = 'Functional group', y = NULL)+
    annotate("text", x = 2, y = -0.18,
             label = paste("LRT = 131.41, p <", '0.001', "***"),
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
    scale_y_continuous(limits = c(-0.4, 0.2), breaks = seq(-0.30, 0.15,
                                                           length = 4))+
    scale_color_manual(labels=c('3.47',
                                "5.23", "7"),
                       values=c("#00ba38", "#56b4e9","#e69f00"))+
    scale_fill_manual(labels=c('3.47',
                               "5.23", "7"),
                      values=c("#00ba38", "#56b4e9","#e69f00"))+
    labs(x = 'Functional group', y = NULL)+
    annotate("text", x = 2, y = -0.36,
             label = paste("LRT = 95.79, p <", '0.001', "***"),
             size = 35)+
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    #theme(legend.position = 'top')+
    theme(text = element_text(size = 180),
          legend.title = element_text(size = 85),
          legend.text = element_text(size = 85)))


### nd fd for transient treatment #####
load('results analysing prior/Plot_code_2023_11/inter_all_trans_clear.rdata')
inter_all_trans_clear_unlimed = inter_all_trans_clear %>% filter(lime == 0)
inter_all_trans_clear_limed = inter_all_trans_clear %>% filter(lime == 1)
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
    annotate("text", x = 2, y = 0.79,
             label = paste("ns"),
             size = 35)+
    scale_x_discrete() +
    scale_color_manual(labels=c('N',
                                'N withheld'),values=c("#00ba38", "#56b4e9"))+
    scale_fill_manual(labels=c('N',
                               'N withheld'),values=c("#00ba38", "#56b4e9"))+
    
    labs(x = NULL, y = NULL)+
    scale_y_continuous(limits = c(0.60, 0.80), breaks = seq(0.60, 0.75, 0.05)) +
    guides(colour=guide_legend(override.aes = list(size = 40))) +
    theme_longlabel()+
    theme(text = element_text(size = 180),
          axis.text.x = element_blank(),
          legend.title = element_blank(),
          legend.text = element_text(size = 85),
          legend.position = 'top'))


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
    annotate("text", x = 2, y = -0.18,
             label = paste("LRT = 33.52, p <", '0.001', "***"),
             size = 35)+
    scale_x_discrete() +
    scale_color_manual(labels=c('N',
                                'N withheld'),values=c("#00ba38", "#56b4e9"))+
    scale_fill_manual(labels=c('N',
                               'N withheld'),values=c("#00ba38", "#56b4e9"))+
    
    labs(x = 'Functional group', y = NULL)+
    scale_y_continuous(limits = c(-0.2, 0.15),
                       breaks = seq(-0.15, 0.15, length.out =7)[0:6]) +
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
  draw_plot(nd.fg.N_type, 0.006, .60, .233, .39) +
  draw_plot(nd.trans.fg, .256, .60, .233, .39) +
  draw_plot(nd.fg.P, .506, .60, .233, .39) +
  draw_plot(nd.fg.pH, 0.75, .60, .24, .39) +
  draw_plot(fd.fg.N_type, 0, 0, .24, .595) +
  draw_plot(fd.trans.fg, .25, 0, .24, .595) +
  draw_plot(fd.fg.P, .50, 0, .24, .595) +
  draw_plot(fd.fg.pH, 0.744, 0, .245, .595) +
  draw_plot_label(c("a)", "b)", "c)", "d)", "e)", "f)", "g)", "h)"),
                  c(0.03, 0.258, 0.51, 0.75, 0.03, 0.258, 0.51, 0.75),
                  c(0.98, 0.98, 0.98, 0.98, 0.60, 0.60, 0.60, 0.60),
                  size = 120)

setwd("D:/R projects/Park Grass")
ggsave('results analysing prior/Main_plot_202311/Fig.4.svg',
       plot = Fig.4, 
       width = 250, height = 160, dpi = 600, units = 'cm',
       limitsize = F)

