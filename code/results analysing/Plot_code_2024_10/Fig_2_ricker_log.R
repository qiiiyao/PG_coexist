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

# Excluding FYM treatment
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% filter(!is.na(dim))

#### Community level #####
### r #######
##### r for normal treatment #####
source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')
library(lme4)
library(lmerTest)
library(ggeffects)
library(MuMIn)
library(ggplot2)

inter_all_merge_sp_clear_s = inter_all_merge_sp_clear %>%
  group_by(N_type, N_amount, dim, P,
           K, NaMg, pH,
           fg_i,
           plot, subplot, sp_bio_i) %>%
  summarise_at(vars('r_i'),
               mean, na.rm = T)

inter_all_merge_sp_clear_s$NH4 = 'all'
inter_all_merge_sp_clear_s[(inter_all_merge_sp_clear_s$N_type == 'NH4'|
                              inter_all_merge_sp_clear_s$dim == 0) &
                             inter_all_merge_sp_clear_s$subplot == 'd', ]$NH4 = 'NH4'
inter_all_merge_sp_clear_s_NH4 = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$NH4 == 'NH4',]
inter_all_merge_sp_clear_s$NH4 = as.factor(inter_all_merge_sp_clear_s$NH4)

inter_all_merge_sp_clear_s$sqrt.r_i = sqrt(inter_all_merge_sp_clear_s$r_i)
inter_all_merge_sp_clear_s$fg_i = factor(inter_all_merge_sp_clear_s$fg_i, levels = c('Grass',
                                                                                     'Forb',
                                                                                     'Legume'))
N_amount_resd = residuals(lm(N_amount~N_type, data = inter_all_merge_sp_clear_s))
inter_all_merge_sp_clear_s$P = as.factor(inter_all_merge_sp_clear_s$P)

## modelling
mod_r_i_single_lme_reml = lmer(r_i ~ N_amount_resd+N_type + P + pH
                               + (1|sp_bio_i),
                               data = inter_all_merge_sp_clear_s, REML = T)
lrt_test = drop1_me(mod_r_i_single_lme_reml, test = 'Chisq')

mod_r_i_single_lme_reml_NH4_pH = lmer(r_i ~ pH
                                      + (1|sp_bio_i),
                                      data = inter_all_merge_sp_clear_s_NH4, REML = T)
drop1_me(mod_r_i_single_lme_reml_NH4_pH, test = 'Chisq')

### Fertilize * functional group
mrg.forfg_reml = lmer(r_i ~ N_amount_resd + N_type + P + pH + fg_i+
                        N_amount_resd:fg_i+
                        N_type:fg_i + P:fg_i + pH:fg_i
                      +(1|sp_bio_i),
                      data = inter_all_merge_sp_clear_s,
                      REML = T)

summary(mrg.forfg_reml)
drop1_me(mrg.forfg_reml, test = 'Chisq')

#### Get the model predictive value
mod_r_i_single_lme_N_type_pre = ggpredict(mod_r_i_single_lme_reml,
                                          type = 'fixed', terms = 'N_type')
v = c(0,48,96,148)
mod_r_i_single_lme_N_amount_pre = ggpredict(mod_r_i_single_lme_reml,
                                            type = 'fixed', terms = 'N_amount_resd[v]')
mod_r_i_single_lme_N_type_pre = ggpredict(mod_r_i_single_lme_reml,
                                          type = 'fixed', terms = 'N_type')

v = seq(min(inter_all_merge_sp_clear_s$pH), max(inter_all_merge_sp_clear_s$pH),
        length.out = 10)
mod_r_i_single_lme_pH_pre = ggpredict(mod_r_i_single_lme_reml,
                                      type = 'fixed', terms = 'pH[v]')
mod_r_i_single_lme_pH_pre$part = 'all'

v = seq(min(inter_all_merge_sp_clear_s_NH4$pH), max(inter_all_merge_sp_clear_s_NH4$pH),
        length.out = 10)
mod_r_i_single_lme_reml_NH4_pH_pre = ggpredict(mod_r_i_single_lme_reml_NH4_pH,
                                               type = 'fixed', terms = 'pH[v]')
mod_r_i_single_lme_reml_NH4_pH_pre$part = 'NH4'

mod_r_i_single_lme_reml_pH_all_pre = rbind(mod_r_i_single_lme_reml_NH4_pH_pre,
                                           mod_r_i_single_lme_pH_pre)

mod_r_i_single_lme_P_pre = ggpredict(mod_r_i_single_lme_reml,
                                     type = 'fixed', terms = 'P')
library(ggplot2)
mod_r_i_single_lme_P_pre$x = as.factor(mod_r_i_single_lme_P_pre$x)

v = seq(min(inter_all_merge_sp_clear_s$pH), max(inter_all_merge_sp_clear_s$pH),
        length.out = 10)
pre_mod_fg_pH = as.data.frame(ggpredict(mrg.forfg_reml,
                                        terms=c("fg_i", "pH[v]"),
                                        type = 'fixed'))
colnames(pre_mod_fg_pH)[6] = 'pH'
colnames(pre_mod_fg_pH)[1] = 'fg'
pre_mod_fg_pH$pH = as.numeric(as.character(pre_mod_fg_pH$pH))

##### Draw single factor plot

### Do not split N_type
(r.N_type = ggplot()+
    geom_jitter(data = inter_all_merge_sp_clear_s, mapping = aes(x = N_type,
                                                                 y = r_i,
                                                                 color = N_type),
                width = 0.3,shape = 21, stroke = 4, size = 15,
                alpha = 0.15)+
    geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = N_type,
                                                                 y = r_i,
                                                                 color = N_type),
                width = 1,alpha = 0
                ,size = 3
                )+
    geom_errorbar(data = mod_r_i_single_lme_N_type_pre,
                  mapping = aes(x = x, ymin = conf.low, ymax = conf.high, color = x)
                  ,width = 0.2, linewidth = 4
                  )+
    scale_color_manual(values = colors_3d_1)+
    #geom_pointrange(data = mod_r_i_single_lme_N_type_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    #ggplot()+
    geom_segment(data = t(as.data.frame(unlist(mod_r_i_single_lme_N_type_pre[c(1,2),])[1:4])),
                 mapping = aes(x = x1, y = predicted1, 
                               xend = x2,
                               yend = predicted2),
                 color = 'black'
                 , linewidth = 4
                 )+
    geom_segment(data = t(as.data.frame(unlist(mod_r_i_single_lme_N_type_pre[c(1,3),])[1:4])),
                 mapping = aes(x = x1, y = predicted1, 
                               xend = x2,
                               yend = predicted2),
                 color = 'black'
                 , linewidth = 4
                 )+
    labs(x = 'N type', y = 'r'
         , fontface = 'bold'
         ) +
    annotate("text", x = 2, y = 5.2,
             label = paste("LRT = 257.91, p", '< 0.001', "***"), size = 18)+
    scale_x_discrete(labels = c("Control",
                                expression("NH"["4"]^"+"),
                                expression("NO"["3"]^"-"))) +
    scale_y_continuous(limits = c(0.5, 5.2), breaks = c(1, 2, 3, 4, 5)) +
    theme_custom())

(r.N_amount = ggplot()+
    geom_jitter(data = inter_all_merge_sp_clear_s,
                mapping = aes(x = N_amount, y = r_i),
                width = 8,shape = 21,stroke = 4,color = "grey50", size = 15,
                alpha = 0.15)+
    geom_line(data = mod_r_i_single_lme_N_amount_pre,
              mapping = aes(x = x, y = predicted),size = 4,color = 'black')+
    geom_ribbon(data = mod_r_i_single_lme_N_amount_pre,
                aes(x = x, ymin = conf.low, ymax = conf.high),
                fill = 'darkgrey', alpha = 0.5) + # CI ribbon 
    annotate("text", x = 75, y = 5.2, label = paste("LRT = 45.93, p",
                                                    '< 0.001', "***"), size = 18)+
    labs(x = 'N amount (kg/ha/year)', y = '')+
    scale_y_continuous(limits = c(0.5, 5.2), breaks = c(1, 2, 3, 4, 5)) +
    theme_custom())

(r.P = ggplot()+
    geom_jitter(data = inter_all_merge_sp_clear_s, mapping = aes(x = P, y = r_i,
                                                                 color = P),
                width = 0.35,shape = 21,stroke = 4, size = 15, alpha = 0.15)+
    geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = P, y = r_i,
                                                                 color = P),
                width = 0.85,alpha = 0,size = 3)+
    
    geom_errorbar(data = mod_r_i_single_lme_P_pre,
                  mapping = aes(x = x, ymin = conf.low, ymax = conf.high, color = x),
                  width = 0.15, linewidth = 4)+
    scale_color_manual(values = colors_2d)+
    #geom_pointrange(data = mod_r_i_single_lme_P_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    geom_segment(data = t(as.data.frame(unlist(mod_r_i_single_lme_P_pre)[1:4])),
                 mapping = aes(x = x1, y = predicted1, 
                               xend = x2,
                               yend = predicted2),
                 color = 'black', linewidth = 4)+
    
    annotate("text", x = 1.5, y = 5.2, label = paste("LRT = 5.66, p",
                                                     '= 0.017', "*"), size = 18)+
    labs(x = 'P', y = NULL) +
    scale_x_discrete(labels = c("Control",
                                "P")) +
    scale_y_continuous(limits = c(0.5, 5.2), breaks = c(1, 2, 3, 4, 5)) +
    theme_custom())

(r.pH = ggplot()+
    geom_point(inter_all_merge_sp_clear_s, mapping = aes(x = pH, y = r_i,
                                                         color = NH4),
               shape = 21,stroke = 4, size = 15, alpha = 0.15)+
    geom_line(data = mod_r_i_single_lme_reml_pH_all_pre,
              mapping = aes(x = x, y = predicted, color = part),size = 4)+
    geom_ribbon(data = mod_r_i_single_lme_reml_pH_all_pre,
                aes(x = x, ymin = conf.low, ymax = conf.high, color = part, fill = part),
                alpha = 0.3) + # CI ribbon 
    annotate("text", x = 5, y = 4.5, label = paste("LRT = 197.55, p",
                                                   '< 0.001', "***"),
             color = colors_3d_1[1],size = 18)+
    annotate("text", x = 5, y = 4.2, label = paste("LRT = 9.62, p",
                                                   '= 0.002', "**"),
             color = colors_3d_1[2],size = 18)+
    labs(x = 'Soil pH', y = 'r')+
    scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
    scale_x_reverse() +
    scale_fill_manual(values = colors_3d_1[1:2],
                      labels = c('All data',
                                 expression("NH"["4"]^"+"~' + Nill')))+
    scale_color_manual(values = colors_3d_1[1:2],  
                       labels = c('All data',
                                  expression("NH"["4"]^"+"~' + Nill')))+
    guides(colour = guide_legend(title='  ',
                                 override.aes = list(size = 0.5),
                                 title.theme = element_text(size = 70,
                                                            face = 'bold')),
           fill = guide_legend(title='  ',
                               override.aes = list(size = 0.5))) +
    theme_custom()+ 
    theme(legend.position = c(0.8, 0.7),
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))

(r.fg.pH = ggplot() +
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = inter_all_merge_sp_clear_s, aes(x = pH,
                                                      y = r_i, 
                                                      color = fg_i),
               size = 15,  alpha = 0.15, stroke = 4, shape = 21)+
    geom_ribbon(data = pre_mod_fg_pH, aes(x = pH,
                                          y = predicted,
                                          ymin = conf.low,
                                          ymax = conf.high, 
                                          color = fg, fill = fg),
                alpha = 0.3) +
    geom_line(data = pre_mod_fg_pH, 
              aes(x = pH,
                  y = predicted,
                  color = fg), size = 4)+
    scale_x_reverse() +
    scale_y_continuous(limits = c(0.5, 5.8), breaks = c(1, 2, 3, 4, 5)) +
    scale_color_manual(values = colors_3d_2)+
    scale_fill_manual(values = colors_3d_2)+
    labs(x = 'Soil pH', y = NULL)+
    annotate("text", x = 5, y = 5.8, label = paste("LRT = 10.34, p",
                                                   '= 0.006', "**"),
             size = 18)+
    guides(colour = guide_legend(title='Functional group',
                                 override.aes = list(size = 0.5),
                                 title.theme = element_text(size = 70,
                                                            face = 'bold')),
           fill = guide_legend(title='Functional group',
                               override.aes = list(size = 0.5))) +
    theme_custom() + 
    theme(legend.position = c(0.8, 0.8)))


##### r for transient treatment #####
load("model_comparison/species_level/code/merge_inter_intra/inter_all_recent_trans_clear_l.rdata")
inter_all_trans_clear = inter_all_recent_trans_clear_l$ricker_log
source('results analysing prior/plot_function.R')
library(lme4)
library(lmerTest)
library(MuMIn)

inter_all_trans_clear_s = inter_all_trans_clear %>%
  group_by(transient, N_type, P, K, NaMg, pH,fg_i,
           plot, sp_bio_i) %>%
  summarise_at(vars('r_i'),mean, na.rm = T)

inter_all_trans_clear_s$transient = as.factor(inter_all_trans_clear_s$transient)
inter_all_trans_clear_s$sqrt.r_i = sqrt(inter_all_trans_clear_s$r_i)
inter_all_trans_clear_s$fg_i = as.factor(inter_all_trans_clear_s$fg_i)
#inter_all_trans_clear_s$rank_status_i = as.factor(inter_all_trans_clear_s$rank_status_i)
#plot(inter_all_trans_clear_s$r_i)

mod_r.fg_lme_reml = lmer(r_i ~ transient + N_type + pH + fg_i +
                           transient:N_type + transient:fg_i + 
                           transient:pH + (1|sp_bio_i),
                         data = inter_all_trans_clear_s, REML = T)
drop1_me(mod_r.fg_lme_reml, test = 'Chisq')
summary(mod_r.fg_lme_reml)

#### Predict ####
pre_r_N_trans = as.data.frame(ggpredict(mod_r.fg_lme_reml,
                                        terms=c("N_type",
                                                "transient"),
                                        type = 'fixed'))
colnames(pre_r_N_trans)[c(1,6)] = c('N_type','transient')

pre_r_fg_trans = as.data.frame(ggpredict(mod_r.fg_lme_reml,
                                         terms=c("fg_i",
                                                 "transient"),
                                         type = 'fixed'))
colnames(pre_r_fg_trans)[c(1,6)] = c('fg','transient')

#### N type * transient ####
inter_all_trans_clear_s_N_type1 = inter_all_trans_clear_s %>% 
  filter(N_type %in% c('NH4'))
inter_all_trans_clear_s_N_type2 = inter_all_trans_clear_s %>% 
  filter(N_type %in% c('NO3'))
inter_all_trans_clear_s_N_type1$transient = as.factor(inter_all_trans_clear_s_N_type1$transient)
inter_all_trans_clear_s_N_type2$transient = as.factor(inter_all_trans_clear_s_N_type2$transient)

(r.N_type_1 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_N_type1,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.35,shape = 21,stroke = 4, size = 15,
                alpha = 0.25)+
    geom_violin(data = inter_all_trans_clear_s_N_type1,
                mapping = aes(x = transient, y = r_i,
                              color = transient),
                width = 0.8,alpha = 0,size = 3)+
    #geom_point(data = pre_r_N_trans[c(1,2),],mapping = aes(x = transient, y = predicted),size=10,  shape = 21,color = '#999999', fill= '#999999')+
    geom_errorbar(data = pre_r_N_trans[c(1,2),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high,
                                color = transient),
                  width = 0.2, linewidth = 4)+
    #geom_pointrange(data = pre_r_N_trans[c(1,2),], mapping = aes(x = transient, y = predicted,ymin = conf.low,ymax = conf.high), fatten = 50, linewidth = 10, color = 'red')+
    geom_segment(data = t(as.data.frame(unlist(pre_r_N_trans[c(1,2),])[c(3:4, 11:12)])),
                 mapping = aes(x = transient1, y = predicted1, 
                               xend = transient2,
                               yend = predicted2),
                 color = 'black', linewidth = 4)+
    scale_color_manual(values = c(colors_3d_1[2], colors_2d[1]))+
    annotate("text", x = 1.5, y = 4.5,
             label = paste("LRT = 4.19, p",
                           '= 0.041', "*"), size = 18)+
    labs(x = NULL, y = 'r'
         #,fontface = 'bold'
         ) +
    scale_x_discrete(labels = c(expression("NH"["4"]^"+"),
                                'Withheld'))+
    #                            expression(paste("NH"["4"]^"+", ' Withheld')))) +
    scale_y_continuous(limits = c(0, 4.8), breaks = c(1, 2, 3, 4)) +
    theme_custom())

(r.N_type_2 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_N_type2,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.35, shape = 21, stroke = 4, size = 15,
                alpha = 0.25)+
    geom_violin(data = inter_all_trans_clear_s_N_type2,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.85,alpha = 0,size = 3)+
    #geom_point(data = pre_r_N_trans[c(3,4),],mapping = aes(x = transient, y = predicted), size=10, color = '#999999', fill= '#999999', shape = 21)+
    geom_errorbar(data = pre_r_N_trans[c(3,4),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high,
                                color = transient),
                  width = 0.2, linewidth = 4)+
    #geom_pointrange(data = pre_r_N_trans[c(3,4),], mapping = aes(x = transient, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50, linewidth = 10, color = 'red')+
    scale_color_manual(values = c(colors_3d_1[3], colors_2d[1]))+
    labs(x = NULL, y = NULL) +
    geom_segment(data = t(as.data.frame(unlist(pre_r_N_trans[c(3,4),])[c(3:4, 11:12)])),
                 mapping = aes(x = transient1, y = predicted1, 
                               xend = transient2,
                               yend = predicted2),
                 color = 'black', linewidth = 4)+
   # annotate("text", x = 1.5, y = 4.5,
       #      label = paste("t value = 3.38, p", '< 0.001', "***"), size = 18)+
    scale_x_discrete(labels = c(expression("NO"["3"]^"-"),
                                'Withheld'))+
   #                             expression(paste("NO"["3"]^"-", ' Withheld')))) +
    scale_y_continuous(limits = c(0, 4.8), breaks = c(1, 2, 3, 4)) +
    theme_custom())

# merge N type 1,2 plots
r.N_type.trans = ggarrange(r.N_type_1, r.N_type_2, widths=c(0.5,0.5))
r.N_type.trans


#### Functional Group * transient ####
inter_all_trans_clear_s_fg1 = inter_all_trans_clear_s %>% 
  filter(fg_i %in% c('Grass'))
inter_all_trans_clear_s_fg2 = inter_all_trans_clear_s %>% 
  filter(fg_i %in% c('Forb'))
inter_all_trans_clear_s_fg3 = inter_all_trans_clear_s %>% 
  filter(fg_i %in% c('Legume'))

(r.fg_1 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_fg1,
                mapping = aes(x = transient, y = r_i,
                              color = transient),
                width = 0.35, shape = 21, stroke = 4, size = 15,
                alpha = 0.25)+
    geom_violin(data = inter_all_trans_clear_s_fg1,
                mapping = aes(x = transient, y = r_i,
                              color = transient),
                width = 0.85,alpha = 0,size = 3)+
    #geom_point(data = pre_r_fg_trans[c(3,4),],mapping = aes(x = transient, y = predicted), size=10, shape = 21,color = '#999999', fill= '#999999')+
    geom_errorbar(data = pre_r_fg_trans[c(3,4),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high,
                                color = transient),
                  width = 0.2, linewidth = 4)+
    geom_segment(data = t(as.data.frame(unlist(pre_r_fg_trans[c(3,4),])[c(3,4,11,12)])),
                 mapping = aes(x = transient1, y = predicted1, 
                               xend = transient2, yend = predicted2),
                 color = 'black', linewidth = 4)+
    scale_color_manual(values = c(colors_3d_2[1], colors_2d[1]))+
    #annotate("text", x = 1.5, y = 4,
    #      label = paste("p", '< 0.001', "***"), size = 25)+
    labs(x = NULL, y = NULL) +
    scale_x_discrete(labels = c('N',
                                'Withheld')) +
    scale_y_continuous(limits = c(0, 4.8), breaks = c(1, 2, 3, 4)) +
    annotate("text", x = 1.5, y = 4.8,
             label = paste("Grass"), size = 18)+
    theme_custom())

(r.fg_2 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_fg2,
                mapping = aes(x = transient, y = r_i,
                              color = transient),
                width = 0.35, shape = 21, stroke = 4, size = 15,
                alpha = 0.25)+
    geom_violin(data = inter_all_trans_clear_s_fg2,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.85,alpha = 0,size = 3)+
    #geom_point(data = pre_r_fg_trans[c(1,2),],mapping = aes(x = transient, y = predicted), size=10, shape = 21,color = '#999999', fill= '#999999')+
    geom_errorbar(data = pre_r_fg_trans[c(1,2),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high,
                                color = transient),
                  width = 0.2, linewidth = 4)+
    scale_color_manual(values = c(colors_3d_2[2], colors_2d[1]))+
    labs(x = NULL, y = NULL) +
    geom_segment(data = t(as.data.frame(unlist(pre_r_fg_trans[c(1,2),])[c(3,4,11,12)])),
                 mapping = aes(x = transient1, y = predicted1, 
                               xend = transient2, yend = predicted2),
                 color = 'black', linewidth = 4)+
    annotate("text", x = 1.5, y = 4.8,
             label = paste("Forb"), size = 18)+
    annotate("text", x = 1.6, y = 4.5,
             label = paste("LRT = 7.77, p",
                           '= 0.021', "*"), size = 18)+
    scale_x_discrete(labels = c('N',
                                'Withheld')) +
    scale_y_continuous(limits = c(0, 4.8), breaks = c(1, 2, 3, 4)) +
    
    theme_custom())

(r.fg_3 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_fg3,
                mapping = aes(x = transient, y = r_i,
                              color = transient),
                width = 0.35, shape = 21, stroke = 4, size = 15,
                alpha = 0.25)+
    geom_violin(data = inter_all_trans_clear_s_fg3,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.85,alpha = 0,size = 3)+
    #geom_point(data = pre_r_fg_trans[c(5,6),],mapping = aes(x = transient, y = predicted), size=10, shape = 21,color = '#999999', fill= '#999999')+
    geom_errorbar(data = pre_r_fg_trans[c(5,6),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high,
                                color = transient),
                  width = 0.2, linewidth = 4)+
    scale_color_manual(values = c(colors_3d_2[3], colors_2d[1]))+
    labs(x = NULL, y = NULL) +
    geom_segment(data = t(as.data.frame(unlist(pre_r_fg_trans[c(5,6),])[c(3,4,11,12)])),
                 mapping = aes(x = transient1, y = predicted1, 
                               xend = transient2, yend = predicted2),
                 color = 'black', linewidth = 4)+
    #annotate("text", x = 1.5, y = 4.5,
    #        label = paste("p", '< 0.001', "***"), size = 25)+
    scale_x_discrete(labels = c('N',
                                'Withheld')) +
    scale_y_continuous(limits = c(0, 4.8), breaks = c(1, 2, 3, 4)) +
    annotate("text", x = 1.5, y = 4.8,
             label = paste("Legume"), size = 18)+
    theme_custom())


# merge fg 1, 2, 3 plots
r.fg.trans = ggarrange(r.fg_1, r.fg_2, r.fg_3, widths=c(0.33, 0.33, 0.33), nrow = 1, ncol = 3)
r.fg.trans 


#### Merge plots ####
library(cowplot)
Fig.2 = ggdraw() +
  draw_plot(r.N_type, 0, .66, .33, .32) +
  draw_plot(r.N_amount, .33, .67, .33, .31) +
  draw_plot(r.P, .67, .67, .33, .31) +
  draw_plot(r.N_type.trans, 0, .335, .46, .315) +
  draw_plot(r.fg.trans, .5, .34, .49, .310) +
  draw_plot(r.pH, 0, 0, .48, .33) +
  draw_plot(r.fg.pH, .51, 0, .49, .33) +
  draw_plot_label(c("a)", "b)", "c)", "d)", "e)", "f)", "g)"),
                  c(0, 0.34, 0.66, 0, 0.49, 0, 0.49),
                  c(0.98, 0.98, 0.98, 0.65, 0.65, 0.33, 0.33),
                  size = 60)

ggsave('results analysing prior/Main_plot_202410/Fig.2_ricker_log.svg',
       plot = Fig.2, 
       width = 120, height = 160, dpi = 600, units = 'cm',
       limitsize = F)

