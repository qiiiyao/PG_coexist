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

colors_2d = c('#5279B0',"#DE8250")
colors_3d_1 = c('#5279B0',"#DE8250", "#C5B87A")
colors_3d_2 = c("#5279B0","#DE8250", "#C5B87A")

load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_l.rdata")

## Analyzing the data derived from best and reasonable model: ricker_log
inter_all_merge_sp_clear = inter_all_merge_sp_clear_l$ricker_log
inter_all_merge_justclear = inter_all_merge_justclear_l$ricker_log

dd = inter_all_merge_sp_clear %>% filter(tplot %in% c('9_2', '14_2'))

rm(inter_all_merge_justclear_l)
rm(inter_all_merge_sp_clear_l)

#### Selecting FYM treatment ####
inter_all_fym_sp_clear = inter_all_merge_sp_clear %>%
  filter(tplot %in% c('19_1','19_2', '19_3','13_2','13')| treat == 'Nil')

unique(inter_all_fym_sp_clear$plot)
unique(inter_all_fym_sp_clear$treat)
inter_all_fym_sp_clear$FYM = 1
inter_all_fym_sp_clear[inter_all_fym_sp_clear$treat == 'Nil',]$FYM = 0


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
## Only N_type and Soil pH have significant interactive effects with fg on r.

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
mod_r_i_single_lme_P_pre$x = as.factor(mod_r_i_single_lme_P_pre$x)

v = seq(min(inter_all_merge_sp_clear_s$pH), max(inter_all_merge_sp_clear_s$pH),
        length.out = 10)
pre_mod_fg_pH = as.data.frame(ggpredict(mrg.forfg_reml,
                                        terms=c("fg_i", "pH[v]"),
                                        type = 'fixed'))
colnames(pre_mod_fg_pH)[6] = 'pH'
colnames(pre_mod_fg_pH)[1] = 'fg'
pre_mod_fg_pH$pH = as.numeric(as.character(pre_mod_fg_pH$pH))


v = seq(min(inter_all_merge_sp_clear_s$N_amount), max(inter_all_merge_sp_clear_s$N_amount),
        length.out = 10)
pre_mod_fg_N_amount = as.data.frame(ggpredict(mrg.forfg_reml,
                                        terms=c("fg_i", "N_amount_resd[v]"),
                                        type = 'fixed'))
colnames(pre_mod_fg_N_amount)[6] = 'N_amount'
colnames(pre_mod_fg_N_amount)[1] = 'fg'
pre_mod_fg_N_amount$N_amount = as.numeric(as.character(pre_mod_fg_N_amount$N_amount))



pre_mod_fg_N_type = as.data.frame(ggpredict(mrg.forfg_reml,
                                            terms=c("fg_i", "N_type"),
                                            type = 'fixed'))
colnames(pre_mod_fg_N_type)[6] = 'N_type'
colnames(pre_mod_fg_N_type)[1] = 'fg'

pre_mod_fg_P = as.data.frame(ggpredict(mrg.forfg_reml,
                                            terms=c("fg_i", "P"),
                                            type = 'fixed'))
colnames(pre_mod_fg_P)[6] = 'P'
colnames(pre_mod_fg_P)[1] = 'fg'


### For FYM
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
mod_r_i_FYM_single_lme_reml = lmer(r_i ~ FYM + pH
                                   + (1|sp_bio_i),
                                   data = inter_all_fym_sp_clear_s, REML = T)
drop1_me(mod_r_i_FYM_single_lme_reml, test = 'Chisq')
summary(mod_r_i_FYM_single_lme_reml)

### FYM * functional group
mrg.forfg_FYM_reml = lmer(r_i ~ FYM + pH + fg_i+
                            FYM:fg_i+
                            pH:fg_i
                          +(1|sp_bio_i),
                          data = inter_all_fym_sp_clear_s,
                          REML = T)

summary(mrg.forfg_FYM_reml)
drop1_me(mrg.forfg_FYM_reml, test = 'Chisq')

#### Get the model predictive value
mod_r_i_single_lme_FYM_pre = ggpredict(mod_r_i_FYM_single_lme_reml,
                                       type = 'fixed', terms = 'FYM')
mod_r_i_single_lme_FYM_pre$x = as.factor(mod_r_i_single_lme_FYM_pre$x)

#### Get the model predictive value
pre_mod_fg_FYM = ggpredict(mrg.forfg_FYM_reml,
                         type = 'fixed', terms = c('fg_i','FYM'))
colnames(pre_mod_fg_FYM)[6] = 'FYM'
colnames(pre_mod_fg_FYM)[1] = 'fg'
pre_mod_fg_FYM$FYM = as.factor(pre_mod_fg_FYM$FYM)


##### Draw single factor plot
### Do not split N_type
(r.N_type = ggplot()+
    geom_jitter(data = inter_all_merge_sp_clear_s, mapping = aes(x = N_type,
                                                                 y = r_i,
                                                                 color = N_type),
                width = 0.3,shape = 21,
                alpha = 0.15)+
    geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = N_type,
                                                                 y = r_i,
                                                                 color = N_type),
                width = 1,alpha = 0, linewidth = 2
    )+
    #geom_errorbar(data = mod_r_i_single_lme_N_type_pre,
    #      mapping = aes(x = x, ymin = conf.low, ymax = conf.high, color = x)
    #     ,width = 0.12, linewidth = 2
    #    )+
    scale_color_manual(values = colors_3d_1)+
    geom_pointrange(data = mod_r_i_single_lme_N_type_pre,
                    mapping = aes(x = x,
                                  y = predicted,
                                  ymin = conf.low,
                                  ymax = conf.high, color = x),
                    #,fatten = 50,
                    linewidth = 1
    )+
    #ggplot()+
    geom_segment(data = t(as.data.frame(unlist(mod_r_i_single_lme_N_type_pre[c(1,2),])[1:4])),
                 mapping = aes(x = x1, y = predicted1, 
                               xend = x2,
                               yend = predicted2),
                 color = 'black',
                 linewidth = 2
    )+
    geom_segment(data = t(as.data.frame(unlist(mod_r_i_single_lme_N_type_pre[c(1,3),])[1:4])),
                 mapping = aes(x = x1, y = predicted1, 
                               xend = x2,
                               yend = predicted2),
                 color = 'black',
                 linewidth = 2
    )+
    labs(x = 'N type', y = 'r'
         , fontface = 'bold'
    ) +
    annotate("text", x = 2, y = 5.2,
             label = paste("LRT = 257.91, p", '< 0.001', "***"))+
    scale_x_discrete(labels = c("Control",
                                expression("NH"["4"]^"+"),
                                expression("NO"["3"]^"-"))) +
    scale_y_continuous(limits = c(0.5, 5.2), breaks = c(1, 2, 3, 4, 5)) +
    theme_regular()+
    theme(axis.title.y = element_text(face = "italic")))

(r.N_amount = ggplot()+
    geom_jitter(data = inter_all_merge_sp_clear_s,
                mapping = aes(x = N_amount, y = r_i),
                width = 8,
                shape = 21,
                #stroke = 4,
                color = "grey50",
                #, size = 15,
                alpha = 0.8)+
    geom_ribbon(data = mod_r_i_single_lme_N_amount_pre,
                aes(x = x, ymin = conf.low, ymax = conf.high),
                fill = 'darkgrey', alpha = 0.5) + # CI ribbon 
    geom_line(data = mod_r_i_single_lme_N_amount_pre,
              mapping = aes(x = x, y = predicted),
              linewidth = 2,
              color = 'black')+
    annotate("text", x = 75, y = 5.2, label = paste("LRT = 45.93, p",
                                                    '< 0.001', "***")
             #, size = 18
    )+
    labs(x = 'N amount (kg/ha/year)', y = 'r')+
    scale_y_continuous(limits = c(0.5, 5.2), breaks = c(1, 2, 3, 4, 5)) +
    theme_regular())

(r.P = ggplot()+
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = inter_all_merge_sp_clear_s, mapping = aes(x = P,
                                                                y = r_i,
                                                                shape = P),
               #width = 0.3,
               position = position_jitterdodge(dodge.width = 0.9,
                                               jitter.width = 0.9),
               color = 'grey50',
               #stroke = 4, size = 10,
               alpha = 0.8)+
    geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = P, y = r_i,
                                                                 color = P),
                width = 0.85,alpha = 0
                ,linewidth = 1
    )+
    
    geom_errorbar(data = mod_r_i_single_lme_P_pre,
                  mapping = aes(x = x, ymin = conf.low, ymax = conf.high, color = x),
                  width = 0.12
                  ,linewidth = 1
    )+
    scale_color_manual(values = colors_2d)+
    scale_shape_manual(values = rep(21,2))+
    geom_segment(data = t(as.data.frame(unlist(mod_r_i_single_lme_P_pre)[1:4])),
                 mapping = aes(x = x1, y = predicted1, 
                               xend = x2,
                               yend = predicted2),
                 color = 'black'
                 , linewidth = 1
    )+
    
    annotate("text", x = 1.5, y = 5.2, label = paste("LRT = 5.66, p",
                                                     '= 0.017', "*")
             #, size = 18
    )+
    labs(x = 'P', y = ' ') +
    scale_x_discrete(labels = c("Control",
                                "P")) +
    scale_y_continuous(limits = c(0.5, 5.2), breaks = c(1, 2, 3, 4, 5)) +
    theme_regular())

(r.FYM = ggplot()+
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = inter_all_fym_sp_clear_s, mapping = aes(x = FYM,
                                                              y = r_i,
                                                              shape = FYM),
               #width = 0.3,
               position = position_jitterdodge(dodge.width = 0.9,
                                               jitter.width = 0.9),
               color = 'grey50',
               #stroke = 4, size = 10,
               alpha = 0.8)+
    geom_violin(data = inter_all_fym_sp_clear_s, mapping = aes(x = FYM, y = r_i,
                                                               color = FYM),
                width = 0.85,alpha = 0
                ,linewidth = 1
    )+
    geom_errorbar(data = mod_r_i_single_lme_FYM_pre,
                  mapping = aes(x = x, ymin = conf.low, ymax = conf.high, color = x),
                  width = 0.12
                  ,linewidth = 1
    )+
    scale_color_manual(values = colors_2d)+
    scale_shape_manual(values = rep(21,2))+
    #geom_pointrange(data = mod_r_i_single_lme_P_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    geom_segment(data = t(as.data.frame(unlist(mod_r_i_single_lme_FYM_pre)[1:4])),
                 mapping = aes(x = x1, y = predicted1, 
                               xend = x2,
                               yend = predicted2),
                 color = 'black'
                 , linewidth = 1
    )+
    annotate("text", x = 1.5, y = 5.2, label = "ns")+
    labs(x = 'FYM', y = ' ') +
    scale_x_discrete(labels = c("Control",
                                "FYM")) +
    scale_y_continuous(limits = c(0.5, 5.2), breaks = c(1, 2, 3, 4, 5)) +
    theme_regular())

(r.pH = ggplot()+
    geom_point(inter_all_merge_sp_clear_s, mapping = aes(x = pH, y = r_i,
                                                         color = NH4),
               shape = 21,
               #stroke = 4, size = 15, 
               alpha = 0.8)+
    geom_line(data = mod_r_i_single_lme_reml_pH_all_pre,
              mapping = aes(x = x, y = predicted, color = part)
              ,linewidth = 2
    )+
    geom_ribbon(data = mod_r_i_single_lme_reml_pH_all_pre,
                aes(x = x, ymin = conf.low, ymax = conf.high, color = part, fill = part),
                alpha = 0.3) + # CI ribbon 
    annotate("text", x = 5, y = 4.5, label = paste("LRT = 197.55, p",
                                                   '< 0.001', "***"),
             color = colors_3d_1[1]
             #,size = 18
    )+
    annotate("text", x = 5, y = 4.2, label = paste("LRT = 9.62, p",
                                                   '= 0.002', "**"),
             color = colors_3d_1[3]
             #,size = 18
    )+
    labs(x = 'Soil pH', y = 'r')+
    scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
    scale_x_reverse() +
    scale_fill_manual(values = colors_3d_1[c(1,3)],
                      labels = c('All data',
                                 expression("NH"["4"]^"+"~' + Nill')))+
    scale_color_manual(values = colors_3d_1[c(1,3)],  
                       labels = c('All data',
                                  expression("NH"["4"]^"+"~' + Nill')))+
    guides(colour = guide_legend(title='  ',
                                 override.aes = list(size = 0.5),
                                 title.theme = element_text(size = 70,
                                                            face = 'bold')),
           fill = guide_legend(title='  ',
                               override.aes = list(size = 0.5))) +
    theme_regular()+ 
    theme(legend.position = c(0.8, 0.7),
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))

# Draw interactive plots

(r.fg.N_type = ggplot() +
    geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = fg_i,
                                                                 y = r_i,
                                                                 fill = N_type),
                position = position_dodge(width = 0.7),
                width = 1, alpha = 1
                ,linewidth = 0.5
    )+
    geom_boxplot(data = inter_all_merge_sp_clear_s,
                 mapping = aes(x = fg_i,
                               y = r_i,
                               fill = N_type),
                 position = position_dodge(width = 0.7),
                 width = 0.4, alpha = 1
                 ,linewidth = 0.5) +
    geom_point(data = inter_all_merge_sp_clear_s, mapping = aes(x = fg_i,
                                                                y = r_i,
                                                                color = N_type),
               #width = 0.3,
               position = position_jitterdodge(dodge.width = 0.7,
                                               jitter.width = 0.2),
               shape = 21,
               #stroke = 4, size = 10,
               alpha = 0.1)+
    scale_color_manual(values = c('black', 'black', 'black'),
                       labels=c('Control',
                                expression("NH"["4"]^"+"),
                                expression("NO"["3"]^"-")))+
    geom_point(data = pre_mod_fg_N_type,
                  mapping = aes(x = fg,
                                y = predicted,
                                shape = N_type)
                  ,width = 0.3, linewidth = 1.5,
                  color = 'red', size = 2,
                  position = position_dodge(width = 0.7)
    )+
    scale_fill_manual(values = colors_3d_2,
                      labels=c('Control',
                               expression("NH"["4"]^"+"),
                               expression("NO"["3"]^"-")))+
    scale_shape_manual(values = rep(17,17,17),
                       labels=c('Control',
                                expression("NH"["4"]^"+"),
                                expression("NO"["3"]^"-")))+
    labs(x = 'Functional group', y = 'Intrinsic growth rate (r)')+
    annotate("text", x = 2, y = 5.8, label = paste("LRT = 10.37, p",
                                                   '= 0.035', "*")
             #,size = 18
    )+
    guides(colour = guide_legend(title=' ',
                                 override.aes = list(size = 2)),
           fill = guide_legend(title=' ',
                               override.aes = list(size = 2)),
           shape = guide_legend(title=' ',
                                override.aes = list(size = 2))) +
    theme_regular() + 
    theme(legend.position = 'top',
          legend.key.spacing.x = unit(1, 'cm')
          #,axis.title.y = element_text(face = "italic")
    ))


(r.fg.N_amount = ggplot() +
    geom_line(data = pre_mod_fg_N_amount, 
              aes(x = N_amount,
                  y = predicted,
                  color = fg)
              , size = 2
    )+
    #scale_x_reverse() +
    scale_y_continuous(limits = c(2, 4.2), breaks = c(2, 3, 4)) +
    scale_color_manual(values = colors_3d_2)+
    #scale_fill_manual(values = rep('grey50', 3))+
    labs(x = 'N amount (kg/ha/year)', y = '  ')+
    annotate("text", x = sum(range(pre_mod_fg_N_amount$N_amount))/2,
             y = 4.2,
             label = paste("ns")
             #,size = 18
    )+
    guides(colour = guide_legend(title=' ',
                                 override.aes = list(size = 0.5)),
           fill = guide_legend(title=' ',
                               override.aes = list(size = 0.5))) +
    theme_regular() + 
    theme(legend.position = 'top',
          legend.key.spacing.x = unit(0.4, 'cm')
    ))


(r.fg.P = ggplot() +
    #geom_rug(sides = "b", size = 1) +
    #geom_point(data = inter_all_merge_sp_clear_s, mapping = aes(x = fg_i,
                                     #                        y = r_i,
                                       #                      shape = P),
               #width = 0.3,
               #position = position_jitterdodge(dodge.width = 0.7,
                #                               jitter.width = 0.4),
              # color = 'grey50'
               #stroke = 4, size = 10,
              # ,alpha = 0.8
    #)+
    geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = fg_i,
                                                                 y = r_i,
                                                                 fill = P),
                position = position_dodge(width = 0.7),
                width = 1, alpha = 1
                ,linewidth = 0.5
    )+
    geom_boxplot(data = inter_all_merge_sp_clear_s,
                 mapping = aes(x = fg_i,
                               y = r_i,
                               fill = P),
                 position = position_dodge(width = 0.7),
                 width = 0.4, alpha = 1
                 ,linewidth = 0.5) +
    geom_point(data = inter_all_merge_sp_clear_s, mapping = aes(x = fg_i,
                                                                y = r_i,
                                                                color = P),
               #width = 0.3,
               position = position_jitterdodge(dodge.width = 0.7,
                                               jitter.width = 0.2),
               shape = 21,
               #stroke = 4, size = 10,
               alpha = 0.1)+
    scale_color_manual(values = c('black', 'black'),
                       labels=c('Control',
                                'P'))+
    geom_point(data = pre_mod_fg_P,
               mapping = aes(x = fg,
                             y = predicted,
                             shape = P)
               ,width = 0.4, linewidth = 1.5,
               color = 'red', size = 2,
               position = position_dodge(width = 0.7)
    )+
    scale_fill_manual(values = colors_2d,
                      labels=c('Control',
                               'P'))+
    scale_shape_manual(values = rep(17,17),
                       labels=c('Control',
                                'P'))+
    labs(x = 'Functional group', y = '  ')+
    annotate("text", x = 2, y = 5.2, label = paste("ns")
             #, size = 18
    )+
    guides(colour = guide_legend(title=' ',
                                 override.aes = list(size = 2)),
           fill = guide_legend(title=' ',
                               override.aes = list(size = 2)),
           shape = guide_legend(title=' ',
                                override.aes = list(size = 2))) +
    scale_y_continuous(limits = c(0.5, 5.2), breaks = c(1, 2, 3, 4, 5)) +
    theme_regular() + 
    theme(legend.position = 'top',
          legend.key.spacing.x = unit(1, 'cm')))


(r.fg.FYM = ggplot() +
    geom_violin(data = inter_all_fym_sp_clear_s, mapping = aes(x = fg_i,
                                                                 y = r_i,
                                                                 fill = FYM),
                position = position_dodge(width = 0.7),
                width = 1, alpha = 1
                ,linewidth = 0.5
    )+
    geom_boxplot(data = inter_all_fym_sp_clear_s,
                 mapping = aes(x = fg_i,
                               y = r_i,
                               fill = FYM),
                 position = position_dodge(width = 0.7),
                 width = 0.4, alpha = 1
                 ,linewidth = 0.5) +
    geom_point(data = inter_all_fym_sp_clear_s, mapping = aes(x = fg_i,
                                                                y = r_i,
                                                                color = FYM),
               #width = 0.3,
               position = position_jitterdodge(dodge.width = 0.7,
                                               jitter.width = 0.2),
               shape = 21,
               #stroke = 4, size = 10,
               alpha = 0.15)+
    scale_color_manual(values = c('black', 'black'),
                       labels=c('Control',
                                'FYM'))+
    geom_point(data = pre_mod_fg_FYM,
               mapping = aes(x = fg,
                             y = predicted,
                             shape = FYM)
               ,width = 0.3, linewidth = 1.5,
               color = 'red', size = 2,
               position = position_dodge(width = 0.7)
    )+
    scale_fill_manual(values = colors_2d,
                      labels=c('Control',
                               'FYM'))+
    scale_shape_manual(values = rep(17,17),
                       labels=c('Control',
                                'FYM'))+
    labs(x = 'Functional group', y = 'Intrinsic growth rate (r)')+
    annotate("text", x = 2, y = 5.2, label = paste("ns")
             #, size = 18
    )+
    guides(colour = guide_legend(title=' ',
                                 override.aes = list(size = 2)),
           fill = guide_legend(title=' ',
                               override.aes = list(size = 2)),
           shape = guide_legend(title=' ',
                                override.aes = list(size = 2))) +
    scale_y_continuous(limits = c(0.5, 5.2), breaks = c(1, 2, 3, 4, 5)) +
    theme_regular() + 
    theme(legend.position = 'top',
          legend.key.spacing.x = unit(1, 'cm')
          #,axis.title.y = element_text(face = "italic")
          ))



(r.fg.pH = ggplot() +
    geom_line(data = pre_mod_fg_pH, 
              aes(x = pH,
                  y = predicted,
                  color = fg)
              , size = 2
    )+
    scale_x_reverse() +
    scale_y_continuous(limits = c(2, 4.2), breaks = c(2, 3, 4)) +
    scale_color_manual(values = colors_3d_2)+
    #scale_fill_manual(values = rep('grey50', 3))+
    labs(x = 'Soil pH', y = '  ')+
    annotate("text", x = sum(range(pre_mod_fg_pH$pH))/2,
             y = 4.2,
             label = paste("LRT = 10.34, p",'= 0.006', "**")
             #,size = 18
    )+
    guides(colour = guide_legend(title=' ',
                                 override.aes = list(size = 0.5)),
           fill = guide_legend(title=' ',
                               override.aes = list(size = 0.5))) +
    theme_regular() + 
    theme(legend.position = 'top',
          legend.key.spacing.x = unit(0.4, 'cm')
    ))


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
(r.N_type.N_withheld = ggplot() +
   geom_violin(data = inter_all_trans_clear_s, mapping = aes(x = N_type,
                                                              y = r_i,
                                                              fill = transient),
               position = position_dodge(width = 0.7),
               width = 1, alpha = 1
               ,linewidth = 0.5
   )+
   geom_boxplot(data = inter_all_trans_clear_s,
                mapping = aes(x = N_type,
                              y = r_i,
                              fill = transient),
                position = position_dodge(width = 0.7),
                width = 0.4, alpha = 1
                ,linewidth = 0.5) +
   geom_point(data = inter_all_trans_clear_s, mapping = aes(x = N_type,
                                                             y = r_i,
                                                             color = transient),
              #width = 0.3,
              position = position_jitterdodge(dodge.width = 0.7,
                                              jitter.width = 0.2),
              shape = 21,
              #stroke = 4, size = 10,
              alpha = 0.1)+
   scale_color_manual(values = c('black', 'black'),
                      labels=c('N',
                               'N withheld'))+
   geom_point(data = pre_r_N_trans,
              mapping = aes(x = N_type,
                            y = predicted,
                            shape = transient)
              ,width = 0.3, linewidth = 1.5,
              color = 'red', size = 2,
              position = position_dodge(width = 0.7)
   )+
   scale_fill_manual(values = rev(colors_2d),
                     labels=c('N',
                              'N withheld'))+
   scale_shape_manual(values = rep(17,17),
                      labels=c('N',
                               'N withheld'))+
   labs(x = 'Functional group', y = '  ')+
   annotate("text", x = 1.5, y = 5.8, label = paste("LRT = 4.19, p",
                                                    '= 0.041', "*")
            #,size = 18
   )+
   guides(colour = guide_legend(title=' ',
                                override.aes = list(size = 2)),
          fill = guide_legend(title=' ',
                              override.aes = list(size = 2)),
          shape = guide_legend(title=' ',
                               override.aes = list(size = 2))) +
   theme_regular() + 
   theme(legend.position = 'top',
         legend.key.spacing.x = unit(1, 'cm')))


#### Functional Group * transient ####
## add a fake legume species to avoid the violin plot error
new_row = inter_all_trans_clear_s %>% filter(transient == 0,
                                             fg_i == 'Legume')
new_row$sp_bio_i = NA
new_row$r_i = 0
inter_all_trans_clear_s_add_fake_legume = rbind(inter_all_trans_clear_s,
                                                new_row)

(r.fg.N_withheld = ggplot() +
    geom_violin(data = inter_all_trans_clear_s_add_fake_legume, mapping = aes(x = fg_i,
                                                              y = r_i,
                                                              fill = transient),
                position = position_dodge(width = 0.7),
                width = 1, alpha = 1
                ,linewidth = 0.5
    )+
    geom_boxplot(data = inter_all_trans_clear_s_add_fake_legume,
                 mapping = aes(x = fg_i,
                               y = r_i,
                               fill = transient),
                 position = position_dodge(width = 0.7),
                 width = 0.4, alpha = 1
                 ,linewidth = 0.5) +
    geom_point(data = inter_all_trans_clear_s_add_fake_legume, mapping = aes(x = fg_i,
                                                             y = r_i,
                                                             color = transient),
               #width = 0.3,
               position = position_jitterdodge(dodge.width = 0.7,
                                               jitter.width = 0.2),
               shape = 21,
               #stroke = 4, size = 10,
               alpha = 0.5)+
    scale_color_manual(values = c('black', 'black'),
                       labels=c('N',
                                'N withheld'))+
    geom_point(data = pre_r_fg_trans,
               mapping = aes(x = fg,
                             y = predicted,
                             shape = transient)
               ,width = 0.3, linewidth = 1.5,
               color = 'red', size = 2,
               position = position_dodge(width = 0.7)
    )+
    scale_fill_manual(values = rev(colors_2d),
                      labels=c('N',
                               'N withheld'))+
    scale_shape_manual(values = rep(17,17),
                       labels=c('N',
                                'N withheld'))+
    labs(x = 'Functional group', y = '  ')+
    annotate("text", x = 2, y = 5.8, label = paste("LRT = 7.77, p",
                                                   '= 0.020', "*")
             #,size = 18
    )+
    guides(colour = guide_legend(title=' ',
                                 override.aes = list(size = 2)),
           fill = guide_legend(title=' ',
                               override.aes = list(size = 2)),
           shape = guide_legend(title=' ',
                                override.aes = list(size = 2))) +
    theme_regular() + 
    theme(legend.position = 'top',
          legend.key.spacing.x = unit(1, 'cm')))



#### Merge plots ####
library(cowplot)

Fig.2 = ggdraw() +
  draw_plot(r.fg.N_type,     x = 0,    y = 0.5, width = 0.32, height = 0.50) +
  draw_plot(r.fg.N_withheld, x = 0.33, y = 0.5, width = 0.32, height = 0.495) +
  draw_plot(r.fg.pH,         x = 0.66, y = 0.5, width = 0.32, height = 0.495) +
  draw_plot(r.fg.FYM, x = 0,    y = 0, width = 0.32, height = 0.495) +
  draw_plot(r.fg.P,        x = 0.33, y = 0, width = 0.32, height = 0.495) +
  draw_plot(r.fg.N_amount,      x = 0.66, y = 0, width = 0.32, height = 0.495) +
  draw_plot_label(c("a", "b", "c",
                    "d", "e", "f"),
                  c(0.005, 0.33, 0.66,
                    0.005, 0.33, 0.66),
                  c(0.97, 0.97, 0.97,
                    0.47, 0.47, 0.47), 
                  size = 18,
                  fontface = 'bold')

# Fig.2
ggsave('results analysing prior/Main_plot_202412/Fig.2_ricker_log.svg',
       plot = Fig.2, 
       width = 36*0.8, height = 28*0.8, dpi = 600, units = 'cm',
       limitsize = F)

