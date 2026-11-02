### Clear work place ###
rm(list = ls())
library(readr)
library(dplyr)
library(lme4)
library(lmerTest)
library(ggeffects)
library(MuMIn)
library(ggplot2)

setwd("D:/R projects/Park Grass/model_comparison/species_level")
load("code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata")
load("code/merge_inter_intra/inter_all_merge_justclear_l.rdata")
load("code/merge_inter_intra/inter_all_recent_trans_clear_l.rdata")

source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

mod_names = c('BH', 'BH_b', 'BH_log', 'ricker', 'ricker_log')

#### Community level #####
### r #######
##### r for normal treatment #####
for(i in 1:length(inter_all_merge_sp_clear_l)) {
  #i = 2
inter_all_merge_sp_clear = inter_all_merge_sp_clear_l[[i]]
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% 
  filter(!is.na(pH))
inter_all_merge_sp_clear_s = inter_all_merge_sp_clear %>%
  group_by(N_type, N_amount, dim, P,
           K, NaMg, pH,
           fg_i,
           plot, sp_bio_i) %>%
  summarise_at(vars('r_i'),
               mean, na.rm = T)

inter_all_merge_sp_clear_s$sqrt.r_i = sqrt(inter_all_merge_sp_clear_s$r_i)
inter_all_merge_sp_clear_s$fg_i = factor(inter_all_merge_sp_clear_s$fg_i,
                                         levels = c('Grass',
                                                    'Forb',
                                                    'Legume'))

N_amount_resd = residuals(lm(N_amount~N_type,
                             data = inter_all_merge_sp_clear_s))
inter_all_merge_sp_clear_s$P = as.factor(inter_all_merge_sp_clear_s$P)

## modelling
mod_r_i_single_lme_reml = lmer(r_i ~ N_amount_resd+N_type + P + pH
                               + (1|sp_bio_i),
                               data = inter_all_merge_sp_clear_s, REML = T)
lrt_test_r_single = drop1_me(mod_r_i_single_lme_reml, test = 'Chisq')
lrt_r_Namount = lrt_test_r_single[which(rownames(lrt_test_r_single) == 'N_amount_resd'), ]
lrt_r_Ntype = lrt_test_r_single[which(rownames(lrt_test_r_single) == 'N_type'), ]
lrt_r_P = lrt_test_r_single[which(rownames(lrt_test_r_single) == 'P'), ]
lrt_r_pH = lrt_test_r_single[which(rownames(lrt_test_r_single) == 'pH'), ]
  
  
### Fertilize * functional group
mrg.forfg_reml = lmer(r_i ~ N_amount_resd + N_type + P + pH + fg_i+
                        N_amount_resd:fg_i+
                        N_type:fg_i + P:fg_i + pH:fg_i
                      +(1|sp_bio_i),
                      data = inter_all_merge_sp_clear_s,
                      REML = T)

summary(mrg.forfg_reml)
lrt_r_fg = drop1_me(mrg.forfg_reml, test = 'Chisq')
lrt_r_fg_pH = lrt_r_fg[which(rownames(lrt_r_fg) == 'pH:fg_i'), ]

#### Get the model predictive value
mod_r_i_single_lme_N_type_pre = ggpredict(mod_r_i_single_lme_reml,
                                          type = 'fixed',
                                          terms = 'N_type')
v = c(0,48,96,148)
mod_r_i_single_lme_N_amount_pre = ggpredict(mod_r_i_single_lme_reml,
                                            type = 'fixed',
                                            terms = 'N_amount_resd[v]')

mod_r_i_single_lme_N_type_pre = ggpredict(mod_r_i_single_lme_reml,
                                          type = 'fixed',
                                          terms = 'N_type')

v = seq(min(inter_all_merge_sp_clear_s$pH),
        max(inter_all_merge_sp_clear_s$pH),
        length.out = 10)
mod_r_i_single_lme_pH_pre = ggpredict(mod_r_i_single_lme_reml,
                                      type = 'fixed', terms = 'pH[v]')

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
                                                                 y = r_i),
                #width = 0.35,
                shape = 21,stroke = 1, #size = 15,
                alpha = 0.15, color = '#666666')+
    geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = N_type,
                                                                 y = r_i,
                                                                 color = N_type),
                #width = 1.1,
                alpha = 0
                #,size = 3
                )+
    geom_errorbar(data = mod_r_i_single_lme_N_type_pre,
                  mapping = aes(x = x, ymin = conf.low, ymax = conf.high, color = x)
                  ,width = 0.2
                  #,linewidth = 4
                  )+
    scale_color_manual(values = c("#00ba38", "#56b4e9","#e69f00"))+
    #geom_pointrange(data = mod_r_i_single_lme_N_type_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    geom_segment(data = t(as.data.frame(unlist(mod_r_i_single_lme_N_type_pre[c(1,2),c('x','predicted')]))),
                 mapping = aes(x = x1, y = predicted1, 
                               xend = x2, yend = predicted2
                               ),
                 color = 'black'
                 #, linewidth = 4
                 )+
    geom_segment(data = t(as.data.frame(unlist(mod_r_i_single_lme_N_type_pre[c(1,3),c('x','predicted')]))),
                 mapping = aes(x = x1, y = predicted1, 
                               xend = x2, yend = predicted2),
                 color = 'black'
                 #,linewidth = 4
                 )+
    labs(x = 'N type', y = 'r') +
    annotate("text", x = 2, y = 4.5,
             label = paste0('LRT = ', round(lrt_r_Ntype$LRT, 2),
                            ', p = ', round(lrt_r_Ntype$`Pr(>Chi)`, 3),
                            ifelse(round(lrt_r_Ntype$`Pr(>Chi)`, 3) < 0.05,
                                   ' *', ''))
             #, size = 18
             )+
    scale_x_discrete(labels = c("Control",
                                expression("NH"["4"]^"+"),
                                expression("NO"["3"]^"-"))) +
    scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_test()+
    theme(legend.position = 'None'))

(r.N_amount = ggplot()+
    geom_jitter(data = inter_all_merge_sp_clear_s,
                mapping = aes(x = N_amount, y = r_i),
                width = 8,shape = 21,stroke = 1,color = '#666666'#, size = 15
                ,alpha = 0.15)+
    geom_line(data = mod_r_i_single_lme_N_amount_pre,
              mapping = aes(x = x, y = predicted)#,size = 4
              ,color = CMYKtoRGB(0.84,0.67,0,0))+
    geom_ribbon(data = mod_r_i_single_lme_N_amount_pre,
                aes(x = x, ymin = conf.low, ymax = conf.high),
                fill = CMYKtoRGB(0.84,0.67,0,0), alpha = 0.3) + # CI ribbon 
    annotate("text", x = 75, y = 4.5,
             label = paste0('LRT = ', round(lrt_r_Namount$LRT, 2),
                            ', p = ', round(lrt_r_Namount$`Pr(>Chi)`, 3),
                            ifelse(round(lrt_r_Namount$`Pr(>Chi)`, 3) < 0.05,
                                   ' *', ''))#, size = 18
             )+
    labs(x = 'N amount (kg/ha/year)', y = '')+
    scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_test()+
    theme(legend.position = 'None'))

(r.P = ggplot()+
    geom_jitter(data = inter_all_merge_sp_clear_s, mapping = aes(x = P, y = r_i),
                width = 0.35,shape = 21,stroke = 1#, size = 15
                , alpha = 0.15,
                color = '#666666')+
    geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = P, y = r_i,
                                                                 color = P),
                width = 0.85,alpha = 0#,size = 3
                )+
    
    geom_errorbar(data = mod_r_i_single_lme_P_pre,
                  mapping = aes(x = x, ymin = conf.low, ymax = conf.high, color = x),
                  width = 0.15#, linewidth = 4
                  )+
    scale_color_manual(values = c("#00ba38", "#9e4f97"))+
    #geom_pointrange(data = mod_r_i_single_lme_P_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    geom_segment(data = mod_r_i_single_lme_P_pre,
                 mapping = aes(x = x, y = predicted, 
                               xend = lag(x), yend = lag(predicted)),
                 color = 'black'#, linewidth = 4
                 )+
    
    annotate("text", x = 1.5, y = 4.5, label = paste0('LRT = ', round(lrt_r_P$LRT, 2),
                                              ', p = ', round(lrt_r_P$`Pr(>Chi)`, 3),
                                              ifelse(round(lrt_r_P$`Pr(>Chi)`, 3) < 0.05,
                                                     ' *', ''))#, size = 18
             )+
    labs(x = 'P', y = NULL) +
    scale_x_discrete(labels = c("Control",
                                "P")) +
    scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_test()+
    theme(legend.position = 'None'))

(r.pH = ggplot()+
    geom_point(inter_all_merge_sp_clear_s, mapping = aes(x = pH, y = r_i),
               shape = 21,stroke = 1,color = '#666666'#, size = 15
               ,alpha = 0.4)+
    geom_line(data = mod_r_i_single_lme_pH_pre,
              mapping = aes(x = x, y = predicted)#,size = 4
              ,color = CMYKtoRGB(0.84,0.67,0,0))+
    geom_ribbon(data = mod_r_i_single_lme_pH_pre,
                aes(x = x, ymin = conf.low, ymax = conf.high),
                fill = CMYKtoRGB(0.84,0.67,0,0), alpha = 0.3) + # CI ribbon 
    annotate("text", x = 5, y = 4.5, label = paste0('LRT = ', round(lrt_r_pH$LRT, 2),
                                                    ', p = ', round(lrt_r_pH$`Pr(>Chi)`, 3),
                                                    ifelse(round(lrt_r_pH$`Pr(>Chi)`, 3) < 0.05,
                                                           ' *', ''))#, size = 18
             )+
    labs(x = 'Soil pH', y = 'r')+
    scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
    scale_x_reverse() +
    theme_test()+
    theme(legend.position = 'None'))

(r.fg.pH = ggplot() +
    #geom_rug(sides = "b", size = 1) +
    geom_line(data = pre_mod_fg_pH, 
              aes(x = pH,
                  y = predicted,
                  color = fg)
              #,linewidth = 1
    )+
    geom_point(data = inter_all_merge_sp_clear_s, aes(x = pH,
                                                      y = r_i, 
                                                      color = fg_i),
               #size = 15,  
               alpha = 0.1, stroke = 1, shape = 21)+
    geom_ribbon(data = pre_mod_fg_pH, aes(x = pH,
                                          y = predicted,
                                          ymin = conf.low,
                                          ymax = conf.high, 
                                          fill = fg),
                alpha = 0.3) +
    scale_x_reverse() +
    scale_y_continuous(limits = c(0.2, 4.5), breaks = c(1, 2, 3, 4)) +
    labs(x = 'Soil pH', y = NULL)+
    annotate("text", x = 5, y = 4.5, label = paste0('LRT = ', round(lrt_r_fg_pH$LRT, 2),
                                                    ', p = ', round(lrt_r_fg_pH$`Pr(>Chi)`, 3),
                                                    ifelse(round(lrt_r_fg_pH$`Pr(>Chi)`, 3) < 0.05,
                                                           ' *', ''))
             #,size = 18
             )+
    guides(colour = guide_legend(title='Functional group',
                                 #override.aes = list(size = 0.5),
                                 title.theme = element_text(#size = 70,
                                                            face = 'bold')),
           fill = guide_legend(title='Functional group',
                               #override.aes = list(size = 0.5)
                               )) +
    theme_test()+
    theme(legend.position = 'right'))


##### r for transient treatment #####
inter_all_trans_clear = inter_all_recent_trans_clear_l[[i]]

library(lme4)
library(lmerTest)
library(MuMIn)

inter_all_trans_clear_s = inter_all_trans_clear %>%
  group_by(transient, N_type, P, K, NaMg, pH,fg_i,
            plot, sp_bio_i) %>%
  summarise_at(vars('r_i'),mean, na.rm = T)

inter_all_trans_clear_s$sqrt.r_i = sqrt(inter_all_trans_clear_s$r_i)
inter_all_trans_clear_s$fg_i = as.factor(inter_all_trans_clear_s$fg_i)
inter_all_trans_clear_s$transient = as.factor(inter_all_trans_clear_s$transient)
#plot(inter_all_trans_clear_s$r_i)

mod_r.fg_trans_lme_reml = lmer(r_i ~ transient + fg_i
                         + transient:fg_i +  (1|sp_bio_i),
                         data = inter_all_trans_clear_s, REML = T)
lrt_r_fg_trans = drop1_me(mod_r.fg_trans_lme_reml, test = 'Chisq')
lrt_r.fg.trans = lrt_r_fg_trans[which(rownames(lrt_r_fg_trans) == 'transient:fg_i'),]


mod_r.Ntype_trans_lme_reml = lmer(r_i ~ transient + N_type
                         + transient:N_type  + (1|sp_bio_i),
                         data = inter_all_trans_clear_s, REML = T)
lrt_r_Ntype_trans = drop1_me(mod_r.Ntype_trans_lme_reml, test = 'Chisq')
lrt_r.Ntype.trans = lrt_r_Ntype_trans[which(rownames(lrt_r_Ntype_trans) == 'transient:N_type'),]

#### Predict ####
dd = insight::get_data(mod_r.fg_trans_lme_reml, source = "frame")

newdat_transient_fg = data.frame(transient = rep(unique(dd$transient),
                                                 each = 3),
                                 fg_i = rep(unique(dd$fg_i),1))

pre_r_fg_trans = predict_me(mod_r.fg_trans_lme_reml,
                                 newdata = newdat_transient_fg,
                                 terms = c('transient',
                                           'fg_i'))
colnames(pre_r_fg_trans)[c(2,3)] = c('fg', 'predicted')

pre_r_N_trans = as.data.frame(ggpredict(mod_r.Ntype_trans_lme_reml,
                                        terms=c("N_type",
                                                "transient"),
                                        type = 'fixed'))
colnames(pre_r_N_trans)[c(1,6)] = c('N_type','transient')



#### N type * transient ####
inter_all_trans_clear_s_N_type1 = inter_all_trans_clear_s %>% 
  filter(N_type %in% c('NH4'))
inter_all_trans_clear_s_N_type2 = inter_all_trans_clear_s %>% 
  filter(N_type %in% c('NO3'))

(r.N_type_1 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_N_type1,
                mapping = aes(x = transient, y = r_i),
                width = 0.35,shape = 21,stroke = 1, #size = 15,
                alpha = 0.3, color = '#666666')+
    geom_violin(data = inter_all_trans_clear_s_N_type1,
                mapping = aes(x = transient, y = r_i,
                              color = transient),
                #width = 0.8,
                alpha = 0
                ,#size = 3
                )+
    #geom_point(data = pre_r_N_trans[c(1,2),],mapping = aes(x = transient, y = predicted),size=10,  shape = 21,color = '#999999', fill= '#999999')+
    geom_errorbar(data = pre_r_N_trans[c(1,2),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high,
                                color = transient),
                  width = 0.2
                  #, linewidth = 4
                  )+
    #geom_pointrange(data = pre_r_N_trans[c(1,2),], mapping = aes(x = transient, y = predicted,ymin = conf.low,ymax = conf.high), fatten = 50, linewidth = 10, color = 'red')+
    geom_segment(data = pre_r_N_trans[c(1,2),],
                 mapping = aes(x = transient, y = predicted, 
                               xend = lag(transient), yend = lag(predicted)),
                 color = 'black'
                 #, linewidth = 4
                 )+
    scale_color_manual(values = c("#00ba38", "#56b4e9"))+
    annotate("text", x = 1.5, y = 4.5,
             label = paste0('LRT = ', round(lrt_r.Ntype.trans$LRT, 2),
                            ', p = ', round(lrt_r.Ntype.trans$`Pr(>Chi)`, 3),
                            ifelse(round(lrt_r.Ntype.trans$`Pr(>Chi)`, 3) < 0.05,
                                   ' *', ''))
          #, size = 18
          )+
    labs(x = NULL, y = 'r') +
    scale_x_discrete(labels = c(expression("NH"["4"]^"+"),
                                'Withholding'))+
    #                            expression(paste("NH"["4"]^"+", ' withholding')))) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_test()+
    theme(legend.position = 'None'))

(r.N_type_2 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_N_type2,
                mapping = aes(x = transient, y = r_i),
                #width = 0.35,
                shape = 21, stroke = 1, #size = 15,
                alpha = 0.3, color = '#666666')+
    geom_violin(data = inter_all_trans_clear_s_N_type2,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.85,alpha = 0
                #,size = 3
                )+
    #geom_point(data = pre_r_N_trans[c(3,4),],mapping = aes(x = transient, y = predicted), size=10, color = '#999999', fill= '#999999', shape = 21)+
    geom_errorbar(data = pre_r_N_trans[c(3,4),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high,
                                color = transient)
                  ,width = 0.2
                  #, linewidth = 4
                  )+
    #geom_pointrange(data = pre_r_N_trans[c(3,4),], mapping = aes(x = transient, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50, linewidth = 10, color = 'red')+
    scale_color_manual(values = c("#00ba38", "#e69f00"))+
    labs(x = NULL, y = NULL) +
    geom_segment(data = pre_r_N_trans[c(3,4),],
                 mapping = aes(x = transient, y = predicted, 
                               xend = lag(transient), yend = lag(predicted)),
                 color = 'black'
                 #, linewidth = 4
                 )+
    scale_x_discrete(labels = c(expression("NO"["3"]^"-"),
                                'Withholding'))+
   #                             expression(paste("NO"["3"]^"-", ' withholding')))) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_test()+
    theme(legend.position = 'None'))

# merge N type 1,2 plots
require(ggpubr)
r.N_type.trans = ggarrange(r.N_type_1, r.N_type_2, widths=c(0.5,0.5))
r.N_type.trans


#### Functional Group * transient ####
inter_all_trans_clear_s_fg1 = inter_all_trans_clear_s %>% 
  filter(fg_i %in% c('Grass'))
inter_all_trans_clear_s_fg2 = inter_all_trans_clear_s %>% 
  filter(fg_i %in% c('Forb'))
inter_all_trans_clear_s_fg3 = inter_all_trans_clear_s %>% 
  filter(fg_i %in% c('Legume'))
pre_r_fg_trans = arrange(pre_r_fg_trans,
                         pre_r_fg_trans$fg)
pre_r_fg_trans$transient = as.factor(pre_r_fg_trans$transient)
(r.fg_1 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_fg1,
                mapping = aes(x = transient, y = r_i),
                width = 0.35, shape = 21, stroke = 1, 
                #size = 15,
                alpha = 0.3, color = '#666666')+
    geom_violin(data = inter_all_trans_clear_s_fg1,
                mapping = aes(x = transient, y = r_i,
                              color = transient)
                #,width = 0.85
                ,alpha = 0
                #,size = 3
                )+
    #geom_point(data = pre_r_fg_trans[c(3,4),],mapping = aes(x = transient, y = predicted), size=10, shape = 21,color = '#999999', fill= '#999999')+
    geom_errorbar(data = pre_r_fg_trans[c(3,4),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high,
                                color = transient),
                  width = 0.2
                  #, linewidth = 4
                  )+
    geom_segment(data = pre_r_fg_trans[c(3,4),],
                 mapping = aes(x = transient, y = predicted, 
                               xend = lag(transient), yend = lag(predicted)),
                 color = 'black'
                 #, linewidth = 4
                 )+
    scale_color_manual(values = c("#00ba38", "#56b4e9"))+
    #annotate("text", x = 1.5, y = 4,
    #      label = paste("p", '< 0.001', "***"), size = 25)+
    labs(x = NULL, y = NULL) +
    scale_x_discrete(labels = c('N',
                                'Withholding')) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    annotate("text", x = 1.5, y = 4.5,
             label = paste("Grass")
             #, size = 18
             )+
    theme_test()+
    theme(legend.position = 'None'))

(r.fg_2 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_fg2,
                mapping = aes(x = transient, y = r_i),
                #width = 0.35,
                shape = 21, stroke = 1, #size = 15,
                alpha = 0.3, color = '#666666')+
    geom_violin(data = inter_all_trans_clear_s_fg2,
                mapping = aes(x = transient, y = r_i, color = transient),
                #width = 0.85,
                alpha = 0#,size = 3
                )+
    #geom_point(data = pre_r_fg_trans[c(1,2),],mapping = aes(x = transient, y = predicted), size=10, shape = 21,color = '#999999', fill= '#999999')+
    geom_errorbar(data = pre_r_fg_trans[c(1,2),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high,
                                color = transient),
                  width = 0.2
                  #, linewidth = 4
                  )+
    scale_color_manual(values = c("#00ba38", "#e69f00"))+
    labs(x = NULL, y = NULL) +
    geom_segment(data = pre_r_fg_trans[c(1,2),],
                 mapping = aes(x = transient, y = predicted, 
                               xend = lag(transient), yend = lag(predicted)),
                 color = 'black'
                 #, linewidth = 4
                 )+
    # annotate("text", x = 1.5, y = 4.5,
    #         label = paste("p", '< 0.001', "***"), size = 25)+
    scale_x_discrete(labels = c('N',
                                'Withholding')) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    annotate("text", x = 1.5, y = 4.5,
             label = paste("Forb")
             #, size = 18
             )+
    annotate("text", x = 1.5, y = 1,
             label = paste0('LRT = ', round(lrt_r.fg.trans$LRT, 2),
                            ', \np = ', round(lrt_r.fg.trans$`Pr(>Chi)`, 3),
                            ifelse(round(lrt_r.fg.trans$`Pr(>Chi)`, 3) < 0.05,
                                   ' *', ''))
             #, size = 18
    )+
    theme_test()+
    theme(legend.position = 'None'))

(r.fg_3 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_fg3,
                mapping = aes(x = transient, y = r_i),
                #width = 0.35, 
                shape = 21, stroke = 1, #size = 15,
                alpha = 0.3, color = '#666666')+
    geom_violin(data = inter_all_trans_clear_s_fg3,
                mapping = aes(x = transient, y = r_i, color = transient),
                #width = 0.85,
                alpha = 0#,size = 3
                )+
    #geom_point(data = pre_r_fg_trans[c(5,6),],mapping = aes(x = transient, y = predicted), size=10, shape = 21,color = '#999999', fill= '#999999')+
    geom_errorbar(data = pre_r_fg_trans[c(5,6),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high,
                                color = transient),
                  width = 0.2
                  #, linewidth = 4
                  )+
    scale_color_manual(values = c("#00ba38", "pink"))+
    labs(x = NULL, y = NULL) +
    geom_segment(data = pre_r_fg_trans[c(5,6),],
                 mapping = aes(x = transient, y = predicted, 
                               xend = lag(transient), yend = lag(predicted)),
                 color = 'black'
                 #, linewidth = 4
                 )+
    #annotate("text", x = 1.5, y = 4.5,
    #        label = paste("p", '< 0.001', "***"), size = 25)+
    scale_x_discrete(labels = c('N',
                                'Withholding')) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    annotate("text", x = 1.5, y = 4.5,
             label = paste("Legume")
             #, size = 18
             )+
    theme_test()+
    theme(legend.position = 'None'))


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
                  c(0.98, 0.98, 0.98, 0.65, 0.65, 0.33, 0.33))

ggsave(paste0('results/Fig.2_mod', mod_names[i], '.svg'),
       plot = Fig.2, 
       width = 18*1.5, height = 16*1.5,
       dpi = 600, units = 'cm',
       limitsize = F)

}
