
#### plot tran ####
rm(list = ls())
library(dplyr)
library(ggpubr)
library(sjPlot)
library(sjmisc)
library(ggplot2)
library(stringr)

### load data
inter_all_trans_clear = read.csv("results analysing prior/merge_sp_results_analyzing/inter_all_abcd_trans_clear.csv",
                                 header = T)

inter_all_trans_clear$fN_type = factor(inter_all_trans_clear$N_type,
                                       levels = c('0', 'NH4', 'NO3'))
inter_all_trans_clear = inter_all_trans_clear %>% relocate(fN_type, .after = N_type)
inter_all_trans_clear$transient = factor(inter_all_trans_clear$transient)
inter_all_trans_clear$ffg_ij1 = factor(inter_all_trans_clear$fg_ij1,
                                       levels=c("Grass-Grass",
                                                "Grass-Forb",
                                                "Grass-Legume",
                                                "Forb-Grass",
                                                "Forb-Forb",
                                                "Forb-Legume",
                                                "Legume-Grass",
                                                "Legume-Forb",
                                                "Legume-Legume"))
inter_all_trans_clear = inter_all_trans_clear %>% relocate(ffg_ij1, .after = fg_ij1)

inter_all_trans_clear$ffg_ji1 = factor(inter_all_trans_clear$fg_ji1,
                                       levels=c("Grass-Grass",
                                                "Grass-Forb",
                                                "Grass-Legume",
                                                "Forb-Grass",
                                                "Forb-Forb",
                                                "Forb-Legume",
                                                "Legume-Grass",
                                                "Legume-Forb",
                                                "Legume-Legume"))
inter_all_trans_clear = inter_all_trans_clear %>% relocate(ffg_ji1, .after = fg_ji1)

inter_all_trans_clear$ffg_ij2 = factor(inter_all_trans_clear$fg_ij2,
                                       levels=c("Grass-Grass",
                                                "Grass-Forb",
                                                "Grass-Legume",
                                                "Forb-Forb",
                                                "Forb-Legume",
                                                "Legume-Legume"))
inter_all_trans_clear = inter_all_trans_clear %>% relocate(ffg_ij2, .after = fg_ij2)

unique(inter_all_trans_clear$rank_status_ij)
inter_all_trans_clear$frank_status_ij = factor(inter_all_trans_clear$rank_status_ij,
                                               levels=c("dominant-dominant",
                                                        "dominant-common",
                                                        "dominant-rare",
                                                        "common-dominant",
                                                        "common-common",
                                                        "common-rare",
                                                        "rare-dominant",
                                                        "rare-common",
                                                        "rare-rare"))
inter_all_trans_clear = inter_all_trans_clear %>% relocate(frank_status_ij,
                                                           .after = rank_status_ij)

inter_all_trans_clear$frank_status_ij1 = factor(inter_all_trans_clear$rank_status_ij1,
                                                levels=c("dominant-dominant",
                                                         "dominant-common",
                                                         "dominant-rare",
                                                         "common-rare",
                                                         "common-common",
                                                         "rare-rare"))
inter_all_trans_clear = inter_all_trans_clear %>% relocate(frank_status_ij1,
                                                           .after = rank_status_ij1)

inter_all_trans_clear$log.aii = log10(inter_all_trans_clear$aii)
inter_all_trans_clear$log.aij = log10(inter_all_trans_clear$aij)

#### get the abs value of lgfd
inter_all_trans_clear$ablgfd = inter_all_trans_clear$lgfd
inter_all_trans_clear$ablgfd[inter_all_trans_clear$ablgfd < 0] = inter_all_trans_clear$ablgfd[inter_all_trans_clear$ablgfd < 0]*-1

inter_all_trans_clear$diff_nf= inter_all_trans_clear$nd-inter_all_trans_clear$ablgfd 

nrow(inter_all_trans_clear)
str(inter_all_trans_clear)
save(inter_all_trans_clear,
     file = 'results analysing prior/Plot_code_2023_11/inter_all_trans_clear.rdata')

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


#### FD ####
str(inter_all_trans_clear_forfg)
fd_trans = lmer(lgfd ~ transient*ffg_ij1 + (1|sp_bio_pair),
                data = inter_all_trans_clear_forfg)
summary(fd_trans)
drop1(fd_trans)


spss.f = function(x) log10(1-x)
x = seq(-1, 100, 0.001)
spss.ff = function(x) -log10(1-x)

################## analyzing r #####################
source('results analysing prior/plot_function.R')
library(lme4)
library(lmerTest)
library(MuMIn)
unique(inter_all_trans_clear$rank_status_i)
inter_all_trans_clear_s = inter_all_trans_clear %>%
  group_by(transient, N_type, P, K, NaMg, pH,fg_i, rank_status_i,
           plot, sp_bio_i) %>%
  summarise_at(vars('r_i'),mean, na.rm = T)

inter_all_trans_clear_s$sqrt.r_i = sqrt(inter_all_trans_clear_s$r_i)
inter_all_trans_clear_s$fg_i = as.factor(inter_all_trans_clear_s$fg_i)
inter_all_trans_clear_s$rank_status_i = as.factor(inter_all_trans_clear_s$rank_status_i)
plot(inter_all_trans_clear_s$r_i)

############### modelling r * transient + fg #################
mod_r.fg = lm(r_i ~ transient + N_type + pH + fg_i +
                transient:N_type + transient:fg_i+ 
                transient:pH,
              data = inter_all_trans_clear_s)

par(mfrow = c(2,2))
plot(mod_r.fg)
summary(mod_r.fg)

mod_r.fg_lme_ml = lmer(r_i ~ transient + N_type + pH + fg_i +
                         transient:N_type + transient:fg_i+ 
                         transient:pH + (1|sp_bio_i),
                       data = inter_all_trans_clear_s, REML = F)

bbmle::AICtab(mod_r.fg, mod_r.fg_lme_ml) ## choose the lmer, the lower AIC (even negative)
anova(mod_r.fg_lme_ml, mod_r.fg) ## choose the lmer, the lower devience (even negative)

mod_r.fg_lme_reml = lmer(r_i ~ transient + N_type + pH + fg_i +
                           transient:N_type + transient:fg_i + 
                           transient:pH + (1|sp_bio_i),
                         data = inter_all_trans_clear_s, REML = T)

## Check model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_r.fg_lme_reml),
     resid(mod_r.fg_lme_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_r.fg_lme_reml))
qqnorm(resid(mod_r.fg_lme_reml))
qqline(resid(mod_r.fg_lme_reml))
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

(r.N_type_1 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_N_type1,
                mapping = aes(x = transient, y = r_i,
                              color = transient),
                width = 0.35,shape = 21,stroke = 4, size = 30,
                alpha = 0.3)+
    geom_violin(data = inter_all_trans_clear_s_N_type1,
                mapping = aes(x = transient, y = r_i,
                              color = transient),
                width = 1.1,alpha = 0,size = 3)+
    geom_point(data = pre_r_N_trans[c(1,2),],
               mapping = aes(x = transient, y = predicted),
               size=10,  shape = 21,
               color = '#999999', fill= '#999999')+
    geom_errorbar(data = pre_r_N_trans[c(1,2),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high),
                  width = 0.1, linewidth = 2, color = '#999999')+
    geom_segment(data = pre_r_N_trans[c(1,2),],
                 mapping = aes(x = transient, y = predicted, 
                               xend = lag(transient), yend = lag(predicted)),
                 color = 'black', linewidth = 2)+
    scale_color_manual(values = c("#00ba38", "#56b4e9"))+
    #annotate("text", x = 1.5, y = 4,
    #      label = paste("p", '< 0.001', "***"), size = 25)+
    labs(x = NULL, y = 'r') +
    scale_x_discrete(labels = c(expression("NH"["4"]^"+"),
                                expression(paste("NH"["4"]^"+", ' withholding')))) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_custom())

(r.N_type_2 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_N_type2,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.35,shape = 21,stroke = 4, size = 30,
                alpha = 0.3)+
    geom_violin(data = inter_all_trans_clear_s_N_type2,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.85,alpha = 0,size = 3)+
    geom_point(data = pre_r_N_trans[c(3,4),],
               mapping = aes(x = transient, y = predicted),
               size=10, color = '#999999', fill= '#999999', shape = 21)+
    geom_errorbar(data = pre_r_N_trans[c(3,4),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high),
                  width = 0.1, linewidth = 2, color = '#999999')+
    scale_color_manual(values = c("#00ba38", "#e69f00"))+
    labs(x = NULL, y = NULL) +
    geom_segment(data = pre_r_N_trans[c(3,4),],
                 mapping = aes(x = transient, y = predicted, 
                               xend = lag(transient), yend = lag(predicted)),
                 color = 'black', linewidth = 2)+
    annotate("text", x = 1.5, y = 4.5,
             label = paste("p", '< 0.001', "***"), size = 25)+
    scale_x_discrete(labels = c(expression("NO"["3"]^"-"),
                                expression(paste("NO"["3"]^"-", ' withholding')))) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_custom())


#拼接 mpd,图大小用4.8*4.2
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
                width = 0.35,shape = 21,stroke = 4, size = 30,
                alpha = 0.3)+
    geom_violin(data = inter_all_trans_clear_s_fg1,
                mapping = aes(x = transient, y = r_i,
                              color = transient),
                width = 0.85,alpha = 0,size = 3)+
    geom_point(data = pre_r_fg_trans[c(3,4),],
               mapping = aes(x = transient, y = predicted),
               size=10,  shape = 21,
               color = '#999999', fill= '#999999')+
    geom_errorbar(data = pre_r_fg_trans[c(3,4),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high),
                  width = 0.1, linewidth = 2, color = '#999999')+
    geom_segment(data = pre_r_fg_trans[c(3,4),],
                 mapping = aes(x = transient, y = predicted, 
                               xend = lag(transient), yend = lag(predicted)),
                 color = 'black', linewidth = 2)+
    scale_color_manual(values = c("#00ba38", "#56b4e9"))+
    ggtitle('Grass')+
    #annotate("text", x = 1.5, y = 4,
    #      label = paste("p", '< 0.001', "***"), size = 25)+
    labs(x = NULL, y = 'r') +
    scale_x_discrete(labels = c('N',
                                'Withholding')) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_custom())

(r.fg_2 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_fg2,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.35,shape = 21,stroke = 4, size = 30,
                alpha = 0.3)+
    geom_violin(data = inter_all_trans_clear_s_fg2,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.85,alpha = 0,size = 3)+
    geom_point(data = pre_r_fg_trans[c(1,2),],
               mapping = aes(x = transient, y = predicted),
               size=10, color = '#999999', fill= '#999999', shape = 21)+
    geom_errorbar(data = pre_r_fg_trans[c(1,2),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high),
                  width = 0.1, linewidth = 2, color = '#999999')+
    scale_color_manual(values = c("#00ba38", "#e69f00"))+
    ggtitle('Forb')+
    labs(x = NULL, y = NULL) +
    geom_segment(data = pre_r_fg_trans[c(1,2),],
                 mapping = aes(x = transient, y = predicted, 
                               xend = lag(transient), yend = lag(predicted)),
                 color = 'black', linewidth = 2)+
    # annotate("text", x = 1.5, y = 4.5,
    #         label = paste("p", '< 0.001', "***"), size = 25)+
    scale_x_discrete(labels = c('N',
                                'Withholding')) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_custom())

(r.fg_3 = ggplot()+
    geom_jitter(data = inter_all_trans_clear_s_fg3,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.35,shape = 21,stroke = 4, size = 30,
                alpha = 0.3)+
    geom_violin(data = inter_all_trans_clear_s_fg3,
                mapping = aes(x = transient, y = r_i, color = transient),
                width = 0.85,alpha = 0,size = 3)+
    geom_point(data = pre_r_fg_trans[c(5,6),],
               mapping = aes(x = transient, y = predicted),
               size=10, color = '#999999', fill= '#999999', shape = 21)+
    geom_errorbar(data = pre_r_fg_trans[c(5,6),],
                  mapping = aes(x = transient, ymin = conf.low, ymax = conf.high),
                  width = 0.1, linewidth = 2, color = '#999999')+
    scale_color_manual(values = c("#00ba38", "pink"))+
    labs(x = NULL, y = NULL) +
    ggtitle('Legume')+
    geom_segment(data = pre_r_fg_trans[c(5,6),],
                 mapping = aes(x = transient, y = predicted, 
                               xend = lag(transient), yend = lag(predicted)),
                 color = 'black', linewidth = 2)+
    #annotate("text", x = 1.5, y = 4.5,
    #        label = paste("p", '< 0.001', "***"), size = 25)+
    scale_x_discrete(labels = c('N',
                                'Withholding')) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_custom())


#拼接 mpd,图大小用4.8*4.2
r.fg.trans = ggarrange(r.fg_1, r.fg_2, r.fg_3, widths=c(0.33, 0.33, 0.33), nrow = 1, ncol = 3)
r.fg.trans 

############### fd #################
##### Get the model effects
## FD
mod_fd_forfg_ml = lmer(lgfd ~ transient + N_type + pH + ffg_ij1 +
                         transient:N_type + transient:ffg_ij1 + 
                         transient:pH + (1|sp_bio_pair),
                       REML = F,
                       data = inter_all_trans_clear_forfg)

mod_fd_forfg = lm(lgfd ~ transient + N_type + pH + ffg_ij1 +
                    transient:N_type + transient:ffg_ij1 + 
                    transient:pH,
                  data = inter_all_trans_clear_forfg)
anova(mod_fd_forfg_ml, mod_fd_forfg)
summary(mod_fd_forfg_ml)

mod_fd_forfg_reml = lmer(lgfd ~ transient + N_type + pH + ffg_ij1 +
                           transient:N_type + transient:ffg_ij1 + 
                           transient:pH + (1|sp_bio_pair),
                         REML = T,
                         data = inter_all_trans_clear_forfg)
car::vif(mod_fd_forfg_reml)
## check model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_fd_forfg_reml),
     resid(mod_fd_forfg_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_fd_forfg_reml))
qqnorm(resid(mod_fd_forfg_reml))
qqline(resid(mod_fd_forfg_reml))

summary(mod_fd_forfg_reml)

#### Get the model predictive value
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

dd = insight::get_data(mod_fd_forfg_reml, source = "frame")

newdat_transient_Ntype = data.frame(transient = rep(unique(dd$transient),
                                                    each = 2),
                                    N_type = rep(sort(unique(dd$N_type)), 2),
                                    pH = mean(dd$pH),
                                    ffg_ij1 = unique(dd$ffg_ij1)[1])

pre_fd_transient_Ntype = predict_me(mod_fd_forfg_reml,
                                    newdata = newdat_transient_Ntype,
                                    terms = c('transient',
                                              'N_type'))

newdat_transient_fg = data.frame(transient = rep(unique(dd$transient),
                                                 each = 6),
                                 ffg_ij1 = rep(unique(dd$ffg_ij1),2),
                                 N_type = unique(dd$N_type)[1],
                                 pH = mean(dd$pH))

pre_fd_transient_fg = predict_me(mod_fd_forfg_reml,
                                 newdata = newdat_transient_fg,
                                 terms = c('transient',
                                           'ffg_ij1'))

pre_fd_transient_fg_1 = pre_fd_transient_fg %>% 
  filter(ffg_ij1 %in% c('Grass-Legume',
                        'Grass-Forb',
                        'Forb-Legume'))
#pre_fd_forfg_pH = as.data.frame(ggpredict(mod_fd_forfg_reml,
#                                          terms=c("ffg_ij1",
#                                                  "pH[v]"), type = 'fixed'))
#colnames(pre_fd_forfg_pH)[6] = 'pH'
#colnames(pre_fd_forfg_pH)[1] = 'fg'

## nd
mod_nd_forfg_ml = lmer(nd ~ transient + N_type + pH + ffg_ij2 +
                         transient:N_type + transient:ffg_ij2 + 
                         transient:pH + (1|sp_bio_pair),
                       REML = F,
                       data = inter_all_trans_clear)

mod_nd_forfg = lm(nd ~ transient + N_type + pH + ffg_ij2 +
                    transient:N_type + transient:ffg_ij2 + 
                    transient:pH,
                  data = inter_all_trans_clear)
anova(mod_nd_forfg_ml, mod_nd_forfg)

mod_nd_forfg_reml = lmer((10^nd) ~ transient + N_type + pH + ffg_ij2 +
                           transient:N_type + transient:ffg_ij2 + 
                           transient:pH + (1|sp_bio_pair),
                         REML = T,
                         data = inter_all_trans_clear)

summary(mod_nd_forfg_reml)
## check model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_nd_forfg_reml),
     resid(mod_nd_forfg_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_nd_forfg_reml))
qqnorm(resid(mod_nd_forfg_reml))
qqline(resid(mod_nd_forfg_reml))

#### Get the model predictive value
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

dd = insight::get_data(mod_nd_forfg_reml, source = "frame")

newdat_transient_Ntype = data.frame(transient = rep(unique(dd$transient),
                                                    each = 2),
                                    N_type = rep(sort(unique(dd$N_type)), 2),
                                    pH = mean(dd$pH),
                                    ffg_ij2 = unique(dd$ffg_ij2)[1])

pre_nd_transient_Ntype = predict_me(mod_nd_forfg_reml,
                                    newdata = newdat_transient_Ntype,
                                    terms = c('transient',
                                              'N_type'))

newdat_transient_fg = data.frame(transient = rep(unique(dd$transient),
                                                 each = 6),
                                 ffg_ij2 = rep(unique(dd$ffg_ij2),2),
                                 N_type = unique(dd$N_type)[1],
                                 pH = mean(dd$pH))

pre_nd_transient_fg = predict_me(mod_nd_forfg_reml,
                                 newdata = newdat_transient_fg,
                                 terms = c('transient',
                                           'ffg_ij2'))

pre_nd_transient_fg_1 = pre_nd_transient_fg %>% 
  filter(ffg_ij2 %in% c('Grass-Legume',
                        'Grass-Forb',
                        'Forb-Legume'))

pre_ndfd_transient_Ntype = data.frame(nd = pre_nd_transient_Ntype$line,
                                      lgfd = pre_fd_transient_Ntype$line,
                                      transient = pre_nd_transient_Ntype$transient,
                                      N_type = pre_nd_transient_Ntype$N_type,
                                      nd_low = pre_nd_transient_Ntype$conf.low,
                                      nd_high = pre_nd_transient_Ntype$conf.high,
                                      fd_low = pre_fd_transient_Ntype$conf.low,
                                      fd_high = pre_fd_transient_Ntype$conf.high)

pre_ndfd_transient_fg = data.frame(nd = pre_nd_transient_fg_1$line,
                                   lgfd = pre_fd_transient_fg_1$line,
                                   transient = pre_nd_transient_fg_1$transient,
                                   fg = pre_nd_transient_fg_1$ffg_ij2,
                                   nd_low = pre_nd_transient_fg_1$conf.low,
                                   nd_high = pre_nd_transient_fg_1$conf.high,
                                   fd_low = pre_fd_transient_fg_1$conf.low,
                                   fd_high = pre_fd_transient_fg_1$conf.high)


spss.f = function(x) log10(1-x)
x = seq(-1, 1, 0.001)
spss.ff = function(x) -log10(1-x)

#### Plot for grass-legume

(Fig.4_transient_fg = ggplot(pre_ndfd_transient_fg,
                            aes(x=nd, y=lgfd,
                                shape=fg, color=transient,
                                fill = transient)) +
  geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
  geom_point(size=10) + 
  labs(x = "nd", y = "lgfd") +
  scale_shape_manual(values=c(19, 15, 14)) +
  scale_color_manual(labels=c('N', 'N withholding'),
                     values=c("red", "#56b4e9"))+
  scale_fill_manual(labels=c('N', 'N withholding'),
                    values=c("red", "#56b4e9"))+
  #scale_x_continuous(limits=c(0.7, 0.85)) +
  #scale_y_continuous(limits=c(-0.1, 0.2)) +
  #geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  #geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  #ggtitle('Grass-Legume')+
  xlab(expression("10"^"Niche differences")) +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  #stat_function(fun=spss.f, colour="black")+
  #stat_function(fun=spss.ff, colour="black")+
  #annotate(geom="text", x=0.75, y=0.17, label=str_wrap("Coexistence",
  #                                                    width = 20), size=20) +
  # annotate(geom="text", x=0.75, y=-0.17, label=str_wrap("Coexistence",
  #                                                      width = 20), size=20) +
  #annotate(geom="text", x=0.12, y=-0.15, label=str_wrap("Competitive exclusion",
  #                                                      width = 20), size=20) +
  #annotate(geom="text", x=0.12, y=0.15, label=str_wrap("Competitive exclusion",
  #                                                     width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  theme_custom()+
  theme(legend.position = 'right'))

(Fig.4_transient_Ntype = ggplot(pre_ndfd_transient_Ntype,
                               aes(x=nd, y=lgfd,
                                   shape=N_type, color=transient,
                                   fill = transient)) +
  geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
  geom_point(size=10) + 
  labs(x = "nd", y = "lgfd") +
  scale_shape_manual(values=c(19, 15)) +
  scale_color_manual(labels=c('N', 'N withholding'),
                     values=c("red", "#56b4e9"))+
  scale_fill_manual(labels=c('N', 'N withholding'),
                    values=c("red", "#56b4e9"))+
  #scale_x_continuous(limits=c(0.7, 0.8)) +
  #scale_y_continuous(limits=c(-0.1, 0.1)) +
  #geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  #geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  #ggtitle('Grass-Legume')+
  xlab(expression("10"^"Niche differences")) +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  #stat_function(fun=spss.f, colour="black")+
  #stat_function(fun=spss.ff, colour="black")+
  #annotate(geom="text", x=0.75, y=0.17, label=str_wrap("Coexistence",
  #                                                     width = 20), size=20) +
  #annotate(geom="text", x=0.75, y=-0.17, label=str_wrap("Coexistence",
  #                                                      width = 20), size=20) +
  #annotate(geom="text", x=0.12, y=-0.15, label=str_wrap("Competitive exclusion",
  #                                                     width = 20), size=20) +
  #annotate(geom="text", x=0.12, y=0.15, label=str_wrap("Competitive exclusion",
  #                                                     width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  theme_custom()+
    theme(legend.position = 'right'))



Fig.4 = ggarrange(r.N_type.trans, r.fg.trans, Fig.4_transient_Ntype, Fig.4_transient_fg,
                  nrow = 2, ncol = 2, labels = c('a)', 'b)', 'c)', 'd)'),
                  font.label = list(size = 50, face = "bold", color ="black"))

ggsave('results analysing prior/Main_plot_202309/Fig.4.svg',
       plot = Fig.4, 
       width = 110, height = 80, dpi = 600, units = 'cm',
       limitsize = F)
