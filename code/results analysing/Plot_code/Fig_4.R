#### plot tran ####
rm(list = ls())
library(dplyr)
library(ggpubr)
library(sjPlot)
library(sjmisc)
library(ggplot2)
library(stringr)

### load data
inter_all_trans_clear = read.csv('results analysing prior/merge_sp_results_analyzing/inter_all_abcd_trans_clear.csv',
                           header = T)
inter_all_trans_clear$fg_ij1 = str_replace(inter_all_trans_clear$fg_ij1,"_","-")
inter_all_trans_clear$fg_ji1 = str_replace(inter_all_trans_clear$fg_ji1,"_","-")
inter_all_trans_clear$fg_ij2 = str_replace(inter_all_trans_clear$fg_ij2,"_","-")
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

################## analyzing r #####################
source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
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
performance::check_model(mod_r.fg_lme_reml)

summary(mod_r.fg_lme_reml)
anova(mod_r.fg_lme_reml)
r.squaredGLMM(mod_r.fg_lme_reml)

####### Draw original data ########
r.fg.transient1 = ggplot(inter_all_trans_clear_s, aes(x=transient,
                                               y=r_i,
                                               fill=factor(fg_i,
                                               level = c('Grass',
                                                         'Forb',
                                                         'Legume')))) +
  geom_boxplot() +
  labs(x = 'N withholding', y = 'r') +
  guides(fill=guide_legend(title="FG")) +
  scale_fill_manual(labels=c('Grass', 'Forb', 'Legume'), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        plot.margin = unit(c(1,1,1,1), "cm"),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))

####### Draw model effects ########
library(ggeffects)
pre.r.fg.trans = as.data.frame(ggpredict(mod_r.fg_lme_reml,
                                       terms=c("fg_i", "transient"),
                                       type = 'fixed'))
colnames(pre.r.fg.trans)[c(1, 6)] = c('fg', 'transient')

pre.r.n.trans = as.data.frame(ggpredict(mod_r.fg_lme_reml,
                                         terms=c("N_type",
                                                 "transient"),
                                         type = 'fixed'))
colnames(pre.r.n.trans)[c(1, 6)] = c('N_type', 'transient')

pre.r.fg.trans = as.data.frame(ggpredict(mod_r.fg_lme_reml,
                                         terms=c("fg_i", "transient"),
                                         type = 'fixed'))
colnames(pre.r.fg.trans)[c(1, 6)] = c('fg', 'transient')

v = c(3.6, 5.1, 6.6)
pre.r.pH.trans = as.data.frame(ggpredict(mod_r.fg_lme_reml,
                                        terms=c("pH[v]", "transient"),
                                        type = 'fixed'))
colnames(pre.r.pH.trans)[c(1, 6)] = c('pH', 'transient')
pre.r.pH.trans$pH = as.factor(pre.r.pH.trans$pH)

r.fg.trans = ggplot() + 
  geom_point(data = pre.r.fg.trans,
             aes(x = transient, y = predicted,
                 color = fg, fill = fg),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre.r.fg.trans,
                aes(x = transient, ymin = conf.low,
                    ymax = conf.high, color = fg),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'N withholding', y = 'r') +
  scale_colour_manual('FG', values=c(2, 3, 4))+
  scale_fill_manual('FG', values=c(2, 3, 4))+
  theme_custom_legend()

r.n.trans = ggplot() + 
  geom_point(data = pre.r.n.trans,
             aes(x = transient, y = predicted,
                 color = N_type, fill = N_type),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre.r.n.trans,
                aes(x = transient, ymin = conf.low,
                    ymax = conf.high, color = N_type),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'N withholding', y = 'r') +
  scale_colour_manual('N type', values=c(2, 3))+
  scale_fill_manual('N type', values=c(2, 3))+
  theme_custom_legend()

r.pH.trans = ggplot() + 
  geom_point(data = pre.r.pH.trans,
             aes(x = transient, y = predicted,
                 color = pH, fill = pH),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre.r.pH.trans,
                aes(x = transient, ymin = conf.low,
                    ymax = conf.high, color = pH),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'N withholding', y = 'r') +
  scale_colour_manual('pH', values=c(2, 3, 4))+
  scale_fill_manual('pH', values=c(2, 3, 4))+
  theme_custom_legend()

r_N_type = ggplot(inter_all_trans_clear_s, aes(x=transient, y=r_i, fill=N_type)) +
  geom_boxplot() +
  labs(x = 'N withholding', y = 'r') +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))

############### modelling r * transient + rank #################
mod_r.rank = lm(r_i ~ transient + N_type + pH + rank_status_i +
                transient:N_type + transient:rank_status_i+ 
                transient:pH,
              data = inter_all_trans_clear_s)

par(mfrow = c(2,2))
plot(mod_r.fg)
summary(mod_r.fg)

mod_r.rank_lme_ml = lmer(r_i ~ transient + N_type + pH + rank_status_i +
                         transient:N_type + transient:rank_status_i+ 
                         transient:pH + (1|sp_bio_i),
                       data = inter_all_trans_clear_s, REML = F)

bbmle::AICtab(mod_r.rank, mod_r.rank_lme_ml) ## choose the lmer, the lower AIC (even negative)
anova(mod_r.rank_lme_ml, mod_r.rank) ## choose the lmer, the lower devience (even negative)

mod_r.rank_lme_reml = lmer(r_i ~ transient + N_type + pH + rank_status_i +
                           transient:N_type + transient:rank_status_i + 
                           transient:pH + (1|sp_bio_i),
                         data = inter_all_trans_clear_s, REML = T)

## Check model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_r.rank_lme_reml),
     resid(mod_r.rank_lme_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_r.rank_lme_reml))
qqnorm(resid(mod_r.rank_lme_reml))
performance::check_model(mod_r.rank_lme_reml)

summary(mod_r.rank_lme_reml)
anova(mod_r.rank_lme_reml)
r.squaredGLMM(mod_r.rank_lme_reml)

####### Draw original data ########
r.rank.transient1 = ggplot(inter_all_trans_clear_s,
                           aes(x=transient,
                               y=r_i,
                               fill=factor(rank_status_i,
                                           level = 
                                          c('dominant',
                                           'common',
                                           'rare')))) +
  geom_boxplot() +
  labs(x = 'N withholding', y = 'r') +
  guides(fill=guide_legend(title="Rank status")) +
  scale_fill_manual(labels=c('dominant',
                             'common',
                             'rare'), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        plot.margin = unit(c(1,1,1,1), "cm"),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))

####### Draw model effects ########
library(ggeffects)
pre.r.rank.trans = as.data.frame(ggpredict(mod_r.rank_lme_reml,
                                         terms=c("rank_status_i", "transient"),
                                         type = 'fixed'))
colnames(pre.r.rank.trans)[c(1, 6)] = c('rank', 'transient')

r.rank.trans = ggplot() + 
  geom_point(data = pre.r.rank.trans,
             aes(x = transient, y = predicted,
                 color = rank, fill = rank),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre.r.rank.trans,
                aes(x = transient, ymin = conf.low,
                    ymax = conf.high, color = rank),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'N withholding', y = 'r') +
  scale_fill_manual('rank status', values = c(2, 3, 4)) +
  scale_colour_manual('rank status', values = c(2, 3, 4)) +
  theme_custom_legend()

############### fd #################
### Specifying the data for functional group comparison of FD
unique(inter_all_trans_clear$fg_ij2)
unique(inter_all_trans_clear$fg_ij1)
inter_all_trans_clear_intra_fg = inter_all_trans_clear %>% 
  filter(fg_ij2 %in% c('Grass-Grass',
                       'Forb-Forb',
                       'Legume-Legume'))

inter_all_trans_clear_inter_fg_1 = inter_all_trans_clear %>% 
  filter(fg_ij1 %in% c('Grass-Forb',
                       'Grass-Legume',
                       'Forb-Legume')) %>% 
  arrange(ablgfd)


inter_all_trans_clear_forfg = rbind(inter_all_trans_clear_intra_fg,
                                       inter_all_trans_clear_inter_fg_1)


unique(inter_all_trans_clear$rank_status_ij)
unique(inter_all_trans_clear$rank_status_ij1)
inter_all_trans_clear_intra_rank = inter_all_trans_clear %>% 
  filter(rank_status_ij1 %in% c('dominant-dominant',
                                'common-common',
                                'rare-rare'))

inter_all_trans_clear_inter_rank_1 = inter_all_trans_clear %>% 
  filter(rank_status_ij %in% c('dominant-common',
                               'dominant-rare',
                               'common-rare')) %>% 
  arrange(ablgfd)

inter_all_trans_clear_inter_rank_2 = inter_all_trans_clear %>% 
  filter(rank_status_ij %in% c('common-dominant',
                               'rare-dominant',
                               'rare-common')) %>% 
  arrange(ablgfd)
plot(inter_all_trans_clear_inter_rank_1$ablgfd)
plot(inter_all_trans_clear_inter_rank_2$ablgfd)

inter_all_trans_clear_forrank = rbind(inter_all_trans_clear_intra_rank,
                                         inter_all_trans_clear_inter_rank_1)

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

summary(mod_fd_forfg_reml)
#### Get the model predictive value
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

dd = insight::get_data(mod_fd_forfg_reml, source = "frame")

newdat_transient_Ntype = data.frame(transient = rep(unique(dd$transient),
                                                    each = 2),
                                    N_type = rep(unique(dd$N_type), 2),
                                    pH = mean(dd$pH),
                                    ffg_ij1 = unique(dd$ffg_ij1)[1]
)

pre_fd_transient_Ntype = predict_me(mod_fd_forfg_reml,
                                           newdata = newdat_transient_Ntype,
                                           terms = c('transient',
                                                     'N_type'))

newdat_transient_fg = data.frame(transient = rep(unique(dd$transient),
                                                    each = 6),
                                 ffg_ij1 = rep(unique(dd$ffg_ij1),2),
                                    N_type = unique(dd$N_type)[1],
                                    pH = mean(dd$pH)

)

pre_fd_transient_fg = predict_me(mod_fd_forfg_reml,
                                    newdata = newdat_transient_fg,
                                    terms = c('transient',
                                              'ffg_ij1'))

pre_fd_transient_fg_1 = pre_fd_transient_fg %>% 
                        filter(ffg_ij1 %in% c('Grass-Legume',
                                               'Grass-Forb'))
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

mod_nd_forfg_reml = lmer(nd ~ transient + N_type + pH + ffg_ij2 +
                           transient:N_type + transient:ffg_ij2 + 
                           transient:pH + (1|sp_bio_pair),
                         REML = T,
                         data = inter_all_trans_clear)

summary(mod_nd_forfg_reml)
#### Get the model predictive value
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

dd = insight::get_data(mod_nd_forfg_reml, source = "frame")

newdat_transient_Ntype = data.frame(transient = rep(unique(dd$transient),
                                                    each = 2),
                                    N_type = rep(unique(dd$N_type), 2),
                                    pH = mean(dd$pH),
                                    ffg_ij2 = unique(dd$ffg_ij2)[1]
)

pre_nd_transient_Ntype = predict_me(mod_nd_forfg_reml,
                                    newdata = newdat_transient_Ntype,
                                    terms = c('transient',
                                              'N_type'))

newdat_transient_fg = data.frame(transient = rep(unique(dd$transient),
                                                 each = 6),
                                 ffg_ij2 = rep(unique(dd$ffg_ij2),2),
                                 N_type = unique(dd$N_type)[1],
                                 pH = mean(dd$pH)
                                 
)

pre_nd_transient_fg = predict_me(mod_nd_forfg_reml,
                                 newdata = newdat_transient_fg,
                                 terms = c('transient',
                                           'ffg_ij2'))

pre_nd_transient_fg_1 = pre_nd_transient_fg %>% 
  filter(ffg_ij2 %in% c('Grass-Legume',
                        'Grass-Forb'))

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

theme_custom_1 = function() {
  mytheme = theme(plot.title=element_text(hjust=0.5,
                                          vjust=0.5, size=80, face='bold'), 
                  panel.background=element_rect(fill='white', color='black'),
                  legend.key=element_rect(fill="white"),
                  panel.border=element_blank(),panel.grid.major=element_blank(),
                  panel.grid.minor=element_blank(),axis.line=element_line(colour="black"),
                  text=element_text(size=80),
                  axis.ticks.y=element_line(linetype=1,color="black",size=0.5),
                  axis.ticks.x=element_line(linetype=1,color="black",size=0.5),
                  axis.ticks.length.y=unit(0.3,'cm'),
                  axis.ticks.length.x=unit(0.3,'cm'),
                  #legend.title=element_blank(),
                  axis.text.x=element_text(angle=0, hjust=0.5, vjust=0),
                  axis.text.y=element_text(angle=0, vjust=0.5),
                  axis.title.x=element_text(margin=margin(t=30)),
                  axis.title.y=element_text(margin=margin(r=30)),
                  legend.spacing.y = unit(2, "cm"))
  return(mytheme)
}

#### Plot for grass-legume

Fig.4_transient_fg = ggplot(pre_ndfd_transient_fg,
                           aes(x=nd, y=lgfd,
                               shape=fg, color=transient,
                               fill = transient)) +
  geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
  geom_point(size=10) + 
  labs(x = "nd", y = "lgfd") +
  scale_shape_manual(values=c(19,15)) +
  scale_color_manual(labels=c('N', 'N withholding'),
                     values=c("#00ba38", "#56b4e9"))+
  scale_fill_manual(labels=c('N', 'N withholding'),
                    values=c("#00ba38", "#56b4e9"))+
  scale_x_continuous(limits=c(0.7, 0.85)) +
  scale_y_continuous(limits=c(-0.1, 0.2)) +
  geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  #ggtitle('Grass-Legume')+
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black")+
  stat_function(fun=spss.ff, colour="black")+
  #annotate(geom="text", x=0.75, y=0.17, label=str_wrap("Coexistence",
   #                                                    width = 20), size=20) +
 # annotate(geom="text", x=0.75, y=-0.17, label=str_wrap("Coexistence",
  #                                                      width = 20), size=20) +
  #annotate(geom="text", x=0.12, y=-0.15, label=str_wrap("Competitive exclusion",
  #                                                      width = 20), size=20) +
  #annotate(geom="text", x=0.12, y=0.15, label=str_wrap("Competitive exclusion",
  #                                                     width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  theme_custom_1()

Fig.4_transient_Ntype = ggplot(pre_ndfd_transient_Ntype,
                               aes(x=nd, y=lgfd,
                                   shape=N_type, color=transient,
                                   fill = transient)) +
  geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
  geom_point(size=10) + 
  labs(x = "nd", y = "lgfd") +
  scale_shape_manual(values=c(19,15)) +
  scale_color_manual(labels=c('N', 'N withholding'),
                     values=c("#00ba38", "#56b4e9"))+
  scale_fill_manual(labels=c('N', 'N withholding'),
                    values=c("#00ba38", "#56b4e9"))+
  scale_x_continuous(limits=c(0.7, 0.8)) +
  scale_y_continuous(limits=c(-0.1, 0.1)) +
  geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  #ggtitle('Grass-Legume')+
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black")+
  stat_function(fun=spss.ff, colour="black")+
  #annotate(geom="text", x=0.75, y=0.17, label=str_wrap("Coexistence",
  #                                                     width = 20), size=20) +
  #annotate(geom="text", x=0.75, y=-0.17, label=str_wrap("Coexistence",
  #                                                      width = 20), size=20) +
  #annotate(geom="text", x=0.12, y=-0.15, label=str_wrap("Competitive exclusion",
   #                                                     width = 20), size=20) +
  #annotate(geom="text", x=0.12, y=0.15, label=str_wrap("Competitive exclusion",
  #                                                     width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  theme_custom_1()



Fig.4 = ggarrange(r.n.trans, r.fg.transient1, Fig.4_transient_Ntype, Fig.4_transient_fg,
                  nrow = 2, ncol = 2, labels = c('a)', 'b)', 'c)', 'd)'),
                  font.label = list(size = 50, face = "bold", color ="black"))

ggsave('results analysing prior/Main_plot_20230426/Fig.4.svg',
       plot = Fig.4, 
       width = 110, height = 80, dpi = 600, units = 'cm',
       limitsize = F)




