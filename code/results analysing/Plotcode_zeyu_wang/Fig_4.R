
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
                                'N withholding')) +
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
                                'N withholding')) +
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
                                'N withholding')) +
    scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
    theme_custom())


#拼接 mpd,图大小用4.8*4.2
r.fg.trans = ggarrange(r.fg_1, r.fg_2, r.fg_3, widths=c(0.33, 0.33, 0.33), nrow = 1, ncol = 3)
r.fg.trans 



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
             aes(x = fg, y = predicted,
                 color = transient, fill = transient),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre.r.fg.trans,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = transient),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'Functional group', y = 'r') +
  scale_colour_manual('',labels=c('N addition',
                               'N withholding'),values=c("#00ba38", "#56b4e9"))+
  scale_fill_manual('',labels=c('N addition',
                                'N withholding'),values=c("#00ba38", "#56b4e9"))+
  #scale_y_continuous(limits = c(1.5, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.position = c(0.18,0.15),
        #legend.justification = c(0, 0),
        legend.text = element_text(size = 60),
        legend.box.background = element_rect(fill =NA ,color = 'white',linetype = 1, size = 1),
        legend.title = element_blank(),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0,color="black"),
        axis.text.y = element_text(angle = 0, vjust = 0.5,color="black"),
        axis.title.x = element_text(margin=margin(t=20),face = 'bold'),
        axis.title.y = element_text(margin=margin(t=20),face = 'bold'))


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

mod_fd_single = lm(lgfd ~ N_type + P + pH + fg_ij2,
                   data = inter_all_trans_clear)

mod_fd_single_ml = lmer(lgfd ~ N_type + P + pH + fg_ij2 + (1|sp_bio_pair),
                        data = inter_all_trans_clear, REML = F)
bbmle::AICtab(mod_fd_single, mod_fd_single_ml) ## choose the lme, the lower AIC
anova(mod_fd_single_ml, mod_fd_single) ## choose the lme, the lower deviance

mod_fd_single_reml = lmer(lgfd ~ N_type + P + pH + fg_ij2 + (1|sp_bio_pair),
                          data = inter_all_trans_clear, REML = T)

summary(mod_fd_single_reml)

### check mod_fd_single_reml model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_fd_single_reml),
     resid(mod_fd_single_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_fd_single_reml))
qqnorm(resid(mod_fd_single_reml))
performance::check_model(mod_fd_single_reml)
performance::check_model(mod_fd_single_reml)

##### Draw single-effects for fd 
pre_fd_n_type = as.data.frame(ggpredict(mod_fd_single_reml,
                                        terms=c("N_type"),
                                        type = 'fixed'))
colnames(pre_fd_n_type)[1] = 'treat'

pre_fd_p = as.data.frame(ggpredict(mod_fd_single_reml,
                                   terms=c("P"),
                                   type = 'fixed'))
colnames(pre_fd_p)[1] = 'treat'


v = c(3.6, 4.1, 4.6, 5.1, 5.6, 6.1, 6.6)
pre_fd_ph = as.data.frame(ggpredict(mod_fd_single_reml,
                                    terms=c("pH[v]"),
                                    type = 'fixed'))

colnames(pre_fd_ph)[1] = 'pH'
pre_fd_ph$pH = as.numeric(as.character(pre_fd_ph$pH))

##### Draw single factor plot
fd.N_type = ggplot()+
  geom_errorbar(data = pre_fd_n_type, mapping = aes(x = treat, ymin = conf.low,
                                                    ymax = conf.high),
                width = 0.1, linewidth = 2,color = CMYKtoRGB(0.84,0.67,0,0))+
  geom_jitter(data = inter_all_trans_clear,
              mapping = aes(x = N_type, y = (10^(inter_all_trans_clear$nd))),
              width = 0.35,shape = 20,stroke = 0,
              color = '#666666', size = 10, alpha = 0.05)+
  geom_violin(data = inter_all_trans_clear,
              mapping = aes(x = N_type, y = (10^(inter_all_trans_clear$nd))),
              width = 0.85,alpha = 0,size = 2,color = CMYKtoRGB(0.84,0.67,0,0))+
  labs(x = 'N type', y = expression("10"^"ND")) +
  scale_x_discrete(labels = c("Control",
                              expression("NH"["4"]^"+"),
                              expression("NO"["3"]^"-"))) +
  scale_y_continuous(limits = c(0, 10.5), breaks = seq(1, 10, 1)) +
  theme_custom()

fd.P = ggplot()+
  geom_errorbar(data = pre_fd_ph, mapping = aes(x = treat, ymin = conf.low,
                                                ymax = conf.high),
                width = 0.1, linewidth = 2,color = CMYKtoRGB(0.84,0.67,0,0))+
  geom_jitter(data = inter_all_trans_clear,
              mapping = aes(x = pH, y = (10^(inter_all_trans_clear$nd))),
              width = 0.35,shape = 20,stroke = 0,
              color = '#666666', size = 10, alpha = 0.05)+
  geom_violin(data = inter_all_trans_clear,
              mapping = aes(x = pH, y = (10^(inter_all_trans_clear$nd))),
              width = 0.85,alpha = 0,size = 2,color = CMYKtoRGB(0.84,0.67,0,0))+
  labs(x = 'pH', y = expression("10"^"ND")) +
  scale_y_continuous(limits = c(0, 10.5), breaks = seq(1, 10, 1)) +
  theme_custom()

fd.pH = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_fd_ph, aes(x = pH,
                                    y = predicted,
                                    ymin = conf.low,
                                    ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_fd_ph, 
            aes(x = pH,
                y = predicted), size = 2)+
  scale_x_reverse() +
  labs(x = 'Soil pH', y = expression("10"^"ND"))+
  theme_custom()


####### fd * fg ##########
mod_fd_forfg = lm(lgfd ~ transient + N_type + pH + ffg_ij1 +
                    transient:N_type + transient:ffg_ij1+ 
                    transient:pH,
                  data = inter_all_trans_clear_forfg)
summary(mod_fd_forfg)
mod_fd_forfg_ml = lmer(lgfd ~ transient + N_type + pH + ffg_ij1 +
                         transient:N_type + transient:ffg_ij1+ 
                         transient:pH + (1|sp_bio_i),
                       data = inter_all_trans_clear_forfg, REML = F)
bbmle::AICtab(mod_fd_forfg, mod_fd_forfg_ml) ## choose the lme, the lower AIC
anova(mod_fd_forfg_ml, mod_fd_forfg) ## choose the lme, the lower deviance

mod_fd_forfg_reml = lmer(lgfd ~ transient + N_type + pH + ffg_ij1 +
                           transient:N_type + transient:ffg_ij1+ 
                           transient:pH + (1|sp_bio_i),
                         data = inter_all_trans_clear_forfg, REML = T)

summary(mod_fd_forfg_reml)
r.squaredGLMM(mod_fd_forfg_reml)

grass_legume = inter_all_trans_clear_forfg %>% filter(fg_ij1 == 'Grass-Legume')
unique(grass_legume$treat)
plot(grass_legume$P, grass_legume$lgfd)

### check mod_fd_forfg_reml model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_fd_forfg_reml),
     resid(mod_fd_forfg_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_fd_forfg_reml))
qqnorm(resid(mod_fd_forfg_reml))
performance::check_model(mod_fd_forfg_reml)

## draw the effects
### draw mod_fd_forfg_reml model effects
#### Get the model predictive value
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

dd = insight::get_data(mod_fd_forfg_reml, source = "frame")

newdat_trans.fg = data.frame(transient = rep(unique(inter_all_trans_clear_s$transient),
                                             each = 6),
                           N_type = sort(unique(dd$N_type))[1],
                           pH = mean(dd$pH),
                           ffg_ij1 = rep(unique(inter_all_trans_clear_forfg$ffg_ij1),
                                         2)
)

pre.fd.trans.fg = predict_me(mod_fd_forfg_reml,
                                           newdata = newdat_trans.fg,
                                           terms = c('ffg_ij1', 'transient'))

newdat_trans.n = data.frame(transient = rep(sort(unique(inter_all_trans_clear_forfg$transient)),
                                             each = 2),
                             N_type = sort(unique(dd$N_type)),
                             pH = mean(dd$pH),
                             ffg_ij1 = sort(unique(inter_all_trans_clear_forfg$ffg_ij1))[1]
)
pre.fd.trans.n = predict_me(mod_fd_forfg_reml,
                             newdata = newdat_trans.n,
                             terms = c('N_type', 'transient'))
v = c(3.6, 5.1, 6.6)
ggpredict(mod_fd_forfg_reml, terms = c('pH[v]', 'transient'))
newdat_trans.pH = data.frame(transient = rep(sort(unique(inter_all_trans_clear_forfg$transient)),
                                            each = 3),
                            N_type = sort(unique(dd$N_type))[1],
                            pH = rep(v, 2),
                            ffg_ij1 = sort(unique(inter_all_trans_clear_forfg$ffg_ij1))[1]
)
pre.fd.trans.pH = predict_me(mod_fd_forfg_reml,
                            newdata = newdat_trans.pH,
                            terms = c('pH', 'transient'))
pre.fd.trans.pH$pH = as.factor(pre.fd.trans.pH$pH)

fd.trans.fg = ggplot() + 
  geom_point(data = pre.fd.trans.fg,
             aes(x = ffg_ij1, y = line,
                 color = transient, fill = transient),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre.fd.trans.fg,
                aes(x = ffg_ij1, ymin = conf.low,
                    ymax = conf.high, color = transient),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_colour_manual('N withholding', values = c(2, 3)) +
  scale_fill_manual('N withholding', values = c(2, 3)) +
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'log(fd)')+
  theme_longlabel()

fd.trans.n = ggplot() + 
  geom_point(data = pre.fd.trans.n,
             aes(x = transient, y = line,
                 color = N_type, fill = N_type),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre.fd.trans.n,
                aes(x = transient, ymin = conf.low,
                    ymax = conf.high, color = N_type),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_fill_manual('N type', values = c(2, 3)) +
  scale_colour_manual('N type', values = c(2, 3)) +
  scale_x_discrete() +
  labs(x = 'N withholding', y = 'log(fd)')+
  #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_custom_legend()

fd.trans.pH = ggplot() + 
  geom_point(data = pre.fd.trans.pH,
             aes(x = transient, y = line,
                 color = pH, fill = pH),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre.fd.trans.pH,
                aes(x = transient, ymin = conf.low,
                    ymax = conf.high, color = pH),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_fill_manual('pH', values = c(2, 3, 4)) +
  scale_colour_manual('pH', values = c(2, 3, 4)) +
  labs(x = 'N withholding', y = 'log(fd)')+
  #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_custom_legend()


####### fd * rank ##########
mod_fd_forrank = lm(lgfd ~ transient + N_type + pH + frank_status_ij +
                    transient:N_type + transient:frank_status_ij+ 
                    transient:pH,
                  data = inter_all_trans_clear_forrank)

summary(mod_fd_forrank)
mod_fd_forrank_ml = lmer(lgfd ~ transient + N_type + pH + frank_status_ij +
                         transient:N_type + transient:frank_status_ij+ 
                         transient:pH + (1|sp_bio_i),
                       data = inter_all_trans_clear_forrank, REML = F)
bbmle::AICtab(mod_fd_forrank, mod_fd_forrank_ml) ## choose the lme, the lower AIC
anova(mod_fd_forrank_ml, mod_fd_forrank) ## choose the lme, the lower deviance

mod_fd_forrank_reml = lmer(lgfd ~ transient + N_type + pH + frank_status_ij +
                           transient:N_type + transient:frank_status_ij+ 
                           transient:pH + (1|sp_bio_i),
                         data = inter_all_trans_clear_forrank, REML = T)

summary(mod_fd_forrank_reml)
r.squaredGLMM(mod_fd_forrank_reml)

### check mod_fd_forrank_reml model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_fd_forrank_reml),
     resid(mod_fd_forrank_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_fd_forrank_reml))
qqnorm(resid(mod_fd_forrank_reml))
performance::check_model(mod_fd_forrank_reml)

## draw the effects
### draw mod_fd_forrank_reml model effects
#### Get the model predictive value
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

dd = insight::get_data(mod_fd_forrank_reml, source = "frame")

newdat_trans.rank = data.frame(transient = rep(unique(inter_all_trans_clear_s$transient),
                                             each = 6),
                             N_type = sort(unique(dd$N_type))[1],
                             pH = mean(dd$pH),
                             frank_status_ij = rep(unique(inter_all_trans_clear_forrank$frank_status_ij),
                                           2)
)

pre.fd.trans.rank = predict_me(mod_fd_forrank_reml,
                             newdata = newdat_trans.rank,
                             terms = c('frank_status_ij', 'transient'))

fd.trans.rank = ggplot() + 
  geom_point(data = pre.fd.trans.rank,
             aes(x = frank_status_ij, y = line,
                 color = transient, fill = transient),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre.fd.trans.rank,
                aes(x = frank_status_ij, ymin = conf.low,
                    ymax = conf.high, color = transient),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_fill_manual('N withholding', values = c(2, 3))  +
  scale_colour_manual('N withholding', values = c(2, 3)) +
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'log(fd)')+
  #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_longlabel()

Fig.3_trans = ggarrange(r.fg.transient1, r.n.trans, r.pH.trans, r.rank.transient1,
                        fd.trans.fg, fd.trans.n, fd.trans.pH, fd.trans.rank,
                        nrow = 3, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                       'd)', 'e)', 'f)',
                                                       'g)', 'h)'
                        ),
                        font.label = list(size = 70,
                                          face = "plain",
                                          color ="black"))

ggsave('results analysing prior/Main_plot/Fig.3_trans.svg',
       plot = Fig.3_trans, 
       width = 140, height = 120, dpi = 600, units = 'cm',
       limitsize = F)


## intra_inter

inter_all_trans_clear_s_i = inter_all_trans_clear[!duplicated(inter_all_trans_clear[c("sp_bio_i", "plot")]),]
inter_all_trans_clear_s_j = inter_all_trans_clear[!duplicated(inter_all_trans_clear[c("sp_bio_j", "plot")]),]
inter_all_trans_clear_s1 = rbind(inter_all_trans_clear_s_i, inter_all_trans_clear_s_j)
inter_all_trans_clear_s1$intra_inter = c(inter_all_trans_clear_s_i$aii, inter_all_trans_clear_s_j$ajj)
inter_all_trans_clear_s1$sp_bio_ij = c(inter_all_trans_clear_s_i$sp_bio_i, inter_all_trans_clear_s_j$sp_bio_j)
inter_all_trans_clear_s1 = inter_all_trans_clear_s1[!duplicated(inter_all_trans_clear_s1[c("sp_bio_ij", "plot")]),]
inter_all_trans_clear_s1$log.intra_inter = log10(inter_all_trans_clear_s1$intra_inter)
inter_all_trans_clear_s1$Type = "aii"

inter_all_trans_clear_s2 = rbind(inter_all_trans_clear, inter_all_trans_clear)
inter_all_trans_clear_s2$intra_inter = c(inter_all_trans_clear$aij, inter_all_trans_clear$aji)
inter_all_trans_clear_s2$sp_bio_ij = c(inter_all_trans_clear$sp_bio_i, inter_all_trans_clear$sp_bio_j)
inter_all_trans_clear_s2$log.intra_inter = log10(inter_all_trans_clear_s2$intra_inter)
inter_all_trans_clear_s2$Type = "aij"

inter_all_trans_clear_s = rbind(inter_all_trans_clear_s1, inter_all_trans_clear_s2)
inter_all_trans_clear_s$fType = factor(inter_all_trans_clear_s$Type,
                                levels = c("aii", "aij"))
inter_all_trans_clear_s = inter_all_trans_clear_s %>% relocate(fType, .after = Type)
#ggplot(inter_all_trans_clear_s, aes(x=as.factor(transient), y=log(intra_inter), fill=Type)) + geom_boxplot()

#plot(log(intra_inter) ~ transient, data=inter_all_trans_clear_s)
#boxplot(log(intra_inter) ~ N_type, data=inter_all_trans_clear_s)
#plot(log(intra_inter) ~ pH, data=inter_all_trans_clear_s)
#boxplot(log(intra_inter) ~ fg_ij2, data=inter_all_trans_clear_s)

mod_intra_inter_all = lm(log(intra_inter) ~ transient * fType + pH,
                         data = inter_all_trans_clear_s)
#par(mfrow = c(2,2))
#plot(mod_intra_inter_all)

#summary(mod_intra_inter_all)
#drop1_me(mod_intra_inter_all, test="Chi")
#plot_model(mod_intra_inter_all, type="pred", terms=c("transient", "Type"))

intra_inter = ggplot(inter_all_trans_clear_s, aes(x=transient, y=log(intra_inter), fill=fType)) +
  geom_boxplot() +
  labs(x = 'N withholding', y = '', fill = c("Type")) +
  ylab(expression(paste(log[10], "(Competition)"))) +
  scale_y_continuous(limits=c(-5, -1), breaks = c(-5, -4, -3, -2, -1)) +
  scale_fill_manual(labels=c(expression("a"["ii"]), expression("a"["ij"])), values = c(2, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.text=element_text(size=70),
        legend.text.align = 0,
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        plot.margin = margin(1, 1, 1, 1, "cm"),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))



## aij

inter_all_trans_clear_s = rbind(inter_all_trans_clear, inter_all_trans_clear)
inter_all_trans_clear_s$aij = c(inter_all_trans_clear$aij, inter_all_trans_clear$aji)
inter_all_trans_clear_s$log.aij = log10(inter_all_trans_clear_s$aij)

nrow(inter_all_trans_clear_s)
str(inter_all_trans_clear_s)
#hist(inter_all_trans_clear_s$aij)
#hist(log(inter_all_trans_clear_s$aij))


mod_aij_all = lm(log.aij ~ transient + fN_type + pH + ffg_ij1 +
                   transient:fN_type + transient:ffg_ij1,
                 data = inter_all_trans_clear_s)
#par(mfrow = c(2,2))
#plot(mod_aij_all)
#summary(mod_aij_all)
#drop1_me(mod_aij_all, test="Chi")

aij.fg.transient = plot_model(mod_aij_all, type="pred",
                              terms=c("ffg_ij1", "transient"),
                              title="", show.legend=T,
                              legend.title="N WH",
                              jitter=0, dot.size=10,
                              show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
  scale_color_manual(labels=c(0, 1), values = c(2, 4)) +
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
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


Fig.4 = ggarrange(r.N_type.transient, r.fg.transient1, intra_inter, aij.fg.transient,
                  nrow = 2, ncol = 2, labels = c('a)', 'b)', 'c)', 'd)'),
                  font.label = list(size = 50, face = "bold", color ="black"))

ggsave('figures/Fig.4_newest.svg',
       plot = Fig.4, 
       width = 80, height = 80, dpi = 600, units = 'cm',
       limitsize = F)




