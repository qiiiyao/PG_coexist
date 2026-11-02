#### load packages
rm(list = ls())
library(dplyr)
library(ggpubr)
#library(sjPlot)
library(sjmisc)
library(ggplot2)
library(ggsignif)
library(ggeffects)
library(stringr)

source("D:/R projects/Park Grass/data preparation/data preparation for abcd_sp_rare_fg.R")
source("D:/R projects/Park Grass/data preparation/data preparation for longul_sp_rare_fg.R")

#### load data
setwd("D:/R projects/Park Grass/results analysing prior/数据分析_202309")

inter_all_merge_sp_clear = read.csv('D:/R projects/Park Grass/results analysing prior/merge_sp_results_analyzing/inter_all_merge_sp_clear.csv',
                                    header = T)
grass = unique((inter_all_merge_sp_clear %>% filter(fg_i == 'Grass'))$sp_bio_i)
grass = sapply(grass, function(x){x1 = str_split(x, '\\.')
                                  x2 = paste(paste(x1[[1]], collapse = '.+'), '.', sep = '')})
TRY_DATA = read.csv('D:/NutNet/code/trait collection/results/try_origin_5.csv', header = T)
pattern = 'Agr.cap.'
dd = data.frame()
for (i in 1:length(grass)) {
  dd1 = TRY_DATA %>% filter(grepl(grass[i], species))
  dd = rbind(dd1, dd)
}

inter_all_merge_sp_clear[inter_all_merge_sp_clear$N_type == 0,]$N_type = 'Control'
length(unique(inter_all_merge_sp_clear$sp_bio_j))
length(unique(inter_all_merge_sp_clear$sp_bio_pair))

#### Data transformation
# t/ha transform to g/m2
inter_all_merge_sp_clear$yield_cut1_trans = (inter_all_merge_sp_clear$yield_cut1)*100
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% 
                           relocate(yield_cut1_trans, .after = yield_cut1)

inter_all_merge_sp_clear$N_type = factor(inter_all_merge_sp_clear$N_type)
inter_all_merge_sp_clear$P = as.factor(inter_all_merge_sp_clear$P)
inter_all_merge_sp_clear$K = as.factor(inter_all_merge_sp_clear$K)
inter_all_merge_sp_clear$NaMg = as.factor(inter_all_merge_sp_clear$NaMg)
inter_all_merge_sp_clear$ffg_ij1 = factor(inter_all_merge_sp_clear$fg_ij1,
                                                  levels=c("Grass-Grass",
                                                           "Grass-Forb",
                                                           "Grass-Legume",
                                                           "Forb-Grass",
                                                           "Forb-Forb",
                                                           "Forb-Legume",
                                                           "Legume-Grass",
                                                           "Legume-Forb",
                                                           "Legume-Legume"))
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% 
                           relocate(ffg_ij1,
                                    .after = fg_ij1)

inter_all_merge_sp_clear$ffg_ji1 = factor(inter_all_merge_sp_clear$fg_ji1,
                                                  levels=c("Grass-Grass",
                                                           "Grass-Forb",
                                                           "Grass-Legume",
                                                           "Forb-Grass",
                                                           "Forb-Forb",
                                                           "Forb-Legume",
                                                           "Legume-Grass",
                                                           "Legume-Forb",
                                                           "Legume-Legume"))

inter_all_merge_sp_clear = inter_all_merge_sp_clear %>%
                           relocate(ffg_ji1,
                                    .after = fg_ji1)

inter_all_merge_sp_clear$ffg_ij2 = factor(inter_all_merge_sp_clear$fg_ij2,
                                                  levels=c("Grass-Grass",
                                                           "Grass-Forb",
                                                           "Grass-Legume",
                                                           "Forb-Forb",
                                                           "Forb-Legume",
                                                           "Legume-Legume"))
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>%
                           relocate(ffg_ij2, .after = fg_ij2)

unique(inter_all_merge_sp_clear$rank_status_ij)
inter_all_merge_sp_clear$frank_status_ij = factor(inter_all_merge_sp_clear$rank_status_ij,
                                          levels=c("dominant-dominant",
                                                   "dominant-common",
                                                   "dominant-rare",
                                                   "common-dominant",
                                                   "common-common",
                                                   "common-rare",
                                                   "rare-dominant",
                                                   "rare-common",
                                                   "rare-rare"))
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% relocate(frank_status_ij,
                                                                 .after = rank_status_ij)

inter_all_merge_sp_clear$frank_status_ij1 = factor(inter_all_merge_sp_clear$rank_status_ij1,
                                          levels=c("dominant-dominant",
                                                   "dominant-common",
                                                   "dominant-rare",
                                                   "common-rare",
                                                   "common-common",
                                                   "rare-rare"))
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>%
                           relocate(frank_status_ij1,
                                    .after = rank_status_ij1)

inter_all_merge_sp_clear$log.aii = log10(inter_all_merge_sp_clear$aii)
inter_all_merge_sp_clear$log.aij = log10(inter_all_merge_sp_clear$aij)

#### get the abs value of lgfd
inter_all_merge_sp_clear$ablgfd = inter_all_merge_sp_clear$lgfd
inter_all_merge_sp_clear$ablgfd[inter_all_merge_sp_clear$ablgfd < 0] = inter_all_merge_sp_clear$ablgfd[inter_all_merge_sp_clear$ablgfd < 0]*-1

inter_all_merge_sp_clear$diff_nf= inter_all_merge_sp_clear$nd-inter_all_merge_sp_clear$ablgfd 

nrow(inter_all_merge_sp_clear)
str(inter_all_merge_sp_clear)

#### split the data to single-direction function group by FD
#inter_all_merge_sp_clear_half1 = inter_all_merge_sp_clear %>%
#  group_by(sp_bio_pair) %>%
 # filter(fd[1] > 1)

#inter_all_merge_sp_clear_half2 = inter_all_merge_sp_clear %>%
 # group_by(sp_bio_pair) %>%
 # filter(fd[1] < 1)
save(inter_all_merge_sp_clear,
     file = 'results analysing prior/Plot_code_2023_11/inter_all_merge_sp_clear.rdata')

#### Community level #####
### r
source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')
library(lme4)
library(lmerTest)
library(ggeffects)
library(MuMIn)
library(ggplot2)
unique(inter_all_merge_sp_clear$rank_status_i)
inter_all_merge_sp_clear_s = inter_all_merge_sp_clear %>%
                             group_by(N_type, N_amount, dim, P,
                                      K, NaMg, pH,
                                      fg_i, rank_status_i,
                                      plot, sp_bio_i) %>%
                             summarise_at(vars('r_i'),
                                          mean, na.rm = T)

unique(inter_all_merge_sp_clear_s$rank_status_i)

inter_all_merge_sp_clear_s$sqrt.r_i = sqrt(inter_all_merge_sp_clear_s$r_i)
inter_all_merge_sp_clear_s$fg_i = factor(inter_all_merge_sp_clear_s$fg_i, levels = c('Grass',
                                                                                     'Forb',
                                                                                     'Legume'))
inter_all_merge_sp_clear_s$rank_status_i = as.factor(inter_all_merge_sp_clear_s$rank_status_i)
plot(inter_all_merge_sp_clear_s$r_i)


## modelling
### model selection
inter_all_merge_sp_clear_s$N_amount_s = scale(inter_all_merge_sp_clear_s$N_amount)
inter_all_merge_sp_clear_s$pH_s = scale(inter_all_merge_sp_clear_s$pH)
inter_all_merge_sp_clear_s$dim_s = scale(as.numeric(inter_all_merge_sp_clear_s$dim))

### Calculate the sd(N_amount ~ N_type) to replace the N_amount to
# solve the collinearity problem
N_amount_resd = residuals(lm(N_amount~N_type, data = inter_all_merge_sp_clear_s))

model.average.std = dredge(lmer(r_i ~ dim + N_amount_resd*N_type +
                                 P + pH + fg_i + K + NaMg +
                                 (1|sp_bio_i),
                               data = inter_all_merge_sp_clear_s, REML = T,
                               na.action=na.fail)) %>%  #参数na.action=na.fail必须要，默认的=na.omit,dredge()不认！😔
  model.avg() #model.avg(subset=delta<2)不推荐?，因为delta大的weight会小，不会太影响整体结果，全部纳入更好些?斯幸峰blog
summary(model.average.std)
summary(model.average.std)$coefmat.full
sw(model.average.std)

car::vif(lmer(r_i ~ N_amount + N_type + P + pH + (1|sp_bio_i),
              data = inter_all_merge_sp_clear_s, REML = T,na.action=na.fail))
## vif = 5 can also be accepted, but the effect of N_type is nonsignificant,
## it's make no sense.
summary(lmer(r_i ~ N_amount + N_type + P + pH + (1|sp_bio_i),
             data = inter_all_merge_sp_clear_s, REML = T,na.action=na.fail))

car::vif(
  lmer(r_i ~ N_amount_resd + N_type + P + pH + (1|sp_bio_i),
       data = inter_all_merge_sp_clear_s, REML = T,na.action=na.fail))
## using residual replacement methods can solve the problem of vif and both N type
## and N amount are significant

mod_r_i_single_lm = lm(r_i ~ N_amount_resd + N_type + P + pH
                               + fg_i + rank_status_i,
                               data = inter_all_merge_sp_clear_s)

mod_r_i_single_lme_reml = lmer(r_i ~ N_amount_resd+N_type + P + pH
                               + (1|sp_bio_i),
                             data = inter_all_merge_sp_clear_s, REML = T)
anova(mod_r_i_single_lme_reml, mod_r_i_single_lm)
lrt_test = drop1_me(mod_r_i_single_lme_reml, test = 'Chisq')

## check model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_r_i_single_lme_reml),
     resid(mod_r_i_single_lme_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_r_i_single_lme_reml))
qqnorm(resid(mod_r_i_single_lme_reml))
qqline(resid(mod_r_i_single_lme_reml))
#performance::check_model(mod_r_i_single_lme_reml)

#summary(mod_r_i_all_lme, ddf = 'Kenward-Roger') ## no difference between LRT and Kenward-Roger
summary(mod_r_i_single_lme_reml)
anova(mod_r_i_single_lme_reml)
r.squaredGLMM(mod_r_i_single_lme_reml)

qqnorm(resid(mod_r_i_single_lme_reml))

plot(mod_r_i_single_lme_reml)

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

mod_r_i_single_lme_P_pre = ggpredict(mod_r_i_single_lme_reml,
                                      type = 'fixed', terms = 'P')
library(ggplot2)


##### Draw single factor plot
inter_all_merge_sp_clear_s_N_type1 = inter_all_merge_sp_clear_s %>% 
                                     filter(N_type %in% c('Control','NH4'))
inter_all_merge_sp_clear_s_N_type2 = inter_all_merge_sp_clear_s %>% 
                                     filter(N_type %in% c('Control','NO3'))
inter_all_merge_sp_clear_s_N_type_all = cbind(rbind(inter_all_merge_sp_clear_s_N_type1,
                                              inter_all_merge_sp_clear_s_N_type2),
                                              N_type_al = c(rep('NH4',
                                                                nrow(inter_all_merge_sp_clear_s_N_type1)),
                                                            rep('NO3',
                                                                nrow(inter_all_merge_sp_clear_s_N_type2))))
r.N_type_1 = ggplot()+
  geom_jitter(data = inter_all_merge_sp_clear_s_N_type1,
              mapping = aes(x = N_type, y = r_i,
                            color = N_type),
              width = 0.35,shape = 20,stroke = 0, size = 10,
              alpha = 0.15)+
  geom_violin(data = inter_all_merge_sp_clear_s_N_type1,
              mapping = aes(x = N_type, y = r_i,
                            color = N_type),
              width = 0.85,alpha = 0,size = 2)+
  geom_point(data = mod_r_i_single_lme_N_type_pre[c(1,2),],
             mapping = aes(x = x, y = predicted),
             size=10,  shape = 21,
             color = '#999999', fill= '#999999')+
  geom_errorbar(data = mod_r_i_single_lme_N_type_pre[c(1,2),],
                mapping = aes(x = x, ymin = conf.low, ymax = conf.high),
                width = 0.1, linewidth = 2, color = '#999999')+
  geom_segment(data = mod_r_i_single_lme_N_type_pre[c(1,2),],
            mapping = aes(x = x, y = predicted, 
                          xend = lag(x), yend = lag(predicted)),
            color = 'black', linewidth = 2)+
  scale_color_manual(values = c("#00ba38", "#56b4e9"))+
  annotate("text", x = 1.5, y = 4.5,
           label = paste("p", '< 0.001', "***"), size = 25)+
  labs(x = NULL, y = 'r') +
  scale_x_discrete(labels = c("Control",
               expression("NH"["4"]^"+"))) +
  scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
  theme(panel.background = element_rect(fill = 'white',color = 'black',size = 0.5),
        panel.grid = element_blank(),
        legend.position = 'none',
        plot.margin = unit(c(0.4,0,0,0.6),units="lines"),
        plot.background = element_blank(),
        text = element_text(size = 80),
        axis.ticks = element_line(size = 0.3),
        axis.ticks.length = unit(-0.15,'lines'),
        axis.title.y = element_text(margin = margin(0,3,0,0),color = '#000000',face = 'bold'),
        axis.title.x = element_text(margin = margin(5,0,0,0),color = '#000000',face = 'bold'),
        axis.text.y = element_text(margin = margin(0,3,0,0),color = '#000000'),
        axis.text.x = element_text(margin = margin(5,0,0,0),color = '#000000'))

r.N_type_2 = ggplot()+
  geom_jitter(data = inter_all_merge_sp_clear_s_N_type2,
              mapping = aes(x = N_type, y = r_i, color = N_type),
              width = 0.35,shape = 20,stroke = 0, size = 10,
              alpha = 0.15)+
  geom_violin(data = inter_all_merge_sp_clear_s_N_type2,
              mapping = aes(x = N_type, y = r_i, color = N_type),
              width = 0.85,alpha = 0,size = 2)+
  geom_point(data = mod_r_i_single_lme_N_type_pre[c(1,3),],
             mapping = aes(x = x, y = predicted),
             size=10, color = '#999999', fill= '#999999', shape = 21)+
  geom_errorbar(data = mod_r_i_single_lme_N_type_pre[c(1,3),],
                mapping = aes(x = x, ymin = conf.low, ymax = conf.high),
                width = 0.1, linewidth = 2, color = '#999999')+
  scale_color_manual(values = c("#00ba38", "#e69f00"))+
  labs(x = NULL, y = NULL) +
  geom_segment(data = mod_r_i_single_lme_N_type_pre[c(1,3),],
               mapping = aes(x = x, y = predicted, 
                             xend = lag(x), yend = lag(predicted)),
               color = 'black', linewidth = 2)+
  annotate("text", x = 1.5, y = 4.5,
           label = paste("p", '< 0.001', "***"), size = 25)+
  scale_x_discrete(labels = c("Control",
                              expression("NO"["3"]^"-"))) +
  scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
  theme(panel.background = element_rect(fill = 'white',color = 'black',size = 0.5),
        panel.grid = element_blank(),
        legend.position = 'none',
        plot.margin = unit(c(0.4,8,0.8,0.1),units="lines"),
        plot.background = element_blank(),
        text = element_text(size = 80),
        axis.ticks = element_line(size = 0.3),
        axis.ticks.length = unit(-0.15,'lines'),
        axis.title.y = element_text(margin = margin(0,3,0,0),color = '#000000',face = 'bold'),
        axis.title.x = element_text(margin = margin(5,0,0,0),color = '#000000',face = 'bold'),
        axis.text.y = element_blank(),
        axis.text.x = element_text(margin = margin(5,0,0,0),color = '#000000'))


#拼接 mpd,图大小用4.8*4.2
r.N_type = ggarrange(r.N_type_1, r.N_type_2, widths=c(0.5,0.5))
r.N_type 

### Do not split N_type
(r.N_type = ggplot()+
  geom_jitter(data = inter_all_merge_sp_clear_s, mapping = aes(x = N_type,
                                                               y = r_i,
                                                               color = N_type),
              width = 0.35,shape = 21,stroke = 4, size = 30,
              alpha = 0.15)+
  geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = N_type,
                                                               y = r_i,
                                                               color = N_type),
              width = 1.1,alpha = 0,size = 3)+
  scale_color_manual(values = c("#00ba38", "#56b4e9","#e69f00"))+
  geom_pointrange(data = mod_r_i_single_lme_N_type_pre, mapping = aes(x = x, y = predicted,
                                                                    ymin = conf.low,
                                                                    ymax = conf.high),
                  fatten = 50,
                linewidth = 10, color = 'red')+
  geom_segment(data = mod_r_i_single_lme_N_type_pre[c(1,2),],
                 mapping = aes(x = x, y = predicted, 
                               xend = lag(x), yend = lag(predicted)),
                 color = 'black', linewidth = 4)+
  geom_segment(data = mod_r_i_single_lme_N_type_pre[c(1,3),],
                 mapping = aes(x = x, y = predicted, 
                               xend = lag(x), yend = lag(predicted)),
                 color = 'black', linewidth = 4)+
  labs(x = 'N type', y = 'r') +
  annotate("text", x = 2, y = 4.5,
           label = paste("LRT = 264.80, p", '< 0.001', "***"), size = 25)+
  scale_x_discrete(labels = c("Control",
                              expression("NH"["4"]^"+"),
                              expression("NO"["3"]^"-"))) +
  scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
  theme_custom())

(r.N_amount = ggplot()+
  geom_jitter(data = inter_all_merge_sp_clear_s,
              mapping = aes(x = N_amount, y = r_i),
              width = 8,shape = 21,stroke = 4,color = '#666666', size = 30,
              alpha = 0.15)+
  geom_line(data = mod_r_i_single_lme_N_amount_pre,
            mapping = aes(x = x, y = predicted),size = 4,color = CMYKtoRGB(0.84,0.67,0,0))+
  geom_ribbon(data = mod_r_i_single_lme_N_amount_pre,
              aes(x = x, ymin = conf.low, ymax = conf.high),
              fill = CMYKtoRGB(0.84,0.67,0,0), alpha = 0.3) + # CI ribbon 
  annotate("text", x = 75, y = 4.5, label = paste("LRT = 71.94, p",
                                                '< 0.001', "***"), size = 25)+
  labs(x = 'N amount (kg/ha/year)', y = '')+
  scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
  theme_custom())

(r.P = ggplot()+
  geom_jitter(data = inter_all_merge_sp_clear_s, mapping = aes(x = P, y = r_i,
                                                               color = P,),
              width = 0.35,shape = 21,stroke = 4, size = 30, alpha = 0.15)+
  geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = P, y = r_i,
                                                               color = P,),
              width = 0.85,alpha = 0,size = 3)+
  scale_color_manual(values = c("#00ba38", "#9e4f97"))+
    geom_pointrange(data = mod_r_i_single_lme_P_pre, mapping = aes(x = x, y = predicted,
                                                                        ymin = conf.low,
                                                                        ymax = conf.high),
                    fatten = 50,
                    linewidth = 10, color = 'red')+
  geom_segment(data = mod_r_i_single_lme_P_pre,
               mapping = aes(x = x, y = predicted, 
                             xend = lag(x), yend = lag(predicted)),
               color = 'black', linewidth = 4)+
  
  annotate("text", x = 1.5, y = 4.5, label = paste("LRT = 7.65, p",
                                                 '= 0.006', "**"), size = 25)+
  labs(x = 'P', y = NULL) +
  scale_x_discrete(labels = c("Control",
                              "P")) +
  scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
  theme_custom())

(r.pH = ggplot()+
  geom_point(inter_all_merge_sp_clear_s, mapping = aes(x = pH, y = r_i),
             shape = 21,stroke = 4,color = '#666666', size = 30,  alpha = 0.4)+
  geom_line(data = mod_r_i_single_lme_pH_pre,
            mapping = aes(x = x, y = predicted),size = 4,color = CMYKtoRGB(0.84,0.67,0,0))+
  geom_ribbon(data = mod_r_i_single_lme_pH_pre,
              aes(x = x, ymin = conf.low, ymax = conf.high),
              fill = CMYKtoRGB(0.84,0.67,0,0), alpha = 0.3) + # CI ribbon 
  annotate("text", x = 5, y = 4.5, label = paste("LRT = 733.79, p",
                                               '< 0.001', "***"), size = 25)+
    labs(x = 'Soil pH', y = 'r')+
  scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
  scale_x_reverse() +
  theme_custom())



####################### All factors #############################
############1.Don't merge NH4 and NO3!
### Build the model for interaction between fertilization and rank_status
unique(inter_all_merge_sp_clear_s$rank_status_i)
mrg.forrank = lmer(r_i ~ N_amount_resd + N_type + P + pH + rank_status_i+
                     N_amount_resd:rank_status_i+
                     N_type:rank_status_i + P:rank_status_i + pH:rank_status_i
                   +(1|sp_bio_i),
                   data = inter_all_merge_sp_clear_s,
                   REML = F) 
summary(mrg.forrank)

mrg.forrank_1 = lm(r_i ~ N_amount_resd + N_type + P + pH + rank_status_i+
                     N_amount_resd:rank_status_i+
                     N_type:rank_status_i + P:rank_status_i + pH:rank_status_i,
                   data = inter_all_merge_sp_clear_s) 
summary(mrg.forrank_1)


bbmle::AICtab(mrg.forrank, mrg.forrank_1) ## choose the lmer, the lower AIC (even negative)
anova(mrg.forrank, mrg.forrank_1) ## choose the lmer, the lower devience (even negative)

mrg.forrank_reml = lmer(r_i ~ N_amount_resd + N_type + P + pH + rank_status_i+
                          N_amount_resd:rank_status_i+
                          N_type:rank_status_i + P:rank_status_i +
                          pH:rank_status_i + (1|sp_bio_i),
                        data = inter_all_merge_sp_clear_s,
                        REML = T)

summary(mrg.forrank_reml)

#drop1(mrg.forrank_reml,
#      scope = c('N:rank_status_i', 'P:rank_status_i',
#                'pH:rank_status_i'),
#      test = 'Chi')

### Check mrg.forrank_reml model Linearity&Independence&Normality and Equal variances,
### it's ok!
par(mfrow = c(2,2))
plot(fitted(mrg.forrank_reml),
     resid(mrg.forrank_reml, type = "pearson"),
     col = "blue")
hist(resid(mrg.forrank_reml))
qqnorm(resid(mrg.forrank_reml))
performance::check_model(mrg.forrank_reml)

### draw mrg.forrank_reml model effects

pre_mod_rank_status_N = as.data.frame(ggpredict(mrg.forrank_reml,
                                                terms=c("rank_status_i",
                                                        "N_type"),
                                                type = 'fixed'))
colnames(pre_mod_rank_status_N)[6] = 'treat'

pre_mod_rank_status_P = as.data.frame(ggpredict(mrg.forrank_reml,
                                                terms=c("rank_status_i",
                                                        "P"), type = 'fixed'))
pre_mod_rank_status_P$treat = NA
pre_mod_rank_status_P[pre_mod_rank_status_P$group == 0,]$treat = 'Control'
pre_mod_rank_status_P[pre_mod_rank_status_P$group == 1,]$treat = 'P'

v = c(3.6, 4.1, 4.6, 5.1, 5.6, 6.1, 6.6)
pre_mod_rank_status_pH = as.data.frame(ggpredict(mrg.forrank_reml,
                                                 terms=c("rank_status_i",
                                                         "pH[v]"),
                                                 type = 'fixed'))
colnames(pre_mod_rank_status_pH)[6] = 'pH'
colnames(pre_mod_rank_status_pH)[1] = 'Rank_status'
pre_mod_rank_status_pH$pH = as.numeric(as.character(pre_mod_rank_status_pH$pH))


r.rank.N = ggplot() + 
  geom_point(data = pre_mod_rank_status_N,
             mapping = aes(x = x, y = predicted, color = treat,
                           fill = treat),
             size=15, shape=21, 
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_mod_rank_status_N,
                aes(x = x, ymin = conf.low,
                    ymax = conf.high, color = treat),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Rank_status', y = 'r')+
  scale_y_continuous(limits = c(2, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 0.1, vjust = 0.1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

r.rank.P = ggplot() + 
  geom_point(data = pre_mod_rank_status_P,
             mapping = aes(x = x, y = predicted, color = treat,
                           fill = treat),
             size=15, shape=21, 
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_mod_rank_status_P,
                aes(x = x, ymin = conf.low,
                    ymax = conf.high, color = treat),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Rank_status', y = 'r')+
  scale_y_continuous(limits = c(2, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 0.1, vjust = 0.1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


r.rank.pH = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_mod_rank_status_pH, aes(x = pH,
                                                 y = predicted,
                                                 ymin = conf.low,
                                                 ymax = conf.high, 
                                                 color = Rank_status, fill = Rank_status),
              alpha = .15) +
  geom_line(data = pre_mod_rank_status_pH, 
            aes(x = pH,
                y = predicted,
                color = Rank_status), size = 2)+
  scale_x_reverse() +
  labs(x = 'Soil pH', y = '')+
  scale_x_continuous(limits = c(3.5, 7), breaks = c(3.5,
                                                    4.5,
                                                    5.5,
                                                    6.5)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-5,'cm'),
        axis.ticks.length.x = unit(-5,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

##### Build the model for interaction between fertilize and Functional groups #####
mrg.forfg = lmer(r_i ~ N_amount_resd + N_type + P + pH + fg_i+
                   N_amount_resd:fg_i+
                   N_type:fg_i + P:fg_i + pH:fg_i
                 +(1|sp_bio_i),
                 data = inter_all_merge_sp_clear_s,
                 REML = F) 
summary(mrg.forfg)

mrg.forfg_1 = lm(r_i ~ N_amount_resd + N_type + P + pH + fg_i+
                   N_amount_resd:fg_i+
                   N_type:fg_i + P:fg_i + pH:fg_i,
                 data = inter_all_merge_sp_clear_s) 
summary(mrg.forfg_1)


#bbmle::AICtab(mrg.forfg, mrg.forfg_1) ## choose the lmer, the lower AIC (even negative)
anova(mrg.forfg, mrg.forfg_1) ## choose the lmer, the lower devience (even negative)

mrg.forfg_reml = lmer(r_i ~ N_amount_resd + N_type + P + pH + fg_i+
                        N_amount_resd:fg_i+
                        N_type:fg_i + P:fg_i + pH:fg_i
                      +(1|sp_bio_i),
                      data = inter_all_merge_sp_clear_s,
                      REML = T)

summary(mrg.forfg_reml)
drop1_me(mrg.forfg_reml, test = 'Chisq')

### Check mrg.forfg_reml model Linearity&Independence&Normality and Equal variances,
### it's ok!
par(mfrow = c(2,2))
plot(fitted(mrg.forfg_reml),
     resid(mrg.forfg_reml, type = "pearson"),
     col = "blue")
hist(resid(mrg.forfg_reml))
qqnorm(resid(mrg.forfg_reml))
#performance::check_model(mrg.forfg_reml)

######## draw mrg.forfg_reml model effects
v = c(0, 48, 96, 148)
pre_mod_fg_N_amount = as.data.frame(ggpredict(mrg.forfg_reml,
                                            terms=c("fg_i", "N_amount_resd[v]"),
                                            type = 'fixed'))
colnames(pre_mod_fg_N_amount)[6] = 'treat'

pre_mod_fg_N_type = as.data.frame(ggpredict(mrg.forfg_reml,
                                       terms=c("fg_i", "N_type"),
                                       type = 'fixed'))
colnames(pre_mod_fg_N_type)[6] = 'treat'

pre_mod_fg_P = as.data.frame(ggpredict(mrg.forfg_reml,
                                       terms=c("fg_i","P"),
                                       type = 'fixed'))
colnames(pre_mod_fg_P)[6] = 'treat'
min(inter_all_merge_sp_clear_s$pH)
max(inter_all_merge_sp_clear_s$pH)
v = seq(min(inter_all_merge_sp_clear_s$pH), max(inter_all_merge_sp_clear_s$pH),
        length.out = 10)
pre_mod_fg_pH = as.data.frame(ggpredict(mrg.forfg_reml,
                                        terms=c("fg_i", "pH[v]"),
                                        type = 'fixed'))
colnames(pre_mod_fg_pH)[6] = 'pH'
colnames(pre_mod_fg_pH)[1] = 'fg'
pre_mod_fg_pH$pH = as.numeric(as.character(pre_mod_fg_pH$pH))

r.fg.N_amount = ggplot() +  
  geom_point(data = pre_mod_fg_N_amount,
             mapping = aes(x = x, y = predicted, color = treat,
                           fill = treat),
             size=15, shape=21, 
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_mod_fg_N_amount,
                aes(x = x, ymin = conf.low,
                    ymax = conf.high, color = treat),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'r')+
  #scale_y_continuous(limits = c(1.5, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

r.fg.N_type = ggplot() +  
         geom_point(data = pre_mod_fg_N_type,
                    mapping = aes(x = x, y = predicted, color = treat,
                                  fill = treat),
                    size=15, shape=21, 
                     position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_mod_fg_N_type,
                aes(x = x, ymin = conf.low,
                    ymax = conf.high, color = treat),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'r')+
  #scale_y_continuous(limits = c(1.5, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-5,'cm'),
        axis.ticks.length.x = unit(-5,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


r.fg.P = ggplot() + 
  geom_point(data = pre_mod_fg_P,
              mapping = aes(x = x, y = predicted, color = treat,
                            fill = treat),
                            size=15, shape=21, 
                            position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_mod_fg_P,
                aes(x = x, ymin = conf.low,
                    ymax = conf.high, color = treat),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'r')+
  #scale_y_continuous(limits = c(2, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-2,'cm'),
        axis.ticks.length.x = unit(-2,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

(r.fg.pH = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_point(data = inter_all_merge_sp_clear_s, aes(x = pH,
                                        y = r_i, 
                                        color = fg_i),
             size = 30,  alpha = 0.4, stroke = 4, shape = 21)+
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
  scale_y_continuous(limits = c(0.5, 4.5), breaks = c(1, 2, 3, 4)) +
  labs(x = 'Soil pH', y = NULL)+
  annotate("text", x = 5, y = 4.5, label = paste("LRT = 13.76, p =", '0.001', "**"),
           size = 25)+
  guides(colour = guide_legend(title='Functional group',
                             override.aes = list(size = 0.5),
                             title.theme = element_text(size = 70,
                                                        face = 'bold')),
         fill = guide_legend(title='Functional group',
                             override.aes = list(size = 0.5))) +
  theme_custom() + 
  theme(legend.position = c(0.8, 0.8)))

#### Fig.2 ####
library(ggpubr)
Fig.2_N_type = ggarrange(r.N_type, r.P, r.pH,
                         r.rank.N, r.rank.P, r.rank.pH,
                         r.fg.N, r.fg.P, r.fg.pH,
                         nrow = 3, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                        'd)', 'e)', 'f)',
                                                        'g)', 'h)', 'i)'
                         ),
                         font.label = list(size = 70,
                                           face = "plain",
                                           color ="black"))
ggsave('results analysing prior/Main_plot/Fig.2_N_type.svg',
       plot = Fig.2_N_type, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

library(cowplot)
Fig.2_N_type_2 = ggdraw() +
  draw_plot(r.N_type, 0, .49, .33, .49) +
  draw_plot(r.N_amount, .33, .5, .33, .48) +
  draw_plot(r.P, .67, .5, .33, .48) +
  draw_plot(r.pH, 0, 0, .48, .48) +
  draw_plot(r.fg.pH, .51, 0, .49, .48) +
  draw_plot_label(c("a)", "b)", "c)", "d)", "e)"),
                  c(0, 0.34, 0.66, 0, 0.49),
                  c(0.98, 0.98, 0.98, 0.48, 0.48),
                  size = 60)

ggsave('results analysing prior/Main_plot_202309/Fig.2_N_type_2.svg',
       plot = Fig.2_N_type_2, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('results analysing prior/Main_plot_202309/r.fg.pH.svg',
       plot = r.fg.pH, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

############ 2. merge NH4 and NO3 to get the factor: N! #########
inter_all_merge_sp_clear_s$N = 1
inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$N_type == 0,]$N = 0
inter_all_merge_sp_clear_s$N = as.factor(inter_all_merge_sp_clear_s$N)
str(inter_all_merge_sp_clear_s)

### Build the model for interaction between fertilize and rank_status
mrg.forrank = lmer(r_i ~ N + P + pH + rank_status_i + 
                 N:rank_status_i + P:rank_status_i + pH:rank_status_i
                 +(1|sp_bio_i),
                 data = inter_all_merge_sp_clear_s,
                 REML = F) 
summary(mrg.forrank)

mrg.forrank_1 = lm(r_i ~ N + P + pH + rank_status_i + 
                     N:rank_status_i + P:rank_status_i + pH:rank_status_i,
                   data = inter_all_merge_sp_clear_s) 
summary(mrg.forrank_1)


bbmle::AICtab(mrg.forrank, mrg.forrank_1) ## choose the lmer, the lower AIC (even negative)
anova(mrg.forfg, mrg.forrank_1) ## choose the lmer, the lower devience (even negative)

mrg.forrank_reml = lmer(r_i ~ N + P + pH + rank_status_i + 
                          N:rank_status_i + P:rank_status_i + pH:rank_status_i
                        +(1|sp_bio_i),
                        data = inter_all_merge_sp_clear_s,
                        REML = T)

summary(mrg.forrank_reml)

drop1(mrg.forrank_reml,
         scope = c('N:rank_status_i', 'P:rank_status_i',
                   'pH:rank_status_i'),
         test = 'Chi')

## check mrg.forrank_reml model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mrg.forrank_reml),
     resid(mrg.forrank_reml, type = "pearson"),
     col = "blue")
hist(resid(mrg.forrank_reml))
qqnorm(resid(mrg.forrank_reml))
performance::check_model(mrg.forrank_reml)
performance::check_model(mrg.forrank_reml)

### draw mrg.forrank_reml model effects

pre_mod_rank_status_N = as.data.frame(ggpredict(mrg.forrank_reml, terms=c("rank_status_i", "N"), type = 'fixed'))
pre_mod_rank_status_N$treat = NA
pre_mod_rank_status_N[pre_mod_rank_status_N$group == 0,]$treat = 'Control'
pre_mod_rank_status_N[pre_mod_rank_status_N$group == 1,]$treat = 'N'

pre_mod_rank_status_P = as.data.frame(ggpredict(mrg.forrank_reml, terms=c("rank_status_i", "P"), type = 'fixed'))
pre_mod_rank_status_P$treat = NA
pre_mod_rank_status_P[pre_mod_rank_status_P$group == 0,]$treat = 'Control'
pre_mod_rank_status_P[pre_mod_rank_status_P$group == 1,]$treat = 'P'

v = c(3.6, 4.1, 4.6, 5.1, 5.6, 6.1, 6.6)
pre_mod_rank_status_pH = as.data.frame(ggpredict(mrg.forrank_reml, terms=c("rank_status_i", "pH[v]"), type = 'fixed'))
pre_mod_rank_status_pH$pH = as.numeric(as.character(pre_mod_rank_status_pH$pH))
colnames(pre_mod_rank_status_pH)[6] = 'pH'
colnames(pre_mod_rank_status_pH)[1] = 'Rank_status'

r.rank.N = ggplot() + 
         geom_errorbar(data = pre_mod_rank_status_N,
                       aes(x = x, ymin = conf.low,
                           ymax = conf.high, color = treat),
                       width = 0.4,linewidth = 2,
                       position = "dodge")+
  scale_x_discrete() +
  labs(x = 'Rank_status', y = 'r')+
  scale_y_continuous(limits = c(2, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 0.1, vjust = 0.1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

r.rank.P = ggplot() + 
  geom_errorbar(data = pre_mod_rank_status_P,
                aes(x = x, ymin = conf.low,
                    ymax = conf.high, color = treat),
                width = 0.4,linewidth = 2,
                position = "dodge")+
  scale_x_discrete() +
  labs(x = 'Rank_status', y = 'r')+
  scale_y_continuous(limits = c(2, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 0.1, vjust = 0.1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


r.rank.pH = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_mod_rank_status_pH, aes(x = pH,
                                                 y = predicted,
                                                 ymin = conf.low,
                                                 ymax = conf.high, 
                                     color = Rank_status, fill = Rank_status),
              alpha = .15) +
  geom_line(data = pre_mod_rank_status_pH, 
            aes(x = pH,
                y = predicted,
                color = Rank_status), size = 2)+
  scale_x_reverse() +
  labs(x = 'Soil pH', y = '')+
  scale_x_continuous(limits = c(3.5, 7), breaks = c(3.5,
                                                  4.5,
                                                  5.5,
                                                  6.5)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


### Build the model for interaction between fertilize and Functional group
mrg.forfg = lmer(r_i ~ N + P + pH + fg_i + 
                     N:fg_i + P:fg_i + pH:fg_i
                   +(1|sp_bio_i),
                   data = inter_all_merge_sp_clear_s,
                   REML = F) 
summary(mrg.forfg)

mrg.forfg_1 = lm(r_i ~ N + P + pH + fg_i + 
                     N:fg_i + P:fg_i + pH:fg_i,
                   data = inter_all_merge_sp_clear_s) 
summary(mrg.forfg_1)


bbmle::AICtab(mrg.forfg, mrg.forfg_1) ## choose the lmer, the lower AIC (even negative)
anova(mrg.forfg, mrg.forfg_1) ## choose the lmer, the lower devience (even negative)

mrg.forfg_reml = lmer(r_i ~ N + P + pH + fg_i + 
                          N:fg_i + P:fg_i + pH:fg_i
                        +(1|sp_bio_i),
                        data = inter_all_merge_sp_clear_s,
                        REML = T)

summary(mrg.forfg_reml)

drop1(mrg.forfg_reml,
      scope = c('N:fg_i', 'P:fg_i',
                'pH:fg_i'),
      test = 'Chi')

### draw mrg.forrank_reml model effects

pre_mod_fg_N = as.data.frame(ggpredict(mrg.forfg_reml, terms=c("fg_i", "N"), type = 'fixed'))
pre_mod_fg_N$treat = NA
pre_mod_fg_N[pre_mod_fg_N$group == 0,]$treat = 'Control'
pre_mod_fg_N[pre_mod_fg_N$group == 1,]$treat = 'N'

pre_mod_fg_P = as.data.frame(ggpredict(mrg.forfg_reml, terms=c("fg_i", "P"), type = 'fixed'))
pre_mod_fg_P$treat = NA
pre_mod_fg_P[pre_mod_fg_P$group == 0,]$treat = 'Control'
pre_mod_fg_P[pre_mod_fg_P$group == 1,]$treat = 'P'

v = c(3.6, 4.1, 4.6, 5.1, 5.6, 6.1, 6.6)
pre_mod_fg_pH = as.data.frame(ggpredict(mrg.forfg_reml, terms=c("fg_i", "pH[v]"), type = 'fixed'))
colnames(pre_mod_fg_pH)[6] = 'pH'
colnames(pre_mod_fg_pH)[1] = 'fg'
pre_mod_fg_pH$pH = as.numeric(as.character(pre_mod_fg_pH$pH))


r.fg.N = ggplot() + 
  geom_errorbar(data = pre_mod_fg_N,
                aes(x = x, ymin = conf.low,
                    ymax = conf.high, color = treat),
                width = 0.4,linewidth = 2,
                position = "dodge")+
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'r')+
  scale_y_continuous(limits = c(2, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


r.fg.P = ggplot() + 
  geom_errorbar(data = pre_mod_fg_P,
                aes(x = x, ymin = conf.low,
                    ymax = conf.high, color = treat),
                width = 0.4,linewidth = 2,
                position = "dodge")+
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'r')+
  scale_y_continuous(limits = c(2, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

r.fg.pH = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_mod_fg_pH, aes(x = pH,
                                        y = predicted,
                                        ymin = conf.low,
                                        ymax = conf.high, 
                                        color = fg, fill = fg),
              alpha = .15) +
  geom_line(data = pre_mod_fg_pH, 
            aes(x = pH,
                y = predicted,
                color = fg), size = 2)+
  scale_x_reverse() +
  labs(x = 'Soil pH', y = '')+
  scale_x_continuous(limits = c(3.5, 7), breaks = c(3.5,
                                                    4.5,
                                                    5.5,
                                                    6.5)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

Fig.1 = ggarrange(r.N_type, r.P, r.pH,
                  r.rank.N, r.rank.P, r.rank.pH,
                  r.fg.N, r.fg.P, r.fg.pH,
                  nrow = 3, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                 'd)', 'e)', 'f)',
                                                 'g)', 'h)', 'i)'
                  ),
                  font.label = list(size = 70,
                                    face = "plain",
                                    color ="black"))

Fig.1_N_type = ggarrange(r.N_type, r.P, r.pH,
                  r.rank.N, r.rank.P, r.rank.pH,
                  r.fg.N, r.fg.P, r.fg.pH,
                  nrow = 3, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                 'd)', 'e)', 'f)',
                                                 'g)', 'h)', 'i)'
                  ),
                  font.label = list(size = 70,
                                    face = "plain",
                                    color ="black"))

Fig.1_for_thesis = ggarrange(r.N_type, r.P, r.pH,
                             r.N_type.P, r.P.K, r.pH.N_type,
                             r.fg.N, r.fg.P, r.fg.pH,
                             nrow = 3, ncol = 3, labels = c('A)', 'B)', 'C)',
                                                            'D)', 'E)', 'F)',
                                                            'G)', 'H)', 'I)'
                             ),
                             font.label = list(size = 50, face = "bold", color ="black"))

Fig.1_for_gradu = ggarrange(r.N_type, 
                            r.fg.N, r.fg.pH,
                            nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'),
                            font.label = list(size = 50, face = "bold", color ="black"))

Fig.1_for_gradu_2 = ggarrange(r.P, r.fg.P, r.fg.transient1,
                              nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'),
                              font.label = list(size = 50, face = "bold", color ="black"))

ggsave('Main_plot/Fig.1.svg',
       plot = Fig.1, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.1_for_thesis.svg',
       plot = Fig.1_for_thesis, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.1_for_gradu.svg',
       plot = Fig.1_for_gradu, 
       width = 160, height = 60, dpi = 300, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.1_for_gradu2.svg',
       plot = Fig.1_for_gradu_2, 
       width = 160, height = 60, dpi = 300, units = 'cm',
       limitsize = F)

############# nd & fd analyze ################
#######Check the correlation between nd and fd
plot(inter_all_merge_sp_clear$nd, inter_all_merge_sp_clear$fd)
mod_nd_fd = lm(nd~fd, data = inter_all_merge_sp_clear)
summary(mod_nd_fd)

############### nd #################
##### Single factors
inter_all_merge_sp_clear$N_type = factor(inter_all_merge_sp_clear$N_type, 
                                         levels = c('Control', 'NH4', 'NO3'))
inter_all_merge_sp_clear$P = as.factor(inter_all_merge_sp_clear$P)
inter_all_merge_sp_clear$K = as.factor(inter_all_merge_sp_clear$K)
inter_all_merge_sp_clear$NaMg = as.factor(inter_all_merge_sp_clear$NaMg)
### Calculate the sd(N_amount ~ N_type) to replace the N_amount to
# solve the collinearity problem
N_amount_resd = residuals(lm(N_amount~N_type,
                             data = inter_all_merge_sp_clear))
mod_nd_single_full = lmer(nd ~ dim + N_amount+ N_type +
                            P + pH + K + NaMg + fg_ij2 + 
                            (1|sp_bio_pair),
                          data = inter_all_merge_sp_clear, REML = T,
                          na.action=na.fail)
plot(fitted(mod_nd_single_full),
     resid(mod_nd_single_full, type = "pearson"),
     col = "blue")
hist(resid(mod_nd_single_full))
qqnorm(resid(mod_nd_single_full))
car::vif(mod_nd_single_full)

model.average.std = dredge(lmer(nd ~ dim + N_amount_resd + N_type +
                                  P + pH + K + NaMg + fg_ij2 + 
                                  (1|sp_bio_pair),
                                data = inter_all_merge_sp_clear, REML = T,
                                na.action=na.fail)) %>%  
  model.avg() 
summary(model.average.std)
summary(model.average.std)$coefmat.full
sw(model.average.std)
par(mfrow = c(2,2))

car::vif(lmer(nd ~ N_type + N_amount_resd +
               P + pH + K + fg_ij2 +
               (1|sp_bio_pair),
             data = inter_all_merge_sp_clear, REML = T,
             na.action=na.fail)) ## also need to convert N_amount to N_amount_sd
## to meet the condition of vif, but also need to drop N_amount

mod_nd_single_reml = lmer(10^nd ~ N_type +
                                P + pH + K + fg_ij2 +
                                (1|sp_bio_pair),
                               data = inter_all_merge_sp_clear, REML = T)
summary(mod_nd_single_reml)
lrt_test = drop1_me(mod_nd_single_reml, test = 'Chisq')

mod_nd_single_reml_2 = lmer(nd ~ N_type +
                                P + pH + K + fg_ij2 +
                                (1|sp_bio_pair),
                              data = inter_all_merge_sp_clear, REML = T)
summary(mod_nd_single_lme_reml_2)
lrt_test = drop1_me(mod_nd_single_lme_reml_2, test = 'Chisq')

## check model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_nd_single_reml),
     resid(mod_nd_single_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_nd_single_reml))
qqnorm(resid(mod_nd_single_reml))
#performance::check_model(mod_nd_single_reml)

##### Draw single-effects for nd 
pre_nd_n_type = as.data.frame(ggpredict(mod_nd_single_reml,
                                                terms=c("N_type"),
                                                type = 'fixed'))
colnames(pre_nd_n_type)[1] = 'treat'

pre_nd_p = as.data.frame(ggpredict(mod_nd_single_reml,
                                        terms=c("P"),
                                        type = 'fixed'))
colnames(pre_nd_p)[1] = 'treat'


v = c(3.6, 4.1, 4.6, 5.1, 5.6, 6.1, 6.6)
pre_nd_ph = as.data.frame(ggpredict(mod_nd_single_reml,
                                        terms=c("pH[v]"),
                                        type = 'fixed'))

colnames(pre_nd_ph)[1] = 'pH'
pre_nd_ph$pH = as.numeric(as.character(pre_nd_ph$pH))

##### Draw single factor plot
(nd.N_type = ggplot()+
  geom_errorbar(data = pre_nd_n_type, mapping = aes(x = treat, ymin = conf.low,
                                                    ymax = conf.high),
                width = 0.1, linewidth = 2,color = CMYKtoRGB(0.84,0.67,0,0))+
  geom_jitter(data = inter_all_merge_sp_clear,
              mapping = aes(x = N_type, y = (10^(nd))),
              width = 0.35,shape = 20,stroke = 0,
              color = '#666666', size = 10, alpha = 0.05)+
  geom_violin(data = inter_all_merge_sp_clear,
              mapping = aes(x = N_type, y = (10^(nd))),
              width = 0.85,alpha = 0,size = 2,color = CMYKtoRGB(0.84,0.67,0,0))+
  labs(x = 'N type', y = expression("10"^"ND")) +
  scale_x_discrete(labels = c("Control",
                              expression("NH"["4"]^"+"),
                              expression("NO"["3"]^"-"))) +
  scale_y_continuous(limits = c(0, 10.5), breaks = seq(1, 10, 1)) +
  theme_custom())

(nd.P = ggplot()+
  geom_errorbar(data = pre_nd_p, mapping = aes(x = treat, ymin = conf.low,
                                                    ymax = conf.high),
                width = 0.1, linewidth = 2,color = CMYKtoRGB(0.84,0.67,0,0))+
  geom_jitter(data = inter_all_merge_sp_clear,
              mapping = aes(x = P, y = (10^(inter_all_merge_sp_clear$nd))),
              width = 0.35,shape = 20,stroke = 0,
              color = '#666666', size = 10, alpha = 0.05)+
  geom_violin(data = inter_all_merge_sp_clear,
              mapping = aes(x = P, y = (10^(inter_all_merge_sp_clear$nd))),
              width = 0.85,alpha = 0,size = 2,color = CMYKtoRGB(0.84,0.67,0,0))+
  labs(x = 'P', y = expression("10"^"ND")) +
  scale_y_continuous(limits = c(0, 10.5), breaks = seq(1, 10, 1)) +
  theme_custom())

(nd.pH = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_nd_ph, aes(x = pH,
                                        y = predicted,
                                        ymin = conf.low,
                                        ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_nd_ph, 
            aes(x = pH,
                y = predicted), size = 2)+
  scale_x_reverse() +
  labs(x = 'Soil pH', y = expression("10"^"ND"))+
  theme_custom())


####### nd * fg ##########
car::vif(lmer(10^nd ~ N_type +
               P + pH +ffg_ij2 +
               N_type:ffg_ij2 +
               P:ffg_ij2 + pH:ffg_ij2 +
               (1|sp_bio_pair),
             data = inter_all_merge_sp_clear, REML = T,
             na.action=na.fail))

mod_nd_forfg_reml = lmer(10^nd ~ N_type + 
                           P + pH + N_type:pH+ ffg_ij2 +
                           N_type:ffg_ij2 +
                           P:ffg_ij2 + pH:ffg_ij2 +
                           (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear, REML = T,
                         na.action=na.fail)

summary(mod_nd_forfg_reml)
lrt_test = drop1_me(mod_nd_forfg_reml, test = 'Chisq')

## check model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_nd_forfg_reml),
     resid(mod_nd_forfg_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_nd_forfg_reml))
qqnorm(resid(mod_nd_forfg_reml))
#performance::check_model(mod_nd_single_lme_reml)

## draw the effects
### draw mod_nd_forfg_reml model effects

pre_nd_forfg_N = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                         terms=c("ffg_ij2",
                                                 "N_type"), type = 'fixed'))
colnames(pre_nd_forfg_N)[6] = 'N_type'
colnames(pre_nd_forfg_N)[1] = 'fg'

pre_nd_forfg_P = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                         terms=c("ffg_ij2",
                                                 "P"), type = 'fixed'))
colnames(pre_nd_forfg_P)[6] = 'P'
colnames(pre_nd_forfg_P)[1] = 'fg'

v = c(3.6, 5.1, 6.6)
pre_nd_forfg_pH = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                          terms=c("ffg_ij2",
                                                  "pH[v]"),
                                          type = 'fixed'))
colnames(pre_nd_forfg_pH)[6] = 'pH'
colnames(pre_nd_forfg_pH)[1] = 'fg'

(nd.fg.N_type = ggplot() + 
  geom_point(data = pre_nd_forfg_N,
                aes(x = fg, y = predicted,
                    color = N_type, fill = N_type),
                shape=21, size=12,
                position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_nd_forfg_N,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = N_type),
                width = 0.4,linewidth = 4,
                position = position_dodge(width = 0.6))+
  annotate("text", x = 3, y = 3.8,
           label = paste("LRT = 161.94, p <", '0.001', "***"),
           size = 20)+
  scale_x_discrete() +
  scale_color_manual(labels=c('Control',
                                expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_fill_manual(labels=c('Control',
                               expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
    
  labs(x = NULL, y = expression("10"^"ND"))+
  #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_longlabel()+
  theme(legend.position = 'top'))

(nd.fg.P = ggplot() + 
  geom_point(data = pre_nd_forfg_P,
             aes(x = fg, y = predicted,
                 color = P, fill = P),
             shape=21, size=12,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_nd_forfg_P,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = P),
                width = 0.4,linewidth = 4,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  scale_y_continuous(breaks = c(5, 6, 7))+
  annotate("text", x = 3, y = 5,
           label = paste("LRT = 84.21, p <", '0.001', "***"),
           size = 20)+
  labs(x = NULL, y = NULL)+
  theme_longlabel()+
    theme(legend.position = 'top'))

(nd.fg.pH = ggplot() +
  geom_point(data = pre_nd_forfg_pH,
             aes(x = fg, y = predicted,
                 color = pH, fill = pH),
             shape=21, size=12,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_nd_forfg_pH,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = pH),
                width = 0.4,linewidth = 4,
                position = position_dodge(width = 0.6))+
  annotate("text", x = 3, y = 4.8,
           label = paste("LRT = 208.58, p <", '0.001', "***"),
           size = 20)+
  labs(x = NULL, y = NULL)+
  theme_longlabel()+
    theme(legend.position = 'top'))

####### nd * rank ##########
mod_nd_forrank = lm(10^nd ~ N_type + P + pH + frank_status_ij1 +
                    N_type:frank_status_ij1 + P:frank_status_ij1 + pH:frank_status_ij1,
                  data = inter_all_merge_sp_clear)

mod_nd_forrank_ml = lmer(10^nd ~ N_type + P + pH + frank_status_ij1 +
                         N_type:frank_status_ij1 + P:frank_status_ij1 + 
                           pH:frank_status_ij1 + (1|sp_bio_pair),
                       data = inter_all_merge_sp_clear, REML = F)
bbmle::AICtab(mod_nd_forrank, mod_nd_forrank_ml) ## choose the lme, the lower AIC
anova(mod_nd_forrank_ml, mod_nd_forrank) ## choose the lme, the lower deviance

mod_nd_forrank_reml = lmer(10^nd ~ N_type + P + pH + frank_status_ij1 +
                           N_type:frank_status_ij1 + P:frank_status_ij1 + 
                             pH:frank_status_ij1 + (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear, REML = T)

summary(mod_nd_forrank_reml)

### check mod_nd_forrank_reml model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_nd_forrank_reml),
     resid(mod_nd_forrank_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_nd_forrank_reml))
qqnorm(resid(mod_nd_forrank_reml))
performance::check_model(mod_nd_forrank_reml)

## draw the effects
### draw mod_nd_forrank_reml model effects

pre_nd_forrank_N = as.data.frame(ggpredict(mod_nd_forrank_reml,
                                         terms=c("frank_status_ij1",
                                                 "N_type"), type = 'fixed'))
colnames(pre_nd_forrank_N)[6] = 'N_type'
colnames(pre_nd_forrank_N)[1] = 'rank'

pre_nd_forrank_P = as.data.frame(ggpredict(mod_nd_forrank_reml,
                                         terms=c("frank_status_ij1",
                                                 "P"), type = 'fixed'))
colnames(pre_nd_forrank_P)[6] = 'P'
colnames(pre_nd_forrank_P)[1] = 'rank'

v = c(3.6, 5.1, 6.6)
pre_nd_forrank_pH = as.data.frame(ggpredict(mod_nd_forrank_reml,
                                          terms=c("frank_status_ij1",
                                                  "pH[v]"), type = 'fixed'))
colnames(pre_nd_forrank_pH)[6] = 'pH'
colnames(pre_nd_forrank_pH)[1] = 'rank'

nd.rank.N_type = ggplot() + 
  geom_point(data = pre_nd_forrank_N,
             aes(x = rank, y = predicted,
                 color = N_type, fill = N_type),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_nd_forrank_N,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = N_type),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Rank status', y = expression("10"^"ND"))+
  scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_longlabel()


nd.rank.P = ggplot() + 
  geom_point(data = pre_nd_forrank_P,
             aes(x = rank, y = predicted,
                 color = P, fill = P),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_nd_forrank_P,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = P),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Rank status', y = expression("10"^"ND"))+
  theme_longlabel()

nd.rank.pH = ggplot() +
  geom_point(data = pre_nd_forrank_pH,
             aes(x = rank, y = predicted,
                 color = pH, fill = pH),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_nd_forrank_pH,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = pH),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'Rank status', y = expression("10"^"ND"))+
  theme_longlabel()


############### fd #################
### Specifying the data for functional group comparison of FD

unique(inter_all_merge_sp_clear$fg_ij2)
unique(inter_all_merge_sp_clear$fg_ij1)
inter_all_merge_sp_clear_intra_fg = inter_all_merge_sp_clear %>% 
                                    filter(fg_ij2 %in% c('Grass-Grass',
                                                         'Forb-Forb',
                                                         'Legume-Legume'))

inter_all_merge_sp_clear_inter_fg_1 = inter_all_merge_sp_clear %>% 
                                      filter(fg_ij1 %in% c('Grass-Forb',
                                                           'Grass-Legume',
                                                           'Forb-Legume')) %>% 
  arrange(ablgfd)

inter_all_merge_sp_clear_forfg = rbind(inter_all_merge_sp_clear_intra_fg,
                                       inter_all_merge_sp_clear_inter_fg_1)

unique(inter_all_merge_sp_clear$rank_status_ij)
unique(inter_all_merge_sp_clear$rank_status_ij1)
inter_all_merge_sp_clear_intra_rank = inter_all_merge_sp_clear %>% 
  filter(rank_status_ij1 %in% c('dominant-dominant',
                       'common-common',
                       'rare-rare'))

inter_all_merge_sp_clear_inter_rank_1 = inter_all_merge_sp_clear %>% 
  filter(rank_status_ij %in% c('dominant-common',
                       'dominant-rare',
                       'common-rare')) %>% 
  arrange(ablgfd)

inter_all_merge_sp_clear_inter_rank_2 = inter_all_merge_sp_clear %>% 
  filter(rank_status_ij %in% c('common-dominant',
                                'rare-dominant',
                                'rare-common')) %>% 
  arrange(ablgfd)
plot(inter_all_merge_sp_clear_inter_rank_1$ablgfd)
plot(inter_all_merge_sp_clear_inter_rank_2$ablgfd)

inter_all_merge_sp_clear_forrank = rbind(inter_all_merge_sp_clear_intra_rank,
                                         inter_all_merge_sp_clear_inter_rank_1)

#### Single factors analysis ####
N_amount_resd = residuals(lm(N_amount~N_type,
                             data = inter_all_merge_sp_clear))
mod_lgfd_single_full = lmer(lgfd ~ dim + N_amount+ N_type +
                              P + pH + K + NaMg + fg_ij1 + 
                              (1|sp_bio_pair),
                            data = inter_all_merge_sp_clear, REML = T,
                            na.action=na.fail)
op = par(mfrow = c(2,2))
plot(fitted(mod_lgfd_single_full),
     resid(mod_lgfd_single_full, type = "pearson"),
     col = "blue")
hist(resid(mod_lgfd_single_full))
qqnorm(resid(mod_lgfd_single_full))
car::vif(mod_lgfd_single_full)

model.average.std = dredge(lmer(lgfd ~ dim + N_amount_resd + N_type +
                                  P + pH + K + NaMg + fg_ij1 + 
                                  (1|sp_bio_pair),
                                data = inter_all_merge_sp_clear, REML = T,
                                na.action=na.fail)) %>%  
  model.avg() 
summary(model.average.std)
summary(model.average.std)$coefmat.full
sw(model.average.std)
par(mfrow = c(2,2)) ### Single factors analysis has no meaning to fd


####### fd * fg ##########
N_amount_resd = residuals(lm(N_amount~N_type,
                             data = inter_all_merge_sp_clear_forfg))
mod_fd_forfg_full = lmer(lgfd ~ dim*ffg_ij1 + N_amount_resd*ffg_ij1 + N_type*ffg_ij1 +
                           P*ffg_ij1 + pH*ffg_ij1 + K*ffg_ij1 + NaMg*ffg_ij1 
                         + (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear_forfg, REML = T)
car::vif(mod_fd_forfg_full)

model.average.std = dredge(lmer(lgfd ~ dim*ffg_ij1 + N_amount_resd*ffg_ij1 + N_type*ffg_ij1 +
                                  P*ffg_ij1 + pH*ffg_ij1 + K*ffg_ij1 + NaMg*ffg_ij1 
                                + (1|sp_bio_pair),
                                data = inter_all_merge_sp_clear_forfg, REML = T,
                                na.action = na.fail)) %>%  
  model.avg() 
summary(model.average.std)
summary(model.average.std)$coefmat.full
sw(model.average.std)

mod_fd_forfg = lm(lgfd ~ N_type + P + pH + ffg_ij1 +
                    N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1,
                  data = inter_all_merge_sp_clear_forfg)
summary(mod_fd_forfg)

mod_fd_forfg_ml = lmer(lgfd ~ N_type + P + pH + N_type:pH + ffg_ij1 +
                         N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1 + (1|sp_bio_pair),
                       data = inter_all_merge_sp_clear_forfg, REML = F)
bbmle::AICtab(mod_fd_forfg, mod_fd_forfg_ml) ## choose the lme, the lower AIC
anova(mod_fd_forfg_ml, mod_fd_forfg) ## choose the lme, the lower deviance

mod_fd_forfg_reml = lmer(lgfd ~ N_type + P + pH + N_type:pH +  ffg_ij1 +
                           N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1 + (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear_forfg, REML = T)
car::vif(mod_fd_forfg_reml)
lrt_test = drop1_me(mod_fd_forfg_reml, test = 'Chisq')
summary(mod_fd_forfg_reml)
r.squaredGLMM(mod_fd_forfg_reml)

grass_legume = inter_all_merge_sp_clear_forfg %>% filter(fg_ij1 == 'Grass-Legume')
unique(grass_legume$treat)
plot(grass_legume$P, grass_legume$lgfd)

### check mod_fd_forfg_reml model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_fd_forfg_reml),
     resid(mod_fd_forfg_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_fd_forfg_reml))
qqnorm(resid(mod_fd_forfg_reml))
#performance::check_model(mod_fd_forfg_reml)

## draw the effects
### draw mod_fd_forfg_reml model effects

pre_fd_forfg_N = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                         terms=c("ffg_ij1",
                                                 "N_type"), type = 'fixed'))
colnames(pre_fd_forfg_N)[6] = 'N_type'
colnames(pre_fd_forfg_N)[1] = 'fg'

pre_fd_forfg_P = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                         terms=c("ffg_ij1",
                                                 "P"), type = 'fixed'))
colnames(pre_fd_forfg_P)[6] = 'P'
colnames(pre_fd_forfg_P)[1] = 'fg'

v = c(3.6, 5.1, 6.6)
pre_fd_forfg_pH = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                          terms=c("ffg_ij1",
                                                  "pH[v]"), type = 'fixed'))
colnames(pre_fd_forfg_pH)[6] = 'pH'
colnames(pre_fd_forfg_pH)[1] = 'fg'

(fd.fg.N_type = ggplot() + 
  geom_point(data = pre_fd_forfg_N,
             aes(x = fg, y = predicted,
                 color = N_type, fill = N_type),
             shape=21, size=12,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_fd_forfg_N,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = N_type),
                width = 0.4,linewidth = 4,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  scale_color_manual(labels=c('Control',
                              expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                     values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_fill_manual(labels=c('Control',
                              expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),
                    values=c("#00ba38", "#56b4e9","#e69f00"))+
    
  annotate("text", x = 3, y = -0.15,
             label = paste("LRT = 16.58, p =", '0.084', "."),
             size = 20)+
  labs(x = 'Functional group', y = 'log(fd)')+
  #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_longlabel())

(fd.fg.P = ggplot() + 
  geom_point(data = pre_fd_forfg_P,
             aes(x = fg, y = predicted,
                 color = P, fill = P),
             shape=21, size=12,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_fd_forfg_P,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = P),
                width = 0.4,linewidth = 4,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  annotate("text", x = 3, y = -0.11,
            label = paste("LRT = 131.41, p <", '0.001', "***"),
            size = 20)+
  labs(x = 'Functional group', y = NULL)+
  theme_longlabel())

(fd.fg.pH = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_point(data = pre_fd_forfg_pH,
             aes(x = fg, y = predicted,
                 color = pH, fill = pH),
             shape=21, size=12,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_fd_forfg_pH,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = pH),
                width = 0.4,linewidth = 4,
                position = position_dodge(width = 0.6))+
  annotate("text", x = 2.6, y = -0.25,
           label = paste("LRT = 95.79, p <", '0.001', "***"),
           size = 20)+
  labs(x = 'Functional group', y = NULL)+
  theme_longlabel())

###### Fig3_1 ########
setwd("D:/R projects/Park Grass")
library(ggpubr)
gap = ggplot(NULL)+theme_void()
Fig.3_1 = ggarrange(gap, nd.fg.N_type, gap, nd.fg.P, gap, nd.fg.pH,
                         gap, fd.fg.N_type, gap, fd.fg.P, gap, fd.fg.pH,
                         nrow = 2, ncol = 6, labels = c('', 'a)', '', 'b)', '', 'c)',
                                                        '', 'd)', '', 'e)', '', 'f)'),
                         widths = c(0.1, 1, 0.1, 1, 0.1, 1),  hjust = 1, vjust = 1,
                         font.label = list(size = 70,
                                           face = "plain",
                                           color ="black"))

ggsave("results analysing prior/Main_plot_202309/Fig.3_1.svg",
       plot = Fig.3_1, 
       width = 160, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

###### Fig3_2 ########
##### Get the model effects
## FD
v = c(3.6, 5.1, 6.6)
pre_fd_forfg_N_pH = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                            terms=c("ffg_ij1",
                                                    "N_type",
                                                    "pH[v]"),
                                            type = 'fixed'))
colnames(pre_fd_forfg_N_pH)[c(1,6,7)] = c('fg','N_type','pH')

pre_fd_forfg_P = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                         terms=c("ffg_ij1",
                                                 "P"), type = 'fixed'))
colnames(pre_fd_forfg_P)[6] = 'P'
colnames(pre_fd_forfg_P)[1] = 'fg'

## ND
v = c(3.6, 5.1, 6.6)
pre_nd_forfg_N_pH = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                            terms=c("ffg_ij2",
                                                    "N_type",
                                                    "pH[v]"), type = 'fixed',
                                            back.transform = TRUE))
colnames(pre_nd_forfg_N_pH)[c(1,6,7)] = c('fg','N_type','pH')

pre_nd_forfg_P = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                         terms=c("ffg_ij2",
                                                 "P"), type = 'fixed'))
colnames(pre_nd_forfg_P)[6] = 'P'
colnames(pre_nd_forfg_P)[1] = 'fg'


#pre_nd_forfg_pH = as.data.frame(ggpredict(mod_nd_forfg_reml,
#                                         terms=c("ffg_ij2",
#                                                  "pH[v]"), type = 'fixed'))
#colnames(pre_nd_forfg_pH)[6] = 'pH'
#colnames(pre_nd_forfg_pH)[1] = 'fg'

pre_ndfd_N_pH = data.frame(nd = pre_nd_forfg_N_pH$predicted,
                           lgfd = pre_fd_forfg_N_pH$predicted,
                           N_type = pre_nd_forfg_N_pH$N_type,
                           pH = pre_nd_forfg_N_pH$pH,
                           fg = pre_nd_forfg_N_pH$fg,
                           nd_sd = pre_nd_forfg_N_pH$std.error,
                           nd_low = pre_nd_forfg_N_pH$conf.low,
                           nd_high = pre_nd_forfg_N_pH$conf.high,
                           fd_sd = pre_fd_forfg_N_pH$std.error,
                           fd_low = pre_fd_forfg_N_pH$conf.low,
                           fd_high = pre_fd_forfg_N_pH$conf.high)


spss.f = function(x) log10(1-x)
x = seq(-1, 100, 0.001)
spss.ff = function(x) -log10(1-x)

#### ck_fertilizer
inter_all_merge_sp_clear_ck_fert = inter_all_merge_sp_clear %>% group_by(fertilizer) %>% 
                                   summarise_at(vars(nd, ablgfd),
                                                c(mean = mean, sd = sd,
                                                  se = function(x){sd(x)/length(x)}))

pre_ndfd_ck_fer$fertilizer = factor(pre_ndfd_ck_fer$fertilizer)
inter_all_merge_sp_clear$fertilizer = factor(inter_all_merge_sp_clear$fertilizer)

  (Fig_ck_fer = ggplot(NULL) +
  geom_point(data = inter_all_merge_sp_clear, aes(x = nd, y = lgfd,
                                            color = fertilizer),
             alpha = 0.5, size = 30, shape = 21, stroke = 2)+
  scale_color_discrete(type = c('#0266be',
                                '#f40407'),
                       label = c('Control', 'Fertilizer'))+
  #scale_color_brewer(palette="Set2")+
  geom_hline(yintercept=0, linetype="dashed", linewidth=3) +
  geom_vline(xintercept=0, linetype="dashed", linewidth=3) +
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black", size = 5)+
  stat_function(fun=spss.ff, colour="black", size = 5)+
      ylim(-1.5, 1.5)+
  #scale_x_continuous(breaks=c(-1, 1)) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  guides(colour=guide_legend(title=NULL,
                             override.aes = list(size = 20))) +
    theme_custom()+
      theme(legend.position = 'top'))

#### Plot for Grass_Legume
pre_ndfd_N_pH_Grass_Legume = pre_ndfd_N_pH %>% filter(fg == 'Grass-Legume')

(Fig.3_Grass_Legume = ggplot(pre_ndfd_N_pH_Grass_Legume,
                            aes(x=nd, y=lgfd, shape=pH, color=N_type, fill = N_type)) +
  #geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  #geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
    geom_pointrange(mapping = aes(x = nd,y = lgfd, ymin = fd_low,
                                  ymax = fd_high),
                    fatten = 20,linewidth = 4)+
    geom_pointrange(mapping = aes(y = lgfd,x = nd, xmin = nd_low,
                                  xmax = nd_high),
                    fatten = 20,linewidth = 4)+
  geom_point(size=20) + 
  labs(x = "nd", y = "lgfd") +
  scale_shape_manual(values=c(19,15,17)) +
  scale_color_manual(labels=c('Control',
                              expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_fill_manual(labels=c('Control',
                             expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  #scale_x_continuous(limits=c(0, 1)) +
  #scale_y_continuous(limits=c(-0.2, 0.2)) +
  #geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  #geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  ggtitle('Grass-Legume')+
  xlab(expression(paste(10^'Niche differences',
                        sep=' '))) +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  theme_custom()+
    theme(legend.position='right', 
          legend.justification='bottom',
          legend.direction='vertical'))

#### Plot for grass-forb
pre_ndfd_N_pH_Grass_Forb = pre_ndfd_N_pH %>% filter(fg == 'Grass-Forb')

(Fig.3_Grass_Forb = ggplot(pre_ndfd_N_pH_Grass_Forb, aes(x=nd, y=lgfd, shape=pH, color=N_type, fill = N_type )) +
  #geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  #geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
    geom_pointrange(mapping = aes(x = nd,y = lgfd, ymin = fd_low,
                                  ymax = fd_high),
                    fatten = 20,linewidth = 4)+
    geom_pointrange(mapping = aes(y = lgfd,x = nd, xmin = nd_low,
                                  xmax = nd_high),
                    fatten = 20,linewidth = 4)+
  geom_point(size=20)+
  labs(x = "nd", y = "lgfd") +
  scale_shape_manual(values=c(19,15,17)) +
  scale_color_manual(labels=c('Control',
                              expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_fill_manual(labels=c('Control',
                             expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  #scale_x_continuous(limits=c(0, 1)) +
  #scale_y_continuous(limits=c(-0.2, 0.2)) +
  #geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  #geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  ggtitle('Grass-Forb')+
  xlab(expression(paste(10^'Niche differences',
                        sep=' '))) +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  theme_custom())

#### Plot for Forb-Legume
pre_ndfd_N_pH_Forb_Legume = pre_ndfd_N_pH %>% filter(fg == 'Forb-Legume')

(Fig.3_Forb_Legume = ggplot(pre_ndfd_N_pH_Forb_Legume, aes(x=nd, y=lgfd, shape=pH, color=N_type, fill = N_type )) +
  #geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  #geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
    geom_pointrange(mapping = aes(x = nd,y = lgfd, ymin = fd_low,
                                  ymax = fd_high),
                    fatten = 20,linewidth = 4)+
    geom_pointrange(mapping = aes(y = lgfd,x = nd, xmin = nd_low,
                                  xmax = nd_high),
                    fatten = 20,linewidth = 4)+
  geom_point(size=20)+
  labs(x = "nd", y = "lgfd") +
  scale_shape_manual(values=c(19,15,17)) +
  scale_color_manual(labels=c('Control',
                              expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_fill_manual(labels=c('Control',
                             expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  #scale_x_continuous(limits=c(0, 1)) +
  #scale_y_continuous(limits=c(-0.4, 0.3)) +
  #geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  #geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  ggtitle('Forb-Legume')+
  xlab(expression(paste(10^'Niche differences',
                          sep=' '))) +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  #stat_function(fun=spss.f, colour="black")+
  #stat_function(fun=spss.ff, colour="black")+
  #annotate(geom="text", x=0.75, y=0.15, label=str_wrap("Coexistence",
  #                                                     width = 20), size=20) +
  #annotate(geom="text", x=0.75, y=-0.3, label=str_wrap("Coexistence",
  #                                                     width = 20), size=20) +
  #annotate(geom="text", x=0.12, y=-0.15, label=str_wrap("Competitive exclusion",
   #                                                     width = 20), size=20) +
  #annotate(geom="text", x=0.12, y=0.15, label=str_wrap("Competitive exclusion",
   #                                                    width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  theme_custom())

Fig.3_2 = ggarrange(Fig_ck_fer,
                  Fig.3_Grass_Legume,
                  Fig.3_Grass_Forb,
                  Fig.3_Forb_Legume,
                  nrow = 2, ncol = 2, labels = c('a)', 'b)', 'c)','d)'
                  ),
                  font.label = list(size = 80,
                                    face = "plain",
                                    color ="black"))

library(cowplot)
Fig.3_2 = ggdraw() +
  draw_plot(Fig_ck_fer, 0.02, .498, .41, .44) +
  draw_plot(Fig.3_Grass_Legume, .46, .49, .54, .45) +
  draw_plot(Fig.3_Grass_Forb, 0, 0.05, .43, .43) +
  draw_plot(Fig.3_Forb_Legume, 0.47, 0.05, .43, .43) +
  draw_plot_label(c("a)", "b)", "c)", "d)"),
                  c(0, 0.49, 0, 0.49),
                  c(0.94, 0.94, 0.48, 0.48),
                  size = 60)

ggsave('results analysing prior/Main_plot_202309/Fig.3_2.svg.svg',
       plot = Fig.3_2, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)


ggsave("results analysing prior/Main_plot_202309/Fig.3_2.svg",
       plot = Fig.3_2, 
       width = 160, height = 160, dpi = 600, units = 'cm',
       limitsize = F)



####### fd * rank ##########
inter_all_merge_sp_clear_rare = inter_all_merge_sp_clear_forrank_1[inter_all_merge_sp_clear_forrank_1$rank_status_ij == 'dominant-rare' & 
                                                                   inter_all_merge_sp_clear_forrank_1$N_type == 'NH4'  ,]
plot(inter_all_merge_sp_clear_d_rare$lgfd)
inter_all_merge_sp_clear_forrank_1 = inter_all_merge_sp_clear_forrank %>%
                                     filter(!(sp_bio_i %in% c('Grass.rare',
                                                              'Forb.rare',
                                                              'Legume.rare')) &
                                            !(sp_bio_j %in% c('Grass.rare',
                                                              'Forb.rare',
                                                              'Legume.rare'))) 
mod_fd_forrank = lm(lgfd ~ N_type + P + pH + frank_status_ij +
                      N_type:frank_status_ij + P:frank_status_ij +
                      pH:frank_status_ij,
                    data = inter_all_merge_sp_clear_forrank_1)
summary(mod_fd_forrank)
mod_fd_forrank_ml = lmer(lgfd ~ N_type + P + pH + frank_status_ij +
                           N_type:frank_status_ij + P:frank_status_ij + 
                           pH:frank_status_ij + (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear_forrank_1, REML = F)
bbmle::AICtab(mod_fd_forrank, mod_fd_forrank_ml) ## choose the lme, the lower AIC
anova(mod_fd_forrank_ml, mod_fd_forrank) ## choose the lme, the lower deviance

mod_fd_forrank_reml = lmer(lgfd ~ N_type + P + pH + frank_status_ij +
                             N_type:frank_status_ij + P:frank_status_ij + 
                             pH:frank_status_ij + (1|sp_bio_pair),
                           data = inter_all_merge_sp_clear_forrank_1, REML = T)

summary(mod_fd_forrank_reml)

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

pre_fd_forrank_N = as.data.frame(ggpredict(mod_fd_forrank_reml,
                                           terms=c("frank_status_ij",
                                                   "N_type"), type = 'fixed'))
colnames(pre_fd_forrank_N)[6] = 'N_type'
colnames(pre_fd_forrank_N)[1] = 'rank'

pre_fd_forrank_P = as.data.frame(ggpredict(mod_fd_forrank_reml,
                                           terms=c("frank_status_ij",
                                                   "P"), type = 'fixed'))
colnames(pre_fd_forrank_P)[6] = 'P'
colnames(pre_fd_forrank_P)[1] = 'rank'

v = c(3.6, 5.1, 6.6)
pre_fd_forrank_pH = as.data.frame(ggpredict(mod_fd_forrank_reml,
                                            terms=c("frank_status_ij",
                                                    "pH[v]"), type = 'fixed'))
colnames(pre_fd_forrank_pH)[6] = 'pH'
colnames(pre_fd_forrank_pH)[1] = 'rank'

fd.rank.N_type = ggplot() + 
  geom_point(data = pre_fd_forrank_N,
             aes(x = rank, y = predicted,
                 color = N_type, fill = N_type),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_fd_forrank_N,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = N_type),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Rank status', y = 'log(fd)')+
  #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_longlabel()


fd.rank.P = ggplot() + 
  geom_point(data = pre_fd_forrank_P,
             aes(x = rank, y = predicted,
                 color = P, fill = P),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_fd_forrank_P,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = P),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Rank status', y = 'log(fd)')+
  theme_longlabel()

fd.rank.pH = ggplot() +
  geom_point(data = pre_fd_forrank_pH,
             aes(x = rank, y = predicted,
                 color = pH, fill = pH),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_fd_forrank_pH,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = pH),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'Rank status', y = 'log(fd)')+
  theme_longlabel()

####### competition sensitive * fg ##########
inter_all_merge_sp_clear_forfg$log.a_sensitive_ratio = NA
inter_all_merge_sp_clear_forfg$log.a_sensitive_ratio = log10(inter_all_merge_sp_clear_forfg$a_sensitive_ratio)
mod_a_sens_forfg = lm(log.a_sensitive_ratio ~ N_type + P + pH + ffg_ij1 +
                    N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1,
                  data = inter_all_merge_sp_clear_forfg)

mod_a_sens_forfg_ml = lmer(log.a_sensitive_ratio ~ N_type + P + pH + ffg_ij1 +
                         N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1 + (1|sp_bio_pair),
                       data = inter_all_merge_sp_clear_forfg, REML = F)
bbmle::AICtab(mod_a_sens_forfg, mod_a_sens_forfg_ml) ## choose the lme, the lower AIC
anova(mod_a_sens_forfg_ml, mod_a_sens_forfg) ## choose the lme, the lower deviance

mod_a_sens_forfg_reml = lmer(log.a_sensitive_ratio ~ N_type + P + pH + ffg_ij1 +
                           N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1 + (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear_forfg, REML = T)

summary(mod_a_sens_forfg_reml)

### check mod_a_sens_forfg_reml model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_a_sens_forfg_reml),
     resid(mod_a_sens_forfg_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_a_sens_forfg_reml))
qqnorm(resid(mod_a_sens_forfg_reml))
performance::check_model(mod_a_sens_forfg_reml)

## draw the effects
### draw mod_a_sens_forfg_reml model effects

pre_a_sens_forfg_N = as.data.frame(ggpredict(mod_a_sens_forfg_reml,
                                         terms=c("ffg_ij1",
                                                 "N_type"), type = 'fixed'))
colnames(pre_a_sens_forfg_N)[6] = 'N_type'
colnames(pre_a_sens_forfg_N)[1] = 'fg'

pre_a_sens_forfg_P = as.data.frame(ggpredict(mod_a_sens_forfg_reml,
                                         terms=c("ffg_ij1",
                                                 "P"), type = 'fixed'))
colnames(pre_a_sens_forfg_P)[6] = 'P'
colnames(pre_a_sens_forfg_P)[1] = 'fg'

v = c(3.6, 5.1, 6.6)
pre_a_sens_forfg_pH = as.data.frame(ggpredict(mod_a_sens_forfg_reml,
                                          terms=c("ffg_ij1",
                                                  "pH[v]"), type = 'fixed'))
colnames(pre_a_sens_forfg_pH)[6] = 'pH'
colnames(pre_a_sens_forfg_pH)[1] = 'fg'

a_sens.fg.N_type = ggplot() + 
  geom_point(data = pre_a_sens_forfg_N,
             aes(x = fg, y = predicted,
                 color = N_type, fill = N_type),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_a_sens_forfg_N,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = N_type),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'a ratio')+
  #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_longlabel()


a_sens.fg.P = ggplot() + 
  geom_point(data = pre_a_sens_forfg_P,
             aes(x = fg, y = predicted,
                 color = P, fill = P),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_a_sens_forfg_P,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = P),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'a ratio')+
  theme_longlabel()

a_sens.fg.pH = ggplot() +
  geom_point(data = pre_a_sens_forfg_pH,
             aes(x = fg, y = predicted,
                 color = pH, fill = pH),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_a_sens_forfg_pH,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = pH),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'Functional group', y = 'a ratio')+
  theme_longlabel()

####### competition_sensitive * rank ##########
inter_all_merge_sp_clear_forrank$log.a_sensitive_ratio = NA
inter_all_merge_sp_clear_forrank$log.a_sensitive_ratio = log10(inter_all_merge_sp_clear_forrank$a_sensitive_ratio)

mod_a_sens_forrank = lm(log.a_sensitive_ratio ~ N_type + P + pH + frank_status_ij +
                      N_type:frank_status_ij + P:frank_status_ij +
                      pH:frank_status_ij,
                    data = inter_all_merge_sp_clear_forrank)

mod_a_sens_forrank_ml = lmer(log.a_sensitive_ratio ~ N_type + P + pH + frank_status_ij +
                           N_type:frank_status_ij + P:frank_status_ij + 
                           pH:frank_status_ij + (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear_forrank, REML = F)
bbmle::AICtab(mod_a_sens_forrank, mod_a_sens_forrank_ml) ## choose the lme, the lower AIC
anova(mod_a_sens_forrank_ml, mod_a_sens_forrank) ## choose the lme, the lower deviance

mod_a_sens_forrank_reml = lmer(log.a_sensitive_ratio ~ N_type + P + pH + frank_status_ij +
                             N_type:frank_status_ij + P:frank_status_ij + 
                             pH:frank_status_ij + (1|sp_bio_pair),
                           data = inter_all_merge_sp_clear_forrank, REML = T)

summary(mod_a_sens_forrank_reml)

### check mod_a_sens_forrank_reml model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_a_sens_forrank_reml),
     resid(mod_a_sens_forrank_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_a_sens_forrank_reml))
qqnorm(resid(mod_a_sens_forrank_reml))
performance::check_model(mod_a_sens_forrank_reml)

## draw the effects
### draw mod_a_sens_forrank_reml model effects

pre_a_sens_forrank_N = as.data.frame(ggpredict(mod_a_sens_forrank_reml,
                                           terms=c("frank_status_ij",
                                                   "N_type"), type = 'fixed'))
colnames(pre_a_sens_forrank_N)[6] = 'N_type'
colnames(pre_a_sens_forrank_N)[1] = 'rank'

pre_a_sens_forrank_P = as.data.frame(ggpredict(mod_a_sens_forrank_reml,
                                           terms=c("frank_status_ij",
                                                   "P"), type = 'fixed'))
colnames(pre_a_sens_forrank_P)[6] = 'P'
colnames(pre_a_sens_forrank_P)[1] = 'rank'

v = c(3.6, 5.1, 6.6)
pre_a_sens_forrank_pH = as.data.frame(ggpredict(mod_a_sens_forrank_reml,
                                            terms=c("frank_status_ij",
                                                    "pH[v]"), type = 'fixed'))
colnames(pre_a_sens_forrank_pH)[6] = 'pH'
colnames(pre_a_sens_forrank_pH)[1] = 'rank'

a_sens.rank.N_type = ggplot() + 
  geom_point(data = pre_a_sens_forrank_N,
             aes(x = rank, y = predicted,
                 color = N_type, fill = N_type),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_a_sens_forrank_N,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = N_type),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Rank status', y = 'a ratio')+
  #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_longlabel()


a_sens.rank.P = ggplot() + 
  geom_point(data = pre_a_sens_forrank_P,
             aes(x = rank, y = predicted,
                 color = P, fill = P),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_a_sens_forrank_P,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = P),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Rank status', y = 'a ratio')+
  theme_longlabel()

a_sens.rank.pH = ggplot() +
  geom_point(data = pre_a_sens_forrank_pH,
             aes(x = rank, y = predicted,
                 color = pH, fill = pH),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_a_sens_forrank_pH,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = pH),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'Rank status', y = 'a ratio')+
  theme_longlabel()


####### r ratio * fg ##########
inter_all_merge_sp_clear_forfg$log.rij_ratio = NA
inter_all_merge_sp_clear_forfg$log.rij_ratio = log10(inter_all_merge_sp_clear_forfg$rij_ratio)
mod_r_ratio_forfg = lm(log.rij_ratio ~ N_type + P + pH + ffg_ij1 +
                        N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1,
                      data = inter_all_merge_sp_clear_forfg)

mod_r_ratio_forfg_ml = lmer(log.rij_ratio ~ N_type + P + pH + ffg_ij1 +
                             N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1 + (1|sp_bio_pair),
                           data = inter_all_merge_sp_clear_forfg, REML = F)
bbmle::AICtab(mod_r_ratio_forfg, mod_r_ratio_forfg_ml) ## choose the lme, the lower AIC
anova(mod_r_ratio_forfg_ml, mod_r_ratio_forfg) ## choose the lme, the lower deviance

mod_r_ratio_forfg_reml = lmer(log.rij_ratio ~ N_type + P + pH + ffg_ij1 +
                               N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1 + (1|sp_bio_pair),
                             data = inter_all_merge_sp_clear_forfg, REML = T)

summary(mod_r_ratio_forfg_reml)

### check mod_r_ratio_forfg_reml model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_r_ratio_forfg_reml),
     resid(mod_r_ratio_forfg_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_r_ratio_forfg_reml))
qqnorm(resid(mod_r_ratio_forfg_reml))
performance::check_model(mod_r_ratio_forfg_reml)

## draw the effects
### draw mod_r_ratio_forfg_reml model effects

pre_r_ratio_forfg_N = as.data.frame(ggpredict(mod_r_ratio_forfg_reml,
                                             terms=c("ffg_ij1",
                                                     "N_type"), type = 'fixed'))
colnames(pre_r_ratio_forfg_N)[6] = 'N_type'
colnames(pre_r_ratio_forfg_N)[1] = 'fg'

pre_r_ratio_forfg_P = as.data.frame(ggpredict(mod_r_ratio_forfg_reml,
                                             terms=c("ffg_ij1",
                                                     "P"), type = 'fixed'))
colnames(pre_r_ratio_forfg_P)[6] = 'P'
colnames(pre_r_ratio_forfg_P)[1] = 'fg'

v = c(3.6, 5.1, 6.6)
pre_r_ratio_forfg_pH = as.data.frame(ggpredict(mod_r_ratio_forfg_reml,
                                              terms=c("ffg_ij1",
                                                      "pH[v]"), type = 'fixed'))
colnames(pre_r_ratio_forfg_pH)[6] = 'pH'
colnames(pre_r_ratio_forfg_pH)[1] = 'fg'

r_ratio.fg.N_type = ggplot() + 
  geom_point(data = pre_r_ratio_forfg_N,
             aes(x = fg, y = predicted,
                 color = N_type, fill = N_type),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_r_ratio_forfg_N,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = N_type),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'r ratio')+
  #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_longlabel()


r_ratio.fg.P = ggplot() + 
  geom_point(data = pre_r_ratio_forfg_P,
             aes(x = fg, y = predicted,
                 color = P, fill = P),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_r_ratio_forfg_P,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = P),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Functional group', y = 'r ratio')+
  theme_longlabel()

r_ratio.fg.pH = ggplot() +
  geom_point(data = pre_r_ratio_forfg_pH,
             aes(x = fg, y = predicted,
                 color = pH, fill = pH),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_r_ratio_forfg_pH,
                aes(x = fg, ymin = conf.low,
                    ymax = conf.high, color = pH),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'Functional group', y = 'r ratio')+
  theme_longlabel()

####### r ratio * rank ##########
inter_all_merge_sp_clear_forrank$log.rij_ratio = NA
inter_all_merge_sp_clear_forrank$log.rij_ratio = log10(inter_all_merge_sp_clear_forrank$rij_ratio)

mod_r_ratio_forrank = lm(log.rij_ratio ~ N_type + P + pH + frank_status_ij +
                          N_type:frank_status_ij + P:frank_status_ij +
                          pH:frank_status_ij,
                        data = inter_all_merge_sp_clear_forrank)

mod_r_ratio_forrank_ml = lmer(log.rij_ratio ~ N_type + P + pH + frank_status_ij +
                               N_type:frank_status_ij + P:frank_status_ij + 
                               pH:frank_status_ij + (1|sp_bio_pair),
                             data = inter_all_merge_sp_clear_forrank, REML = F)
bbmle::AICtab(mod_r_ratio_forrank, mod_r_ratio_forrank_ml) ## choose the lme, the lower AIC
anova(mod_r_ratio_forrank_ml, mod_r_ratio_forrank) ## choose the lme, the lower deviance

mod_r_ratio_forrank_reml = lmer(log.rij_ratio ~ N_type + P + pH + frank_status_ij +
                                 N_type:frank_status_ij + P:frank_status_ij + 
                                 pH:frank_status_ij + (1|sp_bio_pair),
                               data = inter_all_merge_sp_clear_forrank, REML = T)

summary(mod_r_ratio_forrank_reml)

### check mod_r_ratio_forrank_reml model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_r_ratio_forrank_reml),
     resid(mod_r_ratio_forrank_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_r_ratio_forrank_reml))
qqnorm(resid(mod_r_ratio_forrank_reml))
performance::check_model(mod_r_ratio_forrank_reml)

## draw the effects
### draw mod_r_ratio_forrank_reml model effects

pre_r_ratio_forrank_N = as.data.frame(ggpredict(mod_r_ratio_forrank_reml,
                                               terms=c("frank_status_ij",
                                                       "N_type"), type = 'fixed'))
colnames(pre_r_ratio_forrank_N)[6] = 'N_type'
colnames(pre_r_ratio_forrank_N)[1] = 'rank'

pre_r_ratio_forrank_P = as.data.frame(ggpredict(mod_r_ratio_forrank_reml,
                                               terms=c("frank_status_ij",
                                                       "P"), type = 'fixed'))
colnames(pre_r_ratio_forrank_P)[6] = 'P'
colnames(pre_r_ratio_forrank_P)[1] = 'rank'

v = c(3.6, 5.1, 6.6)
pre_r_ratio_forrank_pH = as.data.frame(ggpredict(mod_r_ratio_forrank_reml,
                                                terms=c("frank_status_ij",
                                                        "pH[v]"), type = 'fixed'))
colnames(pre_r_ratio_forrank_pH)[6] = 'pH'
colnames(pre_r_ratio_forrank_pH)[1] = 'rank'

r_ratio.rank.N_type = ggplot() + 
  geom_point(data = pre_r_ratio_forrank_N,
             aes(x = rank, y = predicted,
                 color = N_type, fill = N_type),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_r_ratio_forrank_N,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = N_type),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Rank status', y = 'r ratio')+
  #scale_y_continuous(limits = c(5, 7), breaks = c(5, 5.5, 6, 6.5, 7)) +
  theme_longlabel()


r_ratio.rank.P = ggplot() + 
  geom_point(data = pre_r_ratio_forrank_P,
             aes(x = rank, y = predicted,
                 color = P, fill = P),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_r_ratio_forrank_P,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = P),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Rank status', y = 'r ratio')+
  theme_longlabel()

r_ratio.rank.pH = ggplot() +
  geom_point(data = pre_r_ratio_forrank_pH,
             aes(x = rank, y = predicted,
                 color = pH, fill = pH),
             shape=21, size=9,
             position = position_dodge(width = 0.6))+
  geom_errorbar(data = pre_r_ratio_forrank_pH,
                aes(x = rank, ymin = conf.low,
                    ymax = conf.high, color = pH),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  labs(x = 'Rank status', y = 'r ratio')+
  theme_longlabel()




Fig.2_fd_fg = ggarrange(fd.fg.N_type, a_sens.fg.N_type, r_ratio.fg.N_type,
                        fd.fg.P, a_sens.fg.P, r_ratio.fg.P,
                        fd.fg.pH, a_sens.fg.pH, r_ratio.fg.pH,
                         nrow = 3, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                        'd)', 'e)', 'f)',
                                                        'g)', 'h)', 'i)'
                         ),
                         font.label = list(size = 70,
                                           face = "plain",
                                           color ="black"))

Fig.2_fd_rank = ggarrange(fd.rank.N_type, a_sens.rank.N_type, r_ratio.rank.N_type,
                          fd.rank.P, a_sens.rank.P, r_ratio.rank.P,
                          fd.rank.pH, a_sens.rank.pH, r_ratio.rank.pH,
                        nrow = 3, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                       'd)', 'e)', 'f)',
                                                       'g)', 'h)', 'i)'
                        ),
                        font.label = list(size = 70,
                                          face = "plain",
                                          color ="black"))

Fig.2_nd_fg = ggarrange(nd.fg.N_type, nd.rank.N_type,
                        nd.fg.P, nd.rank.P,
                        nd.fg.pH, nd.rank.pH,
                        nrow = 3, ncol = 2, labels = c('a)', 'b)', 'c)',
                                                       'd)', 'e)', 'f)'
                        ),
                        font.label = list(size = 70,
                                          face = "plain",
                                          color ="black"))

ggsave('results analysing prior/Main_plot/Fig.2_fd_fg.svg',
       plot = Fig.2_fd_fg, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('results analysing prior/Main_plot/Fig.2_fd_rank.svg',
       plot = Fig.2_fd_rank, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)
ggsave('results analysing prior/Main_plot/Fig.2_nd_fg_rank.svg',
       plot = Fig.2_nd_fg, 
       width = 80, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

## aiiajj & aijaji

inter_all_merge_ss_i <- inter_all_merge[!duplicated(inter_all_merge[c("sp_bio_i", "plot")]),]
inter_all_merge_ss_j <- inter_all_merge[!duplicated(inter_all_merge[c("sp_bio_j", "plot")]),]
inter_all_merge_ss1 <- rbind(inter_all_merge_ss_i, inter_all_merge_ss_j)
inter_all_merge_ss1$intra_inter <- c(inter_all_merge_ss_i$aii, inter_all_merge_ss_j$ajj)
inter_all_merge_ss1$sp_bio_ij <- c(inter_all_merge_ss_i$sp_bio_i, inter_all_merge_ss_j$sp_bio_j)
inter_all_merge_ss1 <- inter_all_merge_ss1[!duplicated(inter_all_merge_ss1[c("sp_bio_ij", "plot")]),]
inter_all_merge_ss1$log.intra_inter <- log10(inter_all_merge_ss1$intra_inter)
inter_all_merge_ss1$Type <- "aii"

inter_all_merge_ss2 <- rbind(inter_all_merge, inter_all_merge)
inter_all_merge_ss2$intra_inter <- c(inter_all_merge$aij, inter_all_merge$aji)
inter_all_merge_ss2$sp_bio_ij <- c(inter_all_merge$sp_bio_i, inter_all_merge$sp_bio_j)
inter_all_merge_ss2$log.intra_inter <- log10(inter_all_merge_ss2$intra_inter)
inter_all_merge_ss2$Type <- "aij"

inter_all_merge_ss <- rbind(inter_all_merge_ss1, inter_all_merge_ss2)

#ggplot(inter_all_merge_ss, aes(x=as.factor(fertilizer), y=log(intra_inter), fill=Type)) + geom_boxplot()


#plot(log(intra_inter) ~ fertilizer, data=inter_all_merge_ss)
#boxplot(log(intra_inter) ~ N_type, data=inter_all_merge_ss)
#plot(log(intra_inter) ~ pH, data=inter_all_merge_ss)
#boxplot(log(intra_inter) ~ fg_ij2, data=inter_all_merge_ss)

mod_intra_inter_all = lm(log(intra_inter) ~ fertilizer + pH,
                         data = inter_all_merge_ss)
#par(mfrow = c(2,2))
#plot(mod_intra_inter_all)
#summary(mod_intra_inter_all)
#drop1(mod_intra_inter_all, test="Chi")
#plot_model(mod_intra_inter_all, type="pred", terms=c("fertilizer"))

intra_inter = ggplot(inter_all_merge_ss, aes(x=as.factor(fertilizer), y=log(intra_inter), fill=Type)) +
  geom_boxplot() +
  labs(x = 'Nutrient addition', y = '') +
  scale_x_discrete(breaks=c("0","1"), labels=c("CK", "Fertilised")) +
  ylab(expression(paste(log[10], "(Competition)"))) +
  scale_fill_manual(labels=c(expression("a"["ii"]), expression("a"["ij"])), values = c(2, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.text=element_text(size=70),
        legend.text.align = 0,
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        plot.margin = margin(1, 1, 1, 1, "cm"),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))


# fd
str(inter_all_merge)
mod_lgfd_all = lm(lgfd ~ N_type + P + pH + ffg_ij1 +
                    N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1, # if:e g4 o<f9ei.i"o<
                  data = inter_all_merge)

#par(mfrow = c(2,2))
#plot(mod_lgfd_all)
#summary(mod_lgfd_all)
#drop1_me(mod_lgfd_all, test="Chi")

fd.fg.N_type = plot_model(mod_lgfd_all, type="pred", terms=c("ffg_ij1", "N_type"),
                          title="", show.legend=T, legend.title="N type",
                          jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(CD)"))) +
  ylim(c(-0.10, 0.15)) +
  scale_color_manual(labels=c(expression("0"[""]^""), expression("NH"["4"]^"+"), expression("NO"["3"]^"-")), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))

fd.fg.pH = plot_model(mod_lgfd_all, type="pred", terms=c("ffg_ij1", "pH"),
                      title="", show.legend=T, legend.title="Soil pH",
                      jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(CD)"))) +
  scale_color_manual(labels=c(5.25, 5.96, 6.66), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))


## aii
inter_all_merge_s_i <- inter_all_merge[!duplicated(inter_all_merge[c("sp_bio_i", "plot", "data")]),]
inter_all_merge_s_j <- inter_all_merge[!duplicated(inter_all_merge[c("sp_bio_j", "plot", "data")]),]
inter_all_merge_s <- rbind(inter_all_merge_s_i, inter_all_merge_s_j)
inter_all_merge_s$aii <- c(inter_all_merge_s_i$aii, inter_all_merge_s_j$ajj)
inter_all_merge_s$log.aii = log10(inter_all_merge_s$aii)
inter_all_merge_s$fg_iijj <- c(inter_all_merge_s_i$fg_i, inter_all_merge_s_j$fg_j)
inter_all_merge_s$ffg_iijj <- factor(inter_all_merge_s$fg_iijj,
                                     levels = c('Grass', 'Forb', 'Legume'))
inter_all_merge_s$N_type <- factor(inter_all_merge_s$N_type)
inter_all_merge_s$P <- factor(inter_all_merge_s$P)
inter_all_merge_s$K <- factor(inter_all_merge_s$K)
inter_all_merge_s$NaMg <- factor(inter_all_merge_s$NaMg)
inter_all_merge_s$fam_iijj <- c(inter_all_merge_s_i$fam_i, inter_all_merge_s_j$fam_j)
inter_all_merge_s$sp_bio_iijj <- c(inter_all_merge_s_i$sp_bio_i, inter_all_merge_s_j$sp_bio_j)
inter_all_merge_s <- inter_all_merge_s[!duplicated(inter_all_merge_s[c("sp_bio_iijj", "plot", "data")]),]
nrow(inter_all_merge_s)
str(inter_all_merge_s)
#hist(inter_all_merge_s$aii)
#hist(log(inter_all_merge_s$aii))

# aii ~ yield (fertilizer)
mod_aii_all_1 = lm(log.aii ~ yield_cut1_trans + pH + fg_iijj,
                   data = inter_all_merge_s)
summary(mod_aii_all_1) # slope=-0.010, p<0.001
#drop1_me(mod_aii_all, test="Chi")
pre_aii_all_1 = get_model_data(mod_aii_all_1, type = 'pred', terms=c("yield_cut1_trans" ))

mod_aii_all_2 = lm(log.aii ~ N_type + P + K + NaMg + pH + fg_iijj + yield_cut1_trans,
                   data = inter_all_merge_s)
summary(mod_aii_all_2) # slope=-0.003, p=0.171
pre_aii_all_2 = get_model_data(mod_aii_all_2, type = 'pred', terms=c("yield_cut1_trans" ))

aii_yield = ggplot(NULL) + 
  geom_point(data = inter_all_merge_s,
             aes(x = yield_cut1_trans, y = log.aii),
             col ='black', size = 10, alpha = 0.1)+
  geom_line(data = pre_aii_all_1, aes(x = x,
                                      y = predicted),
            size = 2, color = '#4a8bad') + 
  geom_ribbon(data = pre_aii_all_1,
              aes(x = x,
                  y = predicted,
                  ymin = conf.low, ymax = conf.high), alpha = .3,
              fill = '#4a8bad')+
  geom_line(data = pre_aii_all_2, aes(x = x,
                                      y = predicted),
            size = 2, color = '#ffa500') + 
  geom_ribbon(data = pre_aii_all_2,
              aes(x = x,
                  y = predicted,
                  ymin = conf.low, ymax = conf.high), alpha = .3,
              fill = '#ffa500')+
  geom_text(aes(x = 52, y = 0.7,
                label = "slope=-0.003, p=0.171"),
            stat = "unique", size = 25,
            color = '#ffa500') + 
  geom_text(aes(x = 52, y = 0.4,
                label = "slope=-0.010, p<0.001"),
            stat = "unique",size = 25,
            color = '#4a8bad') +
  ylab(expression(paste(log[10], "(", a[ii], ")"))) +
  #expression("NH"["4"]^"+")
  xlab(bquote('Biomass (g/0.125 '*m^2*')')) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))
ggsave('figures/Fig.6test.svg',
       plot = aii_yield, 
       width = 60, height = 60, dpi = 300, units = 'cm',
       limitsize = F)


mod_aii_all = lm(log.aii ~ N_type + P + K + NaMg + pH + ffg_iijj +
                   N_type:P + N_type:K + N_type:NaMg + P:K + N_type:pH + P:pH + K:pH + NaMg:pH+
                   N_type:ffg_iijj + P:ffg_iijj + K:ffg_iijj + NaMg:ffg_iijj + pH:ffg_iijj,
                 data = inter_all_merge_s)

#summary(mod_aii_all)
#drop1(mod_aii_all, test="Chi")

aii.fg.N_type = plot_model(mod_aii_all, type="pred",
                           terms=c("ffg_iijj", "N_type"),
                           title="", show.legend=T,
                           legend.title="N type", jitter=0,
                           dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ii], ")"))) +
  scale_color_manual(labels=c(expression("0"[""]^""), expression("NH"["4"]^"+"), expression("NO"["3"]^"-")), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


aii.fg.pH = plot_model(mod_aii_all, type="pred",
                       terms=c("ffg_iijj", "pH"),
                       title="", show.legend=T,
                       legend.title="Soil pH",
                       jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ii], ")"))) +
  scale_color_manual(labels=c(5.25, 5.96, 6.66), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


## aij

inter_all_merge_s <- rbind(inter_all_merge, inter_all_merge)
inter_all_merge_s$aij <- c(inter_all_merge$aij, inter_all_merge$aji)
inter_all_merge_s$fg_ijji <- c(inter_all_merge$fg_ij1, inter_all_merge$fg_ji)
inter_all_merge_s$ffg_ijji= factor(inter_all_merge_s$fg_ijji,
                                   levels = c("Grass-Grass", "Grass-Forb", "Grass-Legume", "Forb-Grass", "Forb-Forb", "Forb-Legume", "Legume-Grass", "Legume-Forb", "Legume-Legume"))
inter_all_merge_s$N_type <- factor(inter_all_merge_s$N_type)
inter_all_merge_s$P <- factor(inter_all_merge_s$P)
inter_all_merge_s$K <- factor(inter_all_merge_s$K)
inter_all_merge_s$NaMg <- factor(inter_all_merge_s$NaMg)
inter_all_merge_s$fam_ijji = c(inter_all_merge$fam_ij, inter_all_merge$fam_ji)
inter_all_merge_s$log.aij = log10(inter_all_merge_s$aij)
nrow(inter_all_merge_s)
str(inter_all_merge_s)
#hist(inter_all_merge_s$aij)
#hist(log(inter_all_merge_s$aij))


# aij ~ yield (fertilizer)
mod_aij_all_1 = lm(log.aij ~ yield_cut1_trans + pH + ffg_ijji,
                   data = inter_all_merge_s)
summary(mod_aij_all_1) # slope=-0.010, p<0.001
#drop1_me(mod_aij_all, test="Chi")
pre_aij_all_1 = get_model_data(mod_aij_all_1, type = 'pred', terms=c("yield_cut1_trans" ))

mod_aij_all_2 = lm(log.aij ~ N_type + P + K + NaMg + pH + ffg_ijji + yield_cut1_trans,
                   data = inter_all_merge_s)
summary(mod_aij_all_2) # slope=-0.004, p<0.001
pre_aij_all_2 = get_model_data(mod_aij_all_2, type = 'pred', terms=c("yield_cut1_trans" ))

aij_yield = ggplot(NULL) + 
  geom_point(data = inter_all_merge_s,
             aes(x = yield_cut1_trans, y = log.aij),
             col ='black', size = 10, alpha = 0.1)+
  geom_line(data = pre_aij_all_1, aes(x = x,
                                      y = predicted),
            size = 2, color = '#4a8bad') + 
  geom_ribbon(data = pre_aij_all_1,
              aes(x = x,
                  y = predicted,
                  ymin = conf.low, ymax = conf.high), alpha = .3,
              fill = '#4a8bad')+
  geom_line(data = pre_aij_all_2, aes(x = x,
                                      y = predicted),
            size = 2, color = '#ffa500') + 
  geom_ribbon(data = pre_aij_all_2,
              aes(x = x,
                  y = predicted,
                  ymin = conf.low, ymax = conf.high), alpha = .3,
              fill = '#ffa500')+
  geom_text(aes(x = 52, y = 0.5,
                label = "slope=-0.004, p<0.001"),
            stat = "unique", size = 25,
            color = '#ffa500') + 
  geom_text(aes(x = 52, y = 0.15,
                label = "slope=-0.010, p<0.001"),
            stat = "unique",size = 25,
            color = '#4a8bad') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
  #expression("NH"["4"]^"+")
  xlab(expression('Biomass (g/0.125 '*m^2*')')) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))
ggsave('figures/Fig.6test2.svg',
       plot = aij_yield, 
       width = 60, height = 60, dpi = 300, units = 'cm',
       limitsize = F)

mod_aij_all = lm(log.aij ~ N_type + P + K + NaMg + pH + ffg_ijji +
                   N_type:P + N_type:K + N_type:NaMg + P:K + N_type:pH + P:pH + K:pH + NaMg:pH+
                   N_type:ffg_ijji + P:ffg_ijji + K:ffg_ijji + NaMg:ffg_ijji + pH:ffg_ijji,
                 data = inter_all_merge_s)

#summary(mod_aij_all)
#drop1(mod_aij_all, test="Chi")

aij.fg.N_type = plot_model(mod_aij_all, type="pred", terms=c("ffg_ijji", "N_type"), title="", show.legend=T, legend.title="N type", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
  scale_color_manual(labels=c(expression("0"[""]^""), expression("NH"["4"]^"+"), expression("NO"["3"]^"-")), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.text.align = 0,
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

aij.fg.pH = plot_model(mod_aij_all, type="pred", terms=c("ffg_ijji", "pH"),
                       title="", show.legend=T, legend.title="Soil pH",
                       jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
  scale_color_manual(labels=c(5.25, 5.96, 6.66), values = c(2, 3, 4)) +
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


Fig.3 = ggarrange(nd.fg.N_type, nd.fg.pH, intra_inter,
                  fd.fg.N_type, aii.fg.N_type, aij.fg.N_type,
                  fd.fg.pH, aii.fg.pH, aij.fg.pH,
                  nrow = 3, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                 'd)', 'e)', 'f)',
                                                 'g)', 'h)', 'i)'
                  ),
                  font.label = list(size = 80, face = "plain", color ="black"))

Fig.3_for_thesis = ggarrange(nd.N_type, nd.pH, intra_inter,
                             fd.fg.N_amount, ajj_aii.fg.N_amount, aji_aij.fg.N_amount,
                             fd.fg.pH, ajj_aii.fg.pH, aji_aij.fg.pH,
                             nrow = 3, ncol = 3, labels = c('A)', 'B)', 'C)',
                                                            'D)', 'E)', 'F)',
                                                            'G)', 'H)', 'I)'
                             ),
                             font.label = list(size = 50, face = "bold", color ="black"))

Fig.3_for_gradu_1 = ggarrange(intra_inter, nd.N_type, nd.pH,
                              nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'
                              ),
                              font.label = list(size = 50, face = "bold", color ="black"))

Fig.3_for_gradu_2 = ggarrange(fd.fg.N_type, aii.fg.N_type,
                              fd.fg.pH, aii.fg.pH,
                              nrow = 2, ncol = 2, labels = c('a)', 'b)', 'c)',
                                                             'd)'
                              ),
                              font.label = list(size = 50, face = "bold", color ="black"))

Fig.6 = ggarrange(aii_yield, aij_yield,
                  nrow = 1, ncol = 2, labels = c('a)', 'b)'
                  ),
                  font.label = list(size = 80, face = "plain", color ="black"))

ggsave('figures/Fig.3.svg',
       plot = Fig.3, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.6.svg',
       plot = Fig.6, 
       width = 120, height = 60, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.3_for_thesis.svg',
       plot = Fig.3_for_thesis, 
       width = 120, height = 120, dpi = 300, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.3_for_gradu_1.svg',
       plot = Fig.3_for_gradu_1, 
       width = 160, height = 60, dpi = 300, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.3_for_gradu_2.svg',
       plot = Fig.3_for_gradu_2, 
       width = 160, height = 100, dpi = 300, units = 'cm',
       limitsize = F)

