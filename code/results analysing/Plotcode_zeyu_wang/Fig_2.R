setwd("D:\\PG\\2023\\pic_4.23\\Plot_code")
load("D:\\PG\\2023\\pic_4.23\\data\\inter_all_merge_sp_clear.rdata")
#### Community level
### r
source('plot_function.R')
library(lme4)
library(lmerTest)
library(ggeffects)
library(MuMIn)
library(ggplot2)
library(dplyr)
library(ggpubr)
unique(inter_all_merge_sp_clear$rank_status_i)
inter_all_merge_sp_clear_s = inter_all_merge_sp_clear %>%
  group_by(N_type, P, K, NaMg, pH,
           fg_i, rank_status_i,
           plot, sp_bio_i) %>%
  summarise_at(vars('r_i'),
               mean, na.rm = T)

unique(inter_all_merge_sp_clear_s$rank_status_i)
hist(inter_all_merge_sp_clear_s$r_i)
inter_all_merge_sp_clear_s$sqrt.r_i = sqrt(inter_all_merge_sp_clear_s$r_i)
inter_all_merge_sp_clear_s$fg_i = as.factor(inter_all_merge_sp_clear_s$fg_i)
inter_all_merge_sp_clear_s$rank_status_i = as.factor(inter_all_merge_sp_clear_s$rank_status_i)
plot(inter_all_merge_sp_clear_s$r_i)

## modelling
mod_r_i_single = lm(r_i ~ N_type + P + pH + fg_i + rank_status_i,
                    data = inter_all_merge_sp_clear_s)
par(mfrow = c(2,2))
plot(mod_r_i_single)
summary(mod_r_i_single)

mod_r_i_single_lme_ml = lmer(r_i ~ N_type + P + pH + fg_i + rank_status_i + (1|sp_bio_i),
                             data = inter_all_merge_sp_clear_s, REML = F)

bbmle::AICtab(mod_r_i_single, mod_r_i_single_lme_ml) ## choose the lmer, the lower AIC (even negative)
anova(mod_r_i_single_lme_ml, mod_r_i_single) ## choose the lmer, the lower devience (even negative)

mod_r_i_single_lme_reml = lmer(r_i ~ N_type + P + pH + fg_i + rank_status_i + (1|sp_bio_i),
                               data = inter_all_merge_sp_clear_s, REML = T)

## check model Linearity Independence Normality Equal variances, it's ok!
par(mfrow = c(2,2))
plot(fitted(mod_r_i_single_lme_reml),
     resid(mod_r_i_single_lme_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_r_i_single_lme_reml))
qqnorm(resid(mod_r_i_single_lme_reml))
performance::check_model(mod_r_i_single_lme_reml)

#summary(mod_r_i_all_lme, ddf = 'Kenward-Roger') ## no difference between LRT and Kenward-Roger
summary(mod_r_i_single_lme_ml)
summary(mod_r_i_single_lme_reml)
anova(mod_r_i_single_lme_reml)
r.squaredGLMM(mod_r_i_single_lme_reml)
r.squaredGLMM(mod_r_i_single_lme_ml)

qqnorm(resid(mod_r_i_single_lme_reml))

plot(mod_r_i_single_lme_reml)

#### Get the model predictive value
dd = insight::get_data(mod_r_i_single_lme_reml, source = "frame")

newdat_N_type = data.frame(N_type = unique(inter_all_merge_sp_clear_s$N_type),
                           P=unique(inter_all_merge_sp_clear_s$P)[1],
                           pH = mean(dd$pH),
                           fg_i = unique(inter_all_merge_sp_clear_s$fg_i)[1],
                           rank_status_i = unique(inter_all_merge_sp_clear_s$rank_status_i)[1]
)

mod_r_i_single_lme_N_type_pre = predict_me(mod_r_i_single_lme_reml,
                                           newdata = newdat_N_type,
                                           terms = c('N_type'))

newdat_P = data.frame(N_type = unique(inter_all_merge_sp_clear_s$N_type)[1],
                      P=unique(inter_all_merge_sp_clear_s$P),
                      pH = mean(dd$pH),
                      fg_i = unique(inter_all_merge_sp_clear_s$fg_i)[1],
                      rank_status_i = unique(inter_all_merge_sp_clear_s$rank_status_i)[1]
)

mod_r_i_single_lme_P_pre = predict_me(mod_r_i_single_lme_reml,
                                      newdata = newdat_P,
                                      terms = c('P'))

newdat_pH = data.frame(N_type = unique(inter_all_merge_sp_clear_s$N_type)[1],
                       P = unique(inter_all_merge_sp_clear_s$P)[1],
                       pH = sort(unique(dd$pH)),
                       fg_i = unique(inter_all_merge_sp_clear_s$fg_i)[1],
                       rank_status_i = unique(inter_all_merge_sp_clear_s$rank_status_i)[1]
)

mod_r_i_single_lme_pH_pre = predict_me(mod_r_i_single_lme_reml,
                                       newdata = newdat_pH,
                                       terms = c('pH'))

# CI polygon
mod_r_i_single_lme_pH_pre_polygon = as.data.frame(matrix(data = 0,
                                                         nrow = (2*nrow(mod_r_i_single_lme_pH_pre)+1),
                                                         ncol = 2))
colnames(mod_r_i_single_lme_pH_pre_polygon) = c('X','Y')
count = 1
for(i in seq(1,nrow(mod_r_i_single_lme_pH_pre))){
  mod_r_i_single_lme_pH_pre_polygon$X[count] = mod_r_i_single_lme_pH_pre$pH[i]
  mod_r_i_single_lme_pH_pre_polygon$Y[count] = mod_r_i_single_lme_pH_pre$conf.high[i]
  count = count + 1
}
for(i in seq(nrow(mod_r_i_single_lme_pH_pre),1,-1)){
  mod_r_i_single_lme_pH_pre_polygon$X[count] = mod_r_i_single_lme_pH_pre$pH[i]
  mod_r_i_single_lme_pH_pre_polygon$Y[count] = mod_r_i_single_lme_pH_pre$conf.low[i]
  count = count + 1
}
mod_r_i_single_lme_pH_pre_polygon$X[count] = mod_r_i_single_lme_pH_pre$pH[1]
mod_r_i_single_lme_pH_pre_polygon$Y[count] = mod_r_i_single_lme_pH_pre$conf.high[1]

##### Draw single factor plot
r.N_type = ggplot()+
  geom_jitter(data = inter_all_merge_sp_clear_s, mapping = aes(x = N_type,
                                                               y = r_i,
                                                               color = N_type),
              width = 0.35,shape = 20,stroke = 0, size = 10,
              alpha = 0.15)+
  geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = N_type,
                                                               y = r_i,
                                                               color = N_type),
              width = 1.1,alpha = 0,size = 1.5)+
  scale_color_manual(values = c("#00ba38", "#56b4e9","#e69f00"))+
  geom_point(data = mod_r_i_single_lme_N_type_pre,
             mapping = aes(x = N_type, y = line),
             size=8,color = '#999999', fill= '#999999', shape = 21)+
  geom_errorbar(data = mod_r_i_single_lme_N_type_pre, mapping = aes(x = N_type,
                                                                    ymin = conf.low,
                                                                    ymax = conf.high),
                width = 0.1, linewidth = 2, color = '#999999')+
  labs(x = 'Treatment', y = 'r') +
  scale_x_discrete(labels = c("Control",
                              expression("NH"["4"]^"+"),
                              expression("NO"["3"]^"-"))) +
  scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
  theme_custom()

r.P = ggplot()+
  geom_jitter(data = inter_all_merge_sp_clear_s, mapping = aes(x = P, y = r_i, color = P),
              width = 0.35,shape = 20,stroke = 0, size = 10, alpha = 0.15)+
  geom_violin(data = inter_all_merge_sp_clear_s, mapping = aes(x = P, y = r_i, color = P),
              width = 1,alpha = 0,size = 1.5)+
  scale_color_manual(values = c("#00ba38", "#9e4f97"))+
  geom_point(data = mod_r_i_single_lme_P_pre, mapping = aes(x = P, y = line),
             size=8,color = '#999999', fill= '#999999', shape = 21)+
  geom_errorbar(data = mod_r_i_single_lme_P_pre,
                mapping = aes(x = P, ymin = conf.low,
                              ymax = conf.high),
                width = 0.1,linewidth = 2,color = '#999999')+
  scale_x_continuous(limits = c(0.4,3.6),breaks = c(1,2,3),labels = c('Height','DBH','Biomass'),expand = c(0,0))+
  labs(x = 'Treatment', y = '') +
  scale_x_discrete(labels = c("Control",
                              "P")) +
  scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
  theme_custom()
ggsave('r.P.svg',
  plot = r.P, 
  width = 40, height = 40, dpi = 600, units = 'cm',
  limitsize = F)
r.pH = ggplot()+
  geom_point(inter_all_merge_sp_clear_s, mapping = aes(x = pH, y = r_i),
             shape = 20,stroke = 0,color = '#111111', size = 10,  alpha = 0.4)+
  geom_line(data = mod_r_i_single_lme_pH_pre,
            mapping = aes(x = pH, y = line),size = 2,color = 'black')+
  geom_polygon(data = mod_r_i_single_lme_pH_pre_polygon,
               mapping = aes(x = X, y = Y),size = 0.5,fill = 'black',alpha = 0.3)+
  scale_x_reverse() +
  labs(x = 'Soil pH', y = '')+
  scale_y_continuous(limits = c(0, 4.5), breaks = c(1, 2, 3, 4)) +
  theme_custom()
Fig.N_type = ggarrange(r.N_type, r.P, r.pH,
                         nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'),
                         font.label = list(size = 70,
                                           face = "plain",
                                           color ="black"))
ggsave('Fig.N_type.svg',
       plot = Fig.N_type, 
       width = 120, height = 40, dpi = 600, units = 'cm',
       limitsize = F)
####################### All factors #############################
############1.Don't merge NH4 and NO3!
#### Build the model for interaction between fertilization and rank_status ####
unique(inter_all_merge_sp_clear_s$rank_status_i)
mrg.forrank = lmer(r_i ~ N_type + P + pH + rank_status_i + 
                     N_type:rank_status_i + P:rank_status_i + pH:rank_status_i
                   +(1|sp_bio_i),
                   data = inter_all_merge_sp_clear_s,
                   REML = F) 
summary(mrg.forrank)

mrg.forrank_1 = lm(r_i ~ N_type + P + pH + rank_status_i + 
                     N_type:rank_status_i + P:rank_status_i + pH:rank_status_i,
                   data = inter_all_merge_sp_clear_s) 
summary(mrg.forrank_1)


bbmle::AICtab(mrg.forrank, mrg.forrank_1) ## choose the lmer, the lower AIC (even negative)
anova(mrg.forrank, mrg.forrank_1) ## choose the lmer, the lower devience (even negative)

mrg.forrank_reml = lmer(r_i ~ N_type + P + pH + rank_status_i + 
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
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

##### Build the model for interaction between fertilize and Functional groups ####
mrg.forfg = lmer(r_i ~ N_type + P + pH + fg_i + 
                   N_type:fg_i + P:fg_i + pH:fg_i
                 +(1|sp_bio_i),
                 data = inter_all_merge_sp_clear_s,
                 REML = F) 
summary(mrg.forfg)

mrg.forfg_1 = lm(r_i ~ N_type + P + pH + fg_i + 
                   N_type:fg_i + P:fg_i + pH:fg_i,
                 data = inter_all_merge_sp_clear_s) 
summary(mrg.forfg_1)


bbmle::AICtab(mrg.forfg, mrg.forfg_1) ## choose the lmer, the lower AIC (even negative)
anova(mrg.forfg, mrg.forfg_1) ## choose the lmer, the lower devience (even negative)

mrg.forfg_reml = lmer(r_i ~ N_type + P + pH + fg_i + 
                        N_type:fg_i + P:fg_i + pH:fg_i
                      +(1|sp_bio_i),
                      data = inter_all_merge_sp_clear_s,
                      REML = T)

summary(mrg.forfg_reml)

### Check mrg.forfg_reml model Linearity&Independence&Normality and Equal variances,
### it's ok!
par(mfrow = c(2,2))
plot(fitted(mrg.forfg_reml),
     resid(mrg.forfg_reml, type = "pearson"),
     col = "blue")
hist(resid(mrg.forfg_reml))
qqnorm(resid(mrg.forfg_reml))
performance::check_model(mrg.forfg_reml)

######## draw mrg.forfg_reml model effects
pre_mod_fg_N = as.data.frame(ggpredict(mrg.forfg_reml,
                                       terms=c("fg_i", "N_type"),
                                       type = 'fixed'))
colnames(pre_mod_fg_N)[6] = 'treat'

pre_mod_fg_P = as.data.frame(ggpredict(mrg.forfg_reml,
                                       terms=c("fg_i","P"),
                                       type = 'fixed'))
colnames(pre_mod_fg_P)[6] = 'treat'
pre_mod_fg_P$treat <- as.numeric(pre_mod_fg_P$treat)
pre_mod_fg_P[pre_mod_fg_P$treat == 1,]$treat = 'Control'
pre_mod_fg_P[pre_mod_fg_P$treat == 2,]$treat = 'P'
pre_mod_fg_P$treat
v = c(3.6, 4.1, 4.6, 5.1, 5.6, 6.1, 6.6)
pre_mod_fg_pH = as.data.frame(ggpredict(mrg.forfg_reml,
                                        terms=c("fg_i", "pH[v]"),
                                        type = 'fixed'))
colnames(pre_mod_fg_pH)[6] = 'pH'
colnames(pre_mod_fg_pH)[1] = 'fg'
pre_mod_fg_pH$pH = as.numeric(as.character(pre_mod_fg_pH$pH))


r.fg.N = ggplot() +  
  geom_point(data = pre_mod_fg_N,
             mapping = aes(x = x, y = predicted, color = treat,
                           fill = treat),
             size=15, shape=21, 
             position = position_dodge(width = 0.6))+
  
  scale_color_manual(labels=c('Control',
                              expression("NH"["4"]^"+"), expression("NO"["3"]^"-")), values = c("#00ba38", "#56b4e9","#e69f00"))+
  scale_fill_manual(labels=c('Control',
                             expression("NH"["4"]^"+"), expression("NO"["3"]^"-")), values = c("#00ba38", "#56b4e9","#e69f00")) +
  geom_errorbar(data = pre_mod_fg_N,
                aes(x = x, ymin = conf.low,
                    ymax = conf.high, color = treat),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Functional group', y ='r')+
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
r.fg.N

r.fg.P = ggplot() + 
  geom_point(data = pre_mod_fg_P,
             mapping = aes(x = x, y = predicted, color = treat,
                           fill = treat),
             size=15, shape=21, 
             position = position_dodge(width = 0.6))+
  scale_color_manual(values = c("#00ba38", "#9e4f97")) +
  scale_fill_manual(values = c("#00ba38", "#9e4f97")) +
  geom_errorbar(data = pre_mod_fg_P,
                aes(x = x, ymin = conf.low,
                    ymax = conf.high, color = treat),
                width = 0.4,linewidth = 2,
                position = position_dodge(width = 0.6))+
  scale_x_discrete() +
  labs(x = 'Functional group', y = '')+
  #scale_y_continuous(limits = c(2, 3), breaks = c(2, 2.5, 3)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.position = c(0.18,0.11),
        legend.text = element_text(size = 60),
        legend.box.background = element_rect(fill =NA ,color = 'white',linetype = 1, size = 1),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0,color="black"),
        axis.text.y = element_text(angle = 0, vjust = 0.5,color="black"),
        axis.title.x = element_text(margin=margin(t=20),face = 'bold'),
        axis.title.y = element_text(margin=margin(t=20)))
r.fg.P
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
  labs(x = 'Soil pH', y = '')+
  scale_x_continuous(limits = c(3.5, 7), breaks = c(4,5,6,7)) +
  scale_x_reverse() +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        legend.position = c(0.18,0.15),
        legend.text = element_text(size = 60),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0,color="black"),
        axis.text.y = element_text(angle = 0, vjust = 0.5,color="black"),
        axis.title.x = element_text(margin=margin(t=20),face = 'bold'),
        axis.title.y = element_text(margin=margin(t=20)))
r.fg.pH
#### Merge plots
library(ggpubr)
Fig.2_N_type = ggarrange(r.N_type, r.P, r.pH,
                         
                         r.fg.N, r.fg.P, r.fg.pH,
                         nrow = 2, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                        'd)', 'e)', 'f)'
                         ),
                         font.label = list(size = 70,
                                           face = "plain",
                                           color ="black"))


ggsave("Fig.2.svg",
       plot = Fig.2_N_type, 
       width = 120, height = 80, dpi = 600, units = 'cm',
       limitsize = F)
