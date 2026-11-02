#### Clear work place ####
rm(list = ls())

setwd("D:/R projects/Park Grass")

source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')
source('D:/R projects/Park Grass/data preparation/PG background data.R')

# Package management
# list of packages
requirements = c("lme4", "lmerTest", "ggeffects", "sjPlot", "MuMIn", 
                 "devEMF", "ggplot2", "cowplot", "ggpubr",
                 "sjPlot", "stringr", "dplyr", "svglite", "export", "glmmTMB")
# Load the required packages, or if a package is not available, install from CRAN
lapply(requirements, function(x) {
  if(!require(x, character.only = T)){
    install.packages(x)
  }
})


load("results analysing prior/Plot_code_2025_05/all_pre_ab_merge_focal_ricker_logn1_allsp.rdata")
colnames(all_pre_ab_merge_focal)[which(colnames(all_pre_ab_merge_focal) == 'ph')] = 'pH'
colnames(all_pre_ab_merge_focal)[which(colnames(all_pre_ab_merge_focal) == 'nd')] = 'nd_focal'
colnames(all_pre_ab_merge_focal)[which(colnames(all_pre_ab_merge_focal) == 'lgfd')] = 'lgfd_focal'
colnames(all_pre_ab_merge_focal)[which(colnames(all_pre_ab_merge_focal) == 'ablgfd')] = 'ablgfd_focal'
colnames(all_pre_ab_merge_focal)

str(all_pre_ab_merge_focal)
all_pre_ab_merge_focal$real_data = as.numeric(all_pre_ab_merge_focal$real_data)
all_pre_ab_merge_focal$ra_e = as.numeric(all_pre_ab_merge_focal$ra_e)
all_pre_ab_merge_focal$ra_m = as.numeric(all_pre_ab_merge_focal$ra_m)
all_pre_ab_merge_focal$loss_all_year = as.numeric(all_pre_ab_merge_focal$loss_all_year)
all_pre_ab_merge_focal$loss_end_year = as.numeric(all_pre_ab_merge_focal$loss_end_year)

# set the absence relative abundance (ra) of plots as 0
all_pre_ab_merge_focal[is.na(all_pre_ab_merge_focal$ra_e),]$ra_e = 0
all_pre_ab_merge_focal[is.na(all_pre_ab_merge_focal$ra_m),]$ra_m = 0

hist(all_pre_ab_merge_focal$ra_e)
hist(all_pre_ab_merge_focal$ra_m)

### add the functional group

all_pre_ab_merge_focal$fg = 'none'
all_pre_ab_merge_focal[all_pre_ab_merge_focal$species %in% Grass,]$fg = 'Grass'
all_pre_ab_merge_focal[all_pre_ab_merge_focal$species %in% Forb,]$fg = 'Forb'
all_pre_ab_merge_focal[all_pre_ab_merge_focal$species %in% Legume,]$fg = 'Legume'

colors_2d = c("#EFBB24", "#3A8FB7")
colors_3d = c("#EFBB24", "#3A8FB7", "#1B813E")

all_pre_ab_merge_focal_sp = split(all_pre_ab_merge_focal,
                                  all_pre_ab_merge_focal$species)

all_pre_ab_merge_focal_sp_add_real_prop_l = lapply(all_pre_ab_merge_focal_sp, function(x){
  #sp1 = all_pre_ab_merge_focal_sp[[1]]
  sp1 = x
  real_data_prop = nrow(sp1 %>% filter(real_data == 1))/nrow(sp1)
  sp1$real_data_prop = real_data_prop 
  
  return(sp1)
})
all_pre_ab_merge_focal = data.table::rbindlist(all_pre_ab_merge_focal_sp_add_real_prop_l)


#### load data derived from best model: ricker_log
setwd("D:/R projects/Park Grass")


#### relative_abundance ~ r+nd+fd ##########
mod_all_ra_sp_focal_4 = lmer(ra_m ~ r + nd_focal + ablgfd_focal
                              + (1|plot)  + (1|species),
                              data = (all_pre_ab_merge_focal %>% 
                               filter(ra_m != 0)))
summary(mod_all_ra_sp_focal_4)
plot_model(mod_all_ra_sp_focal_4, type = 'pred', show.data = T)

mod_all_ra_sp_focal_5 = lmer(ra_m ~ r + nd_focal + lgfd_focal
                              + (1|plot)  + (1|species),
                              data = (all_pre_ab_merge_focal %>% 
                                        filter(ra_m != 0)))
summary(mod_all_ra_sp_focal_5)
plot_model(mod_all_ra_sp_focal_5, type = 'pred', show.data = T)

mod_all_ra_sp_focal_6 = lmer(ra_m ~ r + nd_focal + ablgfd_focal
                             + (1|plot)  + (1|species),
                             data = all_pre_ab_merge_focal)
summary(mod_all_ra_sp_focal_6)
plot_model(mod_all_ra_sp_focal_6, type = 'pred', show.data = T)

mod_all_ra_sp_focal_7 = lmer(ra_m ~ r + nd_focal + lgfd_focal
                             + (1|plot)  + (1|species),
                             data = all_pre_ab_merge_focal)
summary(mod_all_ra_sp_focal_7)
plot_model(mod_all_ra_sp_focal_7, type = 'pred', show.data = T)


#### survivor ~ r+nd+fd ##########
mod_all_ab_sp_focal_4 = glmer(survive ~ r + nd_focal + ablgfd_focal
                              + (1|plot)  + (1|species),
                            data = all_pre_ab_merge_focal,
                            family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_4)

mod_all_ab_sp_focal_5 = glmer(survive ~ r + nd_focal + lgfd_focal
                              + (1|plot)  + (1|species),
                              data = all_pre_ab_merge_focal,
                              family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_5)

## get predicted presence probabilities 
new_data = data.frame(r = all_pre_ab_merge_focal_treat[,c('r')],
                      ablgfd_focal = mean(all_pre_ab_merge_focal_treat[,c('ablgfd_focal')]),
                      nd_focal = mean(all_pre_ab_merge_focal_treat[,c('nd_focal')]))
log_odds = predict(mod_all_ab_sp_focal_4,
                   newdata = all_pre_ab_merge_focal_treat[,c('r', 'ablgfd_focal', 'nd_focal')],
        re.form = NA, type = "link")
surv_prob = plogis(log_odds)
all_pre_ab_merge_focal_treat_all = cbind(all_pre_ab_merge_focal_treat,
                                         surv_prob)
hist(all_pre_ab_merge_focal_treat_all$surv_prob)
plot(all_pre_ab_merge_focal_treat_all$surv_prob,
     all_pre_ab_merge_focal_treat_all$survive)


all_pre_ab_merge_focal_treat_loss = all_pre_ab_merge_focal_treat_all %>%
  mutate(predicted_loss = ifelse(surv_prob > 0.5, 1, 0)) %>% 
  filter(!is.na(predicted_loss) & survive == 0)

sum(all_pre_ab_merge_focal_treat_loss$survive == all_pre_ab_merge_focal_treat_loss$predicted_loss)
## cannot precisely describing the loss outcomes,
## but there is strong positive correlation between predicted survival probabilities and 
## observed loss.

all_pre_ab_merge_focal_treat_all = all_pre_ab_merge_focal_treat_all %>% 
  mutate(observed_loss = ifelse(survive>0, 0, 1)) %>% 
  mutate(predicted_loss = 1-surv_prob)

mod_loss_ob_pred = glmer(observed_loss ~ predicted_loss
                          + (1|plot)  + (1|species),
                          data = all_pre_ab_merge_focal_treat_all,
                          family = binomial(link = 'logit'))
summary(mod_loss_ob_pred)



## diagnose this model
car::vif(mod_all_ab_sp_focal_4) # no colineriy problems

par(mfrow = c(2,2))
plot(fitted(mod_all_ab_sp_focal_4),
     resid(mod_all_ab_sp_focal_4, type = "pearson"),
     col = "blue")
hist(resid(mod_all_ab_sp_focal_4))
qqnorm(resid(mod_all_ab_sp_focal_4))
performance::check_model(mod_all_ab_sp_focal_4)
summary(mod_all_ab_sp_focal_4)
r.squaredGLMM(mod_all_ab_sp_focal_4)

# predict data for r 
plot_model(mod_all_ab_sp_focal_4, type = 'pred', terms = 'r')
max(all_pre_ab_merge_focal$r)
min(all_pre_ab_merge_focal$r)
v = seq(-9, 6, 0.01)
pre_mod_01_r = as.data.frame(ggpredict(mod_all_ab_sp_focal_4,
                                       terms=c("r[v]"),
                                       type = 'fixed'))
colnames(pre_mod_01_r)[1] = 'r'
pre_mod_01_r$r = as.numeric(as.character(pre_mod_01_r$r))

# predict data for nd 
plot_model(mod_all_ab_sp_focal_4, type = 'pred', terms = 'nd_focal')
max(all_pre_ab_merge_focal$nd_focal)
min(all_pre_ab_merge_focal$nd_focal)
v = seq(0, 1.25, 0.01)
pre_mod_01_nd_focal = as.data.frame(ggpredict(mod_all_ab_sp_focal_4,
                                       terms=c("nd_focal[v]"),
                                       type = 'fixed'))
colnames(pre_mod_01_nd_focal)[1] = 'nd_focal'
pre_mod_01_nd_focal$nd_focal = as.numeric(as.character(pre_mod_01_nd_focal$nd_focal))

# predict data for abs(fd)
plot_model(mod_all_ab_sp_focal_4, type = 'pred', terms = 'ablgfd_focal')
unique(all_pre_ab_merge_focal$ablgfd_focal)
min(all_pre_ab_merge_focal$ablgfd_focal)
v = seq(0, 1.5, 0.01)
pre_mod_01_ablgfd_focal = as.data.frame(ggpredict(mod_all_ab_sp_focal_4,
                                              terms=c("ablgfd_focal[v]"),
                                              type = 'fixed'))
colnames(pre_mod_01_ablgfd_focal)[1] = 'ablgfd_focal'
pre_mod_01_ablgfd_focal$ablgfd_focal = as.numeric(as.character(pre_mod_01_ablgfd_focal$ablgfd_focal))


all_pre_ab_merge_focal$real_data = factor(all_pre_ab_merge_focal$real_data,
                                          levels = c(0,1))


# predict data for observed loss probabilities
max(all_pre_ab_merge_focal_treat_all$predicted_loss, na.rm = T)
min(all_pre_ab_merge_focal_treat_all$predicted_loss, na.rm = T)
v = seq(0.01087529, 0.9990035, 0.01)
pre_mod_loss_ob_pred = as.data.frame(ggpredict(mod_loss_ob_pred,
                                                  terms=c("predicted_loss[v]"),
                                                  type = 'fixed'))
colnames(pre_mod_loss_ob_pred)[1] = 'predicted_loss'
pre_mod_loss_ob_pred$predicted_loss = as.numeric(as.character(pre_mod_loss_ob_pred$predicted_loss))


(pre_01_r = ggplot() +
  #ggtitle('all data_r+nd+fd') +
  #geom_rug(sides = "b", size = 1) +
  geom_jitter(data = all_pre_ab_merge_focal, mapping = aes(x = r,
                                                           y = survive,
                                                           color = real_data),
              width = 0.2, height = 0.2, shape = 21, stroke = 8, size = 15,
              alpha = 0.5)+
  geom_ribbon(data = pre_mod_01_r, aes(x = r,
                                       y = predicted,
                                       ymin = conf.low,
                                       ymax = conf.high),
              alpha = .5) +
  geom_line(data = pre_mod_01_r, 
            linewidth = 4,
            aes(x = r,
                y = predicted))+
  labs(x = 'r', y = 'Presence probability')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
  scale_fill_manual(values=rev(colors_3d[1:2]),
                    labels = c('Predicted data',
                               'Raw data'))+
  scale_color_manual(values=rev(colors_3d[1:2]),  
                     labels = c('Predicted data',
                                'Raw data'))+
  theme_regular()+ 
  theme(legend.position = 'none',
        legend.title = element_blank(),
        legend.background = element_blank(),
        legend.key = element_blank()))


(pre_01_nd_focal = ggplot() +
  #ggtitle('all data_r+nd+fd') +
  #geom_rug(sides = "b", size = 1) +
  geom_jitter(data = all_pre_ab_merge_focal, mapping = aes(x = nd_focal,
                                                           y = survive,
                                                           color = real_data),
              width = 0.2, height = 0.2, shape = 21,stroke = 8, size = 15,
              alpha = 0.5)+
  geom_ribbon(data = pre_mod_01_nd_focal, aes(x = nd_focal,
                                       y = predicted,
                                       ymin = conf.low,
                                       ymax = conf.high),
              alpha = .5) +
  geom_line(data = pre_mod_01_nd_focal, 
            aes(x = nd_focal,
                y = predicted),
            linewidth = 4,
            linetype = 2)+
  labs(x = 'ND', y = '  ')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
  scale_fill_manual(values=rev(colors_3d[1:2]),
                    labels = c('Predicted data',
                               'Raw data'))+
  scale_color_manual(values=rev(colors_3d[1:2]),  
                     labels = c('Predicted data',
                                'Raw data'))+
  theme_regular()+ 
  theme(legend.position = 'none',
        legend.title = element_blank(),
        legend.background = element_blank(),
        legend.key = element_blank()))

(pre_01_ablgfd_focal = ggplot() +
  #ggtitle('all data_r+ablgfd+fd') +
  #geom_rug(sides = "b", size = 1) +
  geom_jitter(data = all_pre_ab_merge_focal, mapping = aes(x = ablgfd_focal,
                                                           y = survive,
                                                           color = real_data),
              width = 0.2, height = 0.2, shape = 21,stroke = 8, size = 15,
              alpha = 0.5)+
  geom_ribbon(data = pre_mod_01_ablgfd_focal, aes(x = ablgfd_focal,
                                              y = predicted,
                                              ymin = conf.low,
                                              ymax = conf.high),
              alpha = .5) +
  geom_line(data = pre_mod_01_ablgfd_focal, 
            aes(x = ablgfd_focal,
                y = predicted),
            linewidth = 4,
            linetype = 1)+
  scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
  labs(x = 'abs(log10(FD))', y = 'Presence probability')+
  scale_fill_manual(values=rev(colors_3d[1:2]),
                    labels = c('Predicted data',
                               'Raw data'))+
  scale_color_manual(values=rev(colors_3d[1:2]),  
                     labels = c('Predicted data',
                                'Raw data'))+
  theme_regular()+ 
  theme(legend.position = c(0.5, 0.5),
        legend.title = element_blank(),
        legend.backgrouablgfd = element_blank(),
        legend.key = element_blank()))

(pre_loss_ob_pred = ggplot() +
    #ggtitle('all data_r+ablgfd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal_treat_all, mapping = aes(x = predicted_loss,
                                                             y = observed_loss),
                width = 0.2, height = 0.2, stroke = 1, size = 15,
                alpha = 0.5, color = "grey50",)+
    geom_ribbon(data = pre_mod_loss_ob_pred, aes(x = predicted_loss,
                                                    y = predicted,
                                                    ymin = conf.low,
                                                    ymax = conf.high),
                alpha = .5, fill = 'darkgrey', alpha = 0.5) +
    geom_line(data = pre_mod_loss_ob_pred, 
              aes(x = predicted_loss,
                  y = predicted),
              linewidth = 4,
              linetype = 1,color = 'black')+
    scale_x_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    labs(x = 'Predicted loss probability', y = 'Observed loss probability')+
    theme_regular()+ 
    theme(legend.position = c(0.5, 0.5),
          legend.title = element_blank(),
          legend.backgrouablgfd = element_blank(),
          legend.key = element_blank()))


#### survivor ~ r_nlm+nd+fd ##########
all_pre_ab_merge_focal_0.2 = all_pre_ab_merge_focal %>% 
  filter(real_data_prop > 0.2)

all_pre_ab_merge_focal_0.3 = all_pre_ab_merge_focal %>% 
  filter(real_data_prop > 0.3)

all_pre_ab_merge_focal_0.4 = all_pre_ab_merge_focal %>% 
  filter(real_data_prop > 0.4)

all_pre_ab_merge_focal_0.5 = all_pre_ab_merge_focal %>% 
  filter(real_data_prop > 0.5)

all_pre_ab_merge_focal_0.6 = all_pre_ab_merge_focal %>% 
  filter(real_data_prop > 0.6)

#all_pre_ab_merge_focal_c = all_pre_ab_merge_focal %>% 
#  filter(!is.na(r_nlm))

all_pre_ab_merge_focal_real = all_pre_ab_merge_focal %>% 
  filter(real_data == 1)

plot(all_pre_ab_merge_focal_real$lgfd_focal, 
     all_pre_ab_merge_focal_real$survive)
plot(all_pre_ab_merge_focal_real$r, 
     all_pre_ab_merge_focal_real$survive)

plot(all_pre_ab_merge_focal_0.2$lgfd_focal, 
     jitter(all_pre_ab_merge_focal_0.2$survive, factor = 1.5))

plot(all_pre_ab_merge_focal_0.2$r, 
     jitter(all_pre_ab_merge_focal_0.2$survive, factor = 1.5))

plot(all_pre_ab_merge_focal_0.2$r_nlm, 
     jitter(all_pre_ab_merge_focal_0.2$survive, factor = 1.5))

mod_all_ab_sp_focal_0.2 = glmer(survive ~ r_nlm + nd_focal + lgfd_focal
                              + (1|species) ,
                              data = all_pre_ab_merge_focal_0.2,
                              family = binomial(link = 'logit'))
length(unique(all_pre_ab_merge_focal_0.2$species))
# retain 42 species, showing it in the main text
summary(mod_all_ab_sp_focal_0.2)

mod_all_ab_sp_focal_0.3 = glmer(survive ~ r_nlm + nd_focal + lgfd_focal
                              + (1|species),
                              data = all_pre_ab_merge_focal_0.3,
                              family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_0.3)

mod_all_ab_sp_focal_0.4 = glmer(survive ~ r_nlm + nd_focal + lgfd_focal
                              + (1|species),
                              data = all_pre_ab_merge_focal_0.4,
                              family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_0.4)

mod_all_ab_sp_focal_0.5 = glmer(survive ~ r_nlm + nd_focal + lgfd_focal
                                + (1|species),
                                data = all_pre_ab_merge_focal_0.5,
                                family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_0.5)

mod_all_ab_sp_focal_0.6 = glmer(survive ~ r_nlm + nd_focal + lgfd_focal
                                + (1|species),
                                data = all_pre_ab_merge_focal_0.6,
                                family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_0.6)


## get predicted presence probabilities
all_pre_ab_merge_focal_treat_0.2 = all_pre_ab_merge_focal_0.2 %>% filter(dim != 0)

new_data = data.frame(r = all_pre_ab_merge_focal_treat_0.2[,c('r_nlm')],
                      ablgfd_focal = mean(all_pre_ab_merge_focal_treat_0.2[,c('lgfd_focal')]),
                      nd_focal = mean(all_pre_ab_merge_focal_treat_0.2[,c('nd_focal')]))

log_odds = predict(mod_all_ab_sp_focal_0.2,
                   newdata = all_pre_ab_merge_focal_treat_0.2[,c('r_nlm',
                                                                 'lgfd_focal',
                                                                 'nd_focal')],
                   re.form = NA, type = "link")
surv_prob = plogis(log_odds)
all_pre_ab_merge_focal_treat_all = cbind(all_pre_ab_merge_focal_treat_0.2,
                                         surv_prob)
hist(all_pre_ab_merge_focal_treat_all$surv_prob)
plot(all_pre_ab_merge_focal_treat_all$surv_prob,
     all_pre_ab_merge_focal_treat_all$survive)


all_pre_ab_merge_focal_treat_surv = all_pre_ab_merge_focal_treat_all %>%
  mutate(predicted_surv = ifelse(surv_prob > 0.5, 1, 0)) %>% 
  mutate(pred_right = ifelse(predicted_surv == survive, 1, 0)) %>%
  filter(!is.na(predicted_surv) & survive == 0)

all_pre_ab_merge_focal_treat_surv_summary = all_pre_ab_merge_focal_treat_surv %>%
  mutate(loss = survive + 1) %>% 
  group_by(treat) %>% 
  summarise_at(c('loss', 'pred_right'), function(x){y = sum(x, na.rm = T)}) %>% 
  tidyr::pivot_longer(cols = c('loss', 'pred_right'), 
                      values_to = 'value', names_to = 'components')


ggthemr::ggthemr(palette = "fresh", layout = "clean")
plot_prop_pred1 = ggplot()+
  geom_col(aes(x = treat, y = value, group = components, fill = components),
           data = all_pre_ab_merge_focal_treat_surv_summary)#+
#geom_vline(xintercept = 0.001, linetype = 2)+
#theme_test()


sum(all_pre_ab_merge_focal_treat_loss$survive == all_pre_ab_merge_focal_treat_loss$predicted_loss)
## cannot precisely describing the loss outcomes,
## but there is strong positive correlation between predicted survival probabilities and 
## observed loss.

all_pre_ab_merge_focal_treat_all = all_pre_ab_merge_focal_treat_all %>% 
  mutate(observed_loss = ifelse(survive>0, 0, 1)) %>% 
  mutate(predicted_loss = 1-surv_prob)

mod_loss_ob_pred = glmer(observed_loss ~ predicted_loss
                         + (1|plot)  + (1|species),
                         data = all_pre_ab_merge_focal_treat_all,
                         family = binomial(link = 'logit'))
summary(mod_loss_ob_pred)

## diagnose this model
car::vif(mod_all_ab_sp_focal_0.2) # no colineriy problems

par(mfrow = c(2,2))
plot(fitted(mod_all_ab_sp_focal_0.2),
     resid(mod_all_ab_sp_focal_0.2, type = "pearson"),
     col = "blue")
hist(resid(mod_all_ab_sp_focal_0.2))
qqnorm(resid(mod_all_ab_sp_focal_0.2))
performance::check_model(mod_all_ab_sp_focal_0.2)
summary(mod_all_ab_sp_focal_0.2)
r.squaredGLMM(mod_all_ab_sp_focal_0.2)

# predict data for r_nlm
#plot_model(mod_all_ab_sp_focal_0.2, type = 'pred', terms = 'r_nlm')
max(all_pre_ab_merge_focal_0.2$r_nlm, na.rm = T)
min(all_pre_ab_merge_focal_0.2$r_nlm, na.rm = T)
v = seq(-10.59174, 5.309015, 0.01)
pre_mod_01_r_nlm = as.data.frame(ggpredict(mod_all_ab_sp_focal_0.2,
                                       terms=c("r_nlm[v]"),
                                       type = 'fixed'))
colnames(pre_mod_01_r_nlm)[1] = 'r_nlm'
pre_mod_01_r_nlm$r_nlm = as.numeric(as.character(pre_mod_01_r_nlm$r_nlm))

# predict data for nd 

max(all_pre_ab_merge_focal_0.2$nd_focal)
min(all_pre_ab_merge_focal_0.2$nd_focal)
v = seq(0.4290945, 1.370042, 0.01)
pre_mod_01_nd_focal = as.data.frame(ggpredict(mod_all_ab_sp_focal_0.2,
                                              terms=c("nd_focal[v]"),
                                              type = 'fixed'))
colnames(pre_mod_01_nd_focal)[1] = 'nd_focal'
pre_mod_01_nd_focal$nd_focal = as.numeric(as.character(pre_mod_01_nd_focal$nd_focal))

# predict data for fd
plot_model(mod_all_ab_sp_focal_0.2, type = 'pred', terms = 'lgfd_focal')
max(all_pre_ab_merge_focal_0.2$lgfd_focal)
min(all_pre_ab_merge_focal_0.2$lgfd_focal)
v = seq(-1.38128, 2.727315, 0.01)
pre_mod_01_lgfd_focal = as.data.frame(ggpredict(mod_all_ab_sp_focal_0.2,
                                                  terms=c("lgfd_focal[v]"),
                                                  type = 'fixed'))
colnames(pre_mod_01_lgfd_focal)[1] = 'lgfd_focal'
pre_mod_01_lgfd_focal$lgfd_focal = as.numeric(as.character(pre_mod_01_lgfd_focal$lgfd_focal))


all_pre_ab_merge_focal_0.2$real_data = factor(all_pre_ab_merge_focal_0.2$real_data,
                                          levels = c(0,1))

ggthemr::ggthemr(palette = "fresh", layout = "clean")
(pre_01_r_nlm = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal_0.2, mapping = aes(x = r_nlm,
                                                             y = survive,
                                                             color = real_data),
                width = 0.2, height = 0.2, shape = 21, #stroke = 2, size = 3,
                alpha = 0.5)+
    geom_ribbon(data = pre_mod_01_r_nlm, aes(x = r_nlm,
                                         y = predicted,
                                         ymin = conf.low,
                                         ymax = conf.high),
                alpha = .5,
                fill = "#91989F") +
    geom_line(data = pre_mod_01_r_nlm, 
              linewidth = 1,
              aes(x = r_nlm,
                  y = predicted),
              color = "black")+
    labs(x = 'Intrinsic growth rate (r)', y = 'Presence probability')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    scale_fill_manual(values=rev(colors_3d[1:2]),
                      labels = c('Predicted data',
                                 'Raw data'))+
    scale_color_manual(values=rev(colors_3d[1:2]),  
                       labels = c('Predicted data',
                                  'Raw data'))+
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))


(pre_01_nd_focal = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal_0.2, mapping = aes(x = nd_focal,
                                                             y = survive,
                                                             color = real_data),
                width = 0.2, height = 0.2, shape = 21,#stroke = 2, size = 3,
                alpha = 0.5)+
    geom_ribbon(data = pre_mod_01_nd_focal, aes(x = nd_focal,
                                                y = predicted,
                                                ymin = conf.low,
                                                ymax = conf.high),
                alpha = .5,
                fill = "#91989F") +
    geom_line(data = pre_mod_01_nd_focal, 
              aes(x = nd_focal,
                  y = predicted),
              linewidth = 1,
              linetype = 2,
              color = "black")+
    labs(x = 'Niche differences (ND)', y = '  ')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    scale_fill_manual(values=rev(colors_3d[1:2]),
                      labels = c('Predicted data',
                                 'Raw data'))+
    scale_color_manual(values=rev(colors_3d[1:2]),  
                       labels = c('Predicted data',
                                  'Raw data'))+
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))

(pre_01_lgfd_focal = ggplot() +
    #ggtitle('all data_r+lgfd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal_0.2, mapping = aes(x = lgfd_focal,
                                                             y = survive,
                                                             color = real_data),
                width = 0.2, height = 0.2, shape = 21,#stroke = 2, size = 3,
                alpha = 0.5)+
    geom_ribbon(data = pre_mod_01_lgfd_focal, aes(x = lgfd_focal,
                                                    y = predicted,
                                                    ymin = conf.low,
                                                    ymax = conf.high),
                alpha = .5,
                fill = "#91989F") +
    geom_line(data = pre_mod_01_lgfd_focal, 
              aes(x = lgfd_focal,
                  y = predicted),
              linewidth = 1,
              linetype = 1,
              color = "black")+
    #scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    labs(x = 'Fitness differences (FD)', y = '  ')+
    scale_fill_manual(values=rev(colors_3d[1:2]),
                      labels = c('Predicted data',
                                 'Raw data'))+
    scale_color_manual(values=rev(colors_3d[1:2]),  
                       labels = c('Predicted data',
                                  'Raw data'))+
    theme(legend.position = c(0.5, 0.5),
          legend.title = element_blank(),
          legend.backgroulgfd = element_blank(),
          legend.key = element_blank()))

Fig.4_allsp_0.2 = ggarrange(pre_01_r_nlm,
                         pre_01_nd_focal,
                         pre_01_lgfd_focal,
                         nrow = 1, ncol = 3,
                         labels = c('a', 'b', 'c'),
                         common.legend = TRUE, legend="bottom",
                         hjust = 0.05, vjust = 1,
                         font.label = list(size = 17, face = "bold",
                                           color ="black"))

emf('results analysing prior/Main_plot_202508/Fig.4_allsp_0.2.emf',
    width = 28*0.8, height = 10*0.8, coordDPI = 1200, 
    emfPlusFontToPath=TRUE, # setting emfPlusFontToPath=TRUE to 
    # ensure text looks correct on the viewing system
    units = 'cm')
Fig.4_allsp_0.2
dev.off() #turn off device and finalize file



##### draw plot for PPT #####
(pre_01_r_ppt = ggplot() +
   #ggtitle('all data_r+nd+fd') +
   #geom_rug(sides = "b", size = 1) +
   geom_jitter(data = all_pre_ab_merge_focal, mapping = aes(x = r,
                                                            y = survive),
               width = 0.2, height = 0.1, shape = 21, stroke = 8, size = 5,
               alpha = 0.1, color = "#55a868ff")+
   geom_ribbon(data = pre_mod_01_r, aes(x = r,
                                        y = predicted,
                                        ymin = conf.low,
                                        ymax = conf.high),
               alpha = .2,
               fill = "#55a868ff") +
   geom_line(data = pre_mod_01_r, 
             linewidth = 8,
             aes(x = r,
                 y = predicted),
             color = "#55a868ff")+
   labs(x = 'r', y = 'Survival probability')+
   scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
   theme_regular()+ 
   theme(legend.position = 'none',
         legend.title = element_blank(),
         legend.background = element_blank(),
         legend.key = element_blank()))


(pre_01_nd_focal_ppt = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal, mapping = aes(x = nd_focal,
                                                             y = survive),
                width = 0.2, height = 0.1, shape = 21,stroke = 8, size = 5,
                alpha = 0.1, color = "#4c72b0ff")+
    geom_ribbon(data = pre_mod_01_nd_focal, aes(x = nd_focal,
                                                y = predicted,
                                                ymin = conf.low,
                                                ymax = conf.high),
                alpha = .2, fill = "#4c72b0ff") +
    geom_line(data = pre_mod_01_nd_focal, 
              aes(x = nd_focal,
                  y = predicted),
              linewidth = 8,
              linetype = 2, color = "#4c72b0ff")+
    labs(x = 'ND', y = '  ')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    theme_regular()+ 
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))

(pre_01_ablgfd_focal_ppt = ggplot() +
    #ggtitle('all data_r+ablgfd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal, mapping = aes(x = ablgfd_focal,
                                                             y = survive),
                width = 0.2, height = 0.1, shape = 21,stroke = 8, size = 5,
                alpha = 0.1, color = "#dd8452ff")+
    geom_ribbon(data = pre_mod_01_ablgfd_focal, aes(x = ablgfd_focal,
                                                    y = predicted,
                                                    ymin = conf.low,
                                                    ymax = conf.high),
                alpha = .2, fill = "#dd8452ff") +
    geom_line(data = pre_mod_01_ablgfd_focal, 
              aes(x = ablgfd_focal,
                  y = predicted),
              linewidth = 8,
              linetype = 1, color = "#dd8452ff")+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    labs(x = 'abs(log10(FD))', y = '  ')+
    theme_regular()+ 
    theme(legend.position = c(0.5, 0.5),
          legend.title = element_blank(),
          legend.backgrouablgfd = element_blank(),
          legend.key = element_blank()))

Fig.4_forppt = ggarrange(pre_01_r_ppt,
                         pre_01_nd_focal_ppt,
                         pre_01_ablgfd_focal_ppt,
                         nrow = 1, ncol = 3,
                         labels = c('a', 'b', 'c'),
                         common.legend = TRUE, legend="bottom",
                         hjust = 0.05, vjust = 1,
                         font.label = list(size = 100, face = "bold",
                                           color ="black"))

emf('results analysing prior/Main_plot_202412/Fig.4_forppt.emf',
    width = 15*8, height = 8*0.8*8, coordDPI = 1200, 
    emfPlusFontToPath=TRUE, # setting emfPlusFontToPath=TRUE to 
    # ensure text looks correct on the viewing system
    units = 'cm')
Fig.4_forppt
dev.off() #turn off device and finalize file


#### survivor ~ r_rant+nd+fd ##########
all_pre_ab_merge_focal_treat = all_pre_ab_merge_focal %>% 
  filter(!(dim == 0) | !(pH > 6.5))

mod_all_ab_sp_focal_5 = glmer(survive ~ r_rant + nd_focal + ablgfd_focal
                              + (1|plot)  + (1|species),
                              data = all_pre_ab_merge_focal,
                              family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_5)

## get predicted presence probabilities 

new_data = data.frame(r_rant = all_pre_ab_merge_focal_treat[,c('r')],
                      ablgfd_focal = mean(all_pre_ab_merge_focal_treat[,c('ablgfd_focal')]),
                      nd_focal = mean(all_pre_ab_merge_focal_treat[,c('nd_focal')]))
log_odds = predict(mod_all_ab_sp_focal_5,
                   newdata = all_pre_ab_merge_focal_treat[,c('r_rant', 'ablgfd_focal', 'nd_focal')],
                   re.form = NA, type = "link")
surv_prob = plogis(log_odds)
all_pre_ab_merge_focal_treat_all = cbind(all_pre_ab_merge_focal_treat,
                                         surv_prob)
hist(all_pre_ab_merge_focal_treat_all$surv_prob)
plot(all_pre_ab_merge_focal_treat_all$surv_prob,
     all_pre_ab_merge_focal_treat_all$survive)


all_pre_ab_merge_focal_treat_loss = all_pre_ab_merge_focal_treat_all %>%
  mutate(predicted_loss = ifelse(surv_prob > 0.5, 1, 0)) %>% 
  filter(!is.na(predicted_loss) & survive == 0)

sum(all_pre_ab_merge_focal_treat_loss$survive == all_pre_ab_merge_focal_treat_loss$predicted_loss)
77/length(all_pre_ab_merge_focal_treat_loss$survive)
## cannot precisely descriping the loss outcomes,
## but there is strong positive correlation between predicted survival probabilities and 
## observed loss.

all_pre_ab_merge_focal_treat_all = all_pre_ab_merge_focal_treat_all %>% 
  mutate(observed_loss = ifelse(survive>0, 0, 1)) %>% 
  mutate(predicted_loss = 1-surv_prob)

mod_loss_ob_pred = glmer(observed_loss ~ predicted_loss
                         + (1|plot)  + (1|species),
                         data = all_pre_ab_merge_focal_treat_all,
                         family = binomial(link = 'logit'))
summary(mod_loss_ob_pred)



## diagnose this model
car::vif(mod_all_ab_sp_focal_4) # no colineriy problems

par(mfrow = c(2,2))
plot(fitted(mod_all_ab_sp_focal_4),
     resid(mod_all_ab_sp_focal_4, type = "pearson"),
     col = "blue")
hist(resid(mod_all_ab_sp_focal_4))
qqnorm(resid(mod_all_ab_sp_focal_4))
performance::check_model(mod_all_ab_sp_focal_4)
summary(mod_all_ab_sp_focal_4)
r.squaredGLMM(mod_all_ab_sp_focal_4)

# predict data for r_rant 
plot_model(mod_all_ab_sp_focal_5, type = 'pred', terms = 'r_rant')
max(all_pre_ab_merge_focal$r_rant)
min(all_pre_ab_merge_focal$r_rant)
v = seq(-10.5, 9, 0.01)
pre_mod_01_r_rant = as.data.frame(ggpredict(mod_all_ab_sp_focal_5,
                                       terms=c("r_rant[v]"),
                                       type = 'fixed'))
colnames(pre_mod_01_r_rant)[1] = 'r_rant'
pre_mod_01_r_rant$r_rant = as.numeric(as.character(pre_mod_01_r$r_rant))

# predict data for nd 
plot_model(mod_all_ab_sp_focal_5, type = 'pred', terms = 'nd_focal')
max(all_pre_ab_merge_focal$nd_focal)
min(all_pre_ab_merge_focal$nd_focal)
v = seq(0, 1.25, 0.01)
pre_mod_01_nd_focal = as.data.frame(ggpredict(mod_all_ab_sp_focal_5,
                                              terms=c("nd_focal[v]"),
                                              type = 'fixed'))
colnames(pre_mod_01_nd_focal)[1] = 'nd_focal'
pre_mod_01_nd_focal$nd_focal = as.numeric(as.character(pre_mod_01_nd_focal$nd_focal))

# predict data for abs(fd)
plot_model(mod_all_ab_sp_focal_5, type = 'pred', terms = 'ablgfd_focal')
unique(all_pre_ab_merge_focal$ablgfd_focal)
min(all_pre_ab_merge_focal$ablgfd_focal)
v = seq(0, 1.5, 0.01)
pre_mod_01_ablgfd_focal = as.data.frame(ggpredict(mod_all_ab_sp_focal_5,
                                                  terms=c("ablgfd_focal[v]"),
                                                  type = 'fixed'))
colnames(pre_mod_01_ablgfd_focal)[1] = 'ablgfd_focal'
pre_mod_01_ablgfd_focal$ablgfd_focal = as.numeric(as.character(pre_mod_01_ablgfd_focal$ablgfd_focal))


all_pre_ab_merge_focal$real_data = factor(all_pre_ab_merge_focal$real_data,
                                          levels = c(0,1))


# predict data for observed loss probabilities
max(all_pre_ab_merge_focal_treat_all$predicted_loss, na.rm = T)
min(all_pre_ab_merge_focal_treat_all$predicted_loss, na.rm = T)
v = seq(0.003147793, 0.9787807, 0.01)
pre_mod_loss_ob_pred = as.data.frame(ggpredict(mod_loss_ob_pred,
                                               terms=c("predicted_loss[v]"),
                                               type = 'fixed'))
colnames(pre_mod_loss_ob_pred)[1] = 'predicted_loss'
pre_mod_loss_ob_pred$predicted_loss = as.numeric(as.character(pre_mod_loss_ob_pred$predicted_loss))


(pre_01_r = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal, mapping = aes(x = r,
                                                             y = survive,
                                                             color = real_data),
                width = 0.2, height = 0.2, shape = 21, stroke = 8, size = 15,
                alpha = 0.5)+
    geom_ribbon(data = pre_mod_01_r, aes(x = r,
                                         y = predicted,
                                         ymin = conf.low,
                                         ymax = conf.high),
                alpha = .5) +
    geom_line(data = pre_mod_01_r, 
              linewidth = 4,
              aes(x = r,
                  y = predicted))+
    labs(x = 'r', y = 'Presence probability')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    scale_fill_manual(values=rev(colors_3d[1:2]),
                      labels = c('Predicted data',
                                 'Raw data'))+
    scale_color_manual(values=rev(colors_3d[1:2]),  
                       labels = c('Predicted data',
                                  'Raw data'))+
    theme_regular()+ 
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))


(pre_01_r_rant = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal, mapping = aes(x = r_rant,
                                                             y = survive,
                                                             color = real_data),
                width = 0.2, height = 0.2, shape = 21, stroke = 8, size = 15,
                alpha = 0.5)+
    geom_ribbon(data = pre_mod_01_r_rant, aes(x = r_rant,
                                         y = predicted,
                                         ymin = conf.low,
                                         ymax = conf.high),
                alpha = .5) +
    geom_line(data = pre_mod_01_r_rant, 
              linewidth = 4,
              aes(x = r_rant,
                  y = predicted))+
    labs(x = 'r_rant', y = 'Presence probability')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    scale_fill_manual(values=rev(colors_3d[1:2]),
                      labels = c('Predicted data',
                                 'Raw data'))+
    scale_color_manual(values=rev(colors_3d[1:2]),  
                       labels = c('Predicted data',
                                  'Raw data'))+
    theme_regular()+ 
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))

(pre_01_nd_focal = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal, mapping = aes(x = nd_focal,
                                                             y = survive,
                                                             color = real_data),
                width = 0.2, height = 0.2, shape = 21,stroke = 8, size = 15,
                alpha = 0.5)+
    geom_ribbon(data = pre_mod_01_nd_focal, aes(x = nd_focal,
                                                y = predicted,
                                                ymin = conf.low,
                                                ymax = conf.high),
                alpha = .5) +
    geom_line(data = pre_mod_01_nd_focal, 
              aes(x = nd_focal,
                  y = predicted),
              linewidth = 4,
              linetype = 2)+
    labs(x = 'ND', y = '  ')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    scale_fill_manual(values=rev(colors_3d[1:2]),
                      labels = c('Predicted data',
                                 'Raw data'))+
    scale_color_manual(values=rev(colors_3d[1:2]),  
                       labels = c('Predicted data',
                                  'Raw data'))+
    theme_regular()+ 
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))

(pre_01_ablgfd_focal = ggplot() +
    #ggtitle('all data_r+ablgfd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal, mapping = aes(x = ablgfd_focal,
                                                             y = survive,
                                                             color = real_data),
                width = 0.2, height = 0.2, shape = 21,stroke = 8, size = 15,
                alpha = 0.5)+
    geom_ribbon(data = pre_mod_01_ablgfd_focal, aes(x = ablgfd_focal,
                                                    y = predicted,
                                                    ymin = conf.low,
                                                    ymax = conf.high),
                alpha = .5) +
    geom_line(data = pre_mod_01_ablgfd_focal, 
              aes(x = ablgfd_focal,
                  y = predicted),
              linewidth = 4,
              linetype = 1)+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    labs(x = 'abs(log10(FD))', y = 'Presence probability')+
    scale_fill_manual(values=rev(colors_3d[1:2]),
                      labels = c('Predicted data',
                                 'Raw data'))+
    scale_color_manual(values=rev(colors_3d[1:2]),  
                       labels = c('Predicted data',
                                  'Raw data'))+
    theme_regular()+ 
    theme(legend.position = c(0.5, 0.5),
          legend.title = element_blank(),
          legend.backgrouablgfd = element_blank(),
          legend.key = element_blank()))

(pre_loss_ob_pred = ggplot() +
    #ggtitle('all data_r+ablgfd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = all_pre_ab_merge_focal_treat_all, mapping = aes(x = predicted_loss,
                                                                       y = observed_loss),
                width = 0.2, height = 0.2, stroke = 1, size = 15,
                alpha = 0.5, color = "grey50",)+
    geom_ribbon(data = pre_mod_loss_ob_pred, aes(x = predicted_loss,
                                                 y = predicted,
                                                 ymin = conf.low,
                                                 ymax = conf.high),
                alpha = .5, fill = 'darkgrey', alpha = 0.5) +
    geom_line(data = pre_mod_loss_ob_pred, 
              aes(x = predicted_loss,
                  y = predicted),
              linewidth = 4,
              linetype = 1,color = 'black')+
    scale_x_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    labs(x = 'Predicted loss probability', y = 'Observed loss probability')+
    theme_regular()+ 
    theme(legend.position = c(0.5, 0.5),
          legend.title = element_blank(),
          legend.backgrouablgfd = element_blank(),
          legend.key = element_blank()))





#### loss_proportion(across all plots) ~ r(treat-ck) + ND_focal(treat-ck) + FD_focal(treat-ck) ####
all_pre_ab_merge_focal_sp = split(all_pre_ab_merge_focal,
                                  all_pre_ab_merge_focal$species)

all_pre_ab_merge_focal_loss_prop = lapply(all_pre_ab_merge_focal_sp, function(x){
  #sp1 = all_pre_ab_merge_focal_sp[[2]]
  sp1 = x
  real_data_prop = nrow(sp1 %>% filter(real_data == 1))/nrow(sp1)
  treat_group = (sp1 %>% 
                   filter(!(dim == 0) | !(pH > 6.5)))$survive
  loss_prop = length(which(treat_group == 0))/length(treat_group)
  r_ck = mean((sp1 %>% 
            filter((dim == 0) & (pH > 6.5)))$r)
  r_trt = mean((sp1 %>% 
             filter(!(dim == 0) | !(pH > 6.5) | is.na(dim)))$r)
  r_trt_ck = r_trt - r_ck
  r_log_trt_ck = sign(r_trt_ck) * log(1 + abs(r_trt_ck/r_ck))
  
  r_rant_ck = mean((sp1 %>% 
                 filter((dim == 0) & (pH > 6.5)))$r_rant)
  r_rant_trt = mean((sp1 %>% 
                  filter(!(dim == 0) | !(pH > 6.5)| is.na(dim)))$r_rant)
  r_rant_trt_ck = r_rant_trt - r_rant_ck
  r_rant_log_trt_ck = sign(r_rant_trt_ck) * log(1 + abs(r_rant_trt_ck/r_rant_ck))
  
  nd_focal_ck = mean((sp1 %>% 
                 filter((dim == 0) & (pH > 6.5)))$nd_focal)
  nd_focal_trt = mean((sp1 %>% 
                  filter(!(dim == 0) | !(pH > 6.5)| is.na(dim)))$nd_focal)
  nd_focal_trt_ck = nd_focal_trt - nd_focal_ck
  nd_focal_log_trt_ck = sign(nd_focal_trt_ck) * log(1 + abs(nd_focal_trt_ck/nd_focal_ck))
  
  lgfd_focal_ck = mean((sp1 %>% 
                        filter((dim == 0) & (pH > 6.5)))$lgfd_focal)
  lgfd_focal_trt = mean((sp1 %>% 
                         filter(!(dim == 0) | !(pH > 6.5)| is.na(dim)))$lgfd_focal)
  lgfd_focal_trt_ck = lgfd_focal_trt - lgfd_focal_ck
  lgfd_focal_log_trt_ck = sign(lgfd_focal_trt_ck) * log(1 + abs(lgfd_focal_trt_ck/lgfd_focal_ck))
  
  ablgfd_focal_ck = mean((sp1 %>% 
                          filter((dim == 0) & (pH > 6.5)))$ablgfd_focal)
  ablgfd_focal_trt = mean((sp1 %>% 
                           filter(!(dim == 0) | !(pH > 6.5)| is.na(dim)))$ablgfd_focal)
  ablgfd_focal_trt_ck = ablgfd_focal_trt - ablgfd_focal_ck
  ablgfd_focal_log_trt_ck = sign(ablgfd_focal_trt_ck) * log(1 + abs(ablgfd_focal_trt_ck/ablgfd_focal_ck))
  
  dat1 = data.frame(species = unique(sp1$species),
                    loss_prop = loss_prop,
                    real_data_prop = real_data_prop,
                    r_ck = r_ck,
                    r_trt = r_trt,
                    r_trt_ck = r_trt_ck,
                    r_log_trt_ck = r_log_trt_ck,
                    
                    r_rant_ck = r_rant_ck,
                    r_rant_trt = r_rant_trt,
                    r_rant_trt_ck = r_rant_trt_ck,
                    r_rant_log_trt_ck = r_rant_log_trt_ck,
                    
                    nd_focal_ck = nd_focal_ck,
                    nd_focal_trt = nd_focal_trt,
                    nd_focal_trt_ck = nd_focal_trt_ck,
                    nd_focal_log_trt_ck = nd_focal_log_trt_ck,
                    
                    lgfd_focal_ck = lgfd_focal_ck,
                    lgfd_focal_trt = lgfd_focal_trt,
                    lgfd_focal_trt_ck = lgfd_focal_trt_ck,
                    lgfd_focal_log_trt_ck = lgfd_focal_log_trt_ck,
                    
                    ablgfd_focal_ck = ablgfd_focal_ck,
                    ablgfd_focal_trt = ablgfd_focal_trt,
                    ablgfd_focal_trt_ck = ablgfd_focal_trt_ck,
                    ablgfd_focal_log_trt_ck = ablgfd_focal_log_trt_ck
                    
                    )
                    
  return(dat1)
})

dat_loss_prop = data.table::rbindlist(all_pre_ab_merge_focal_loss_prop)

dat_loss_prop_0.3 = dat_loss_prop %>% filter(real_data_prop > 0.3)
dat_loss_prop_0.4 = dat_loss_prop %>% filter(real_data_prop > 0.4)
dat_loss_prop_0.5 = dat_loss_prop %>% filter(real_data_prop > 0.5)

hist(dat_loss_prop$r_rant_trt_ck)
plot(dat_loss_prop$r_rant_trt_ck, dat_loss_prop$loss_prop)
plot(dat_loss_prop$r_log_trt_ck, dat_loss_prop$loss_prop)
plot(log(dat_loss_prop$r_rant_trt_ck + 6), dat_loss_prop$loss_prop)

mod_loss_prop_ck_abfd = glm(loss_prop ~ r_ck + nd_focal_ck+
                        ablgfd_focal_ck,
                         family = quasibinomial, data = dat_loss_prop)
ggarrange(plot_model(mod_loss_prop, terms = 'r_ck',
                     type = 'pred',
                     show.data = T,title = '',
                     axis.title = '') ,
          plot_model(mod_loss_prop,terms = 'nd_focal_ck',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          plot_model(mod_loss_prop,terms = 'ablgfd_focal_ck',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          nrow = 1, ncol = 3, labels = c('a', 'b', 'c'),
          common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
          font.label = list(size = 17, face = "bold", color ="black"))
summary(mod_loss_prop)

mod_loss_prop_ck_fd = glm(loss_prop ~ r_ck + nd_focal_ck+
                     lgfd_focal_ck,
                   family = quasibinomial, data = dat_loss_prop)
ggarrange(plot_model(mod_loss_prop_1, terms = 'r_ck',
                     type = 'pred',
                     show.data = T,title = '',
                     axis.title = '') ,
          plot_model(mod_loss_prop_1,terms = 'nd_focal_ck',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          plot_model(mod_loss_prop_1,terms = 'lgfd_focal_ck',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          nrow = 1, ncol = 3, labels = c('a', 'b', 'c'),
          common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
          font.label = list(size = 17, face = "bold", color ="black"))
summary(mod_loss_prop_1)

mod_loss_prop_trt_abfd = glm(loss_prop ~ r_trt + nd_focal_trt+
                       ablgfd_focal_trt,
                     family = quasibinomial, data = dat_loss_prop)
summary(mod_loss_prop_2)
ggarrange(plot_model(mod_loss_prop_2, terms = 'r_trt',
                     type = 'pred',
                     show.data = T,title = '',
                     axis.title = '') ,
          plot_model(mod_loss_prop_2,terms = 'nd_focal_trt',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          plot_model(mod_loss_prop_2,terms = 'ablgfd_focal_trt',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          nrow = 1, ncol = 3, labels = c('a', 'b', 'c'),
          common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
          font.label = list(size = 17, face = "bold", color ="black"))


mod_loss_prop_trt_fd = glm(loss_prop ~ r_trt + nd_focal_trt+
                       lgfd_focal_trt,
                     family = quasibinomial, data = dat_loss_prop)
summary(mod_loss_prop_3)
ggarrange(plot_model(mod_loss_prop_3, terms = 'r_trt',
                     type = 'pred',
                     show.data = T,title = '',
                     axis.title = '') ,
          plot_model(mod_loss_prop_3,terms = 'nd_focal_trt',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          plot_model(mod_loss_prop_3,terms = 'lgfd_focal_trt',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          nrow = 1, ncol = 3, labels = c('a', 'b', 'c'),
          common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
          font.label = list(size = 17, face = "bold", color ="black"))


mod_loss_prop_trt_ck_abfd = glm(loss_prop ~ r_trt_ck + nd_focal_trt_ck+
                       ablgfd_focal_trt_ck,
                     family = quasibinomial, data = dat_loss_prop)
plot(mod_loss_prop_trt_ck_abfd)
summary(mod_loss_prop_trt_ck_abfd)
ggarrange(plot_model(mod_loss_prop_trt_ck_abfd, terms = 'r_trt_ck',
                     type = 'pred',
                     show.data = T,title = '',
                     axis.title = '') ,
          plot_model(mod_loss_prop_trt_ck_abfd,terms = 'nd_focal_trt_ck',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          plot_model(mod_loss_prop_trt_ck_abfd,terms = 'ablgfd_focal_trt_ck',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          nrow = 1, ncol = 3, labels = c('a', 'b', 'c'),
          common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
          font.label = list(size = 17, face = "bold", color ="black"))



mod_loss_prop_trt_ck_fd = glm(loss_prop ~ r_trt_ck + nd_focal_trt_ck+
                       lgfd_focal_trt_ck,
                     family = quasibinomial, data = dat_loss_prop_0.5)
plot(mod_loss_prop_trt_ck_fd)
summary(mod_loss_prop_trt_ck_fd)
ggarrange(plot_model(mod_loss_prop_5, terms = 'r_trt_ck',
                     type = 'pred',
                     show.data = T,title = '',
                     axis.title = '') ,
          plot_model(mod_loss_prop_5,terms = 'nd_focal_trt_ck',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          plot_model(mod_loss_prop_5,terms = 'lgfd_focal_trt_ck',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          nrow = 1, ncol = 3, labels = c('a', 'b', 'c'),
          common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
          font.label = list(size = 17, face = "bold", color ="black"))


mod_loss_prop_log_trt_ck_fd = glm(loss_prop ~ r_log_trt_ck + nd_focal_log_trt_ck+
                        lgfd_focal_log_trt_ck,
                      family = quasibinomial, data = dat_loss_prop_0.5)
car::vif(mod_loss_prop_log_trt_ck_fd)
plot(mod_loss_prop_log_trt_ck_fd)
summary(mod_loss_prop_log_trt_ck_fd)
plot_model(mod_loss_prop_log_trt_ck_fd,
                     type = 'pred',
                     show.data = T,title = '',
                     axis.title = '')

mod_loss_prop_log_trt_ck_abfd = glm(loss_prop ~ r_log_trt_ck + nd_focal_log_trt_ck+
                                    ablgfd_focal_log_trt_ck,
                                  family = quasibinomial, data = dat_loss_prop_0.5)
plot(mod_loss_prop_log_trt_ck_abfd)
summary(mod_loss_prop_log_trt_ck_abfd)
plot_model(mod_loss_prop_log_trt_ck_abfd,
           type = 'pred',
           show.data = T,title = '',
           axis.title = '')



mod_loss_prop_rant_trt_ck_fd_0.5 = glm(loss_prop ~ scale(r_rant_trt_ck) + scale(nd_focal_trt_ck)+
                       scale(lgfd_focal_trt_ck),
                     family = quasibinomial, data = dat_loss_prop_0.5)

### test whether this result is robust to species composition 
mod_loss_prop_rant_trt_ck_fd_0.4 = glm(loss_prop ~ scale(r_rant_trt_ck) + scale(nd_focal_trt_ck)+
                                     scale(lgfd_focal_trt_ck),
                                   family = quasibinomial, data = dat_loss_prop_0.4)
mod_loss_prop_rant_trt_ck_fd_0.3 = glm(loss_prop ~ scale(r_rant_trt_ck) + scale(nd_focal_trt_ck)+
                                     scale(lgfd_focal_trt_ck),
                                   family = quasibinomial, data = dat_loss_prop_0.3)
plot(mod_loss_prop_rant_trt_ck_fd)
summary(mod_loss_prop_rant_trt_ck_fd_0.3)
plot_model(mod_loss_prop_rant_trt_ck_fd, type = 'pred',
           show.data = T)


mod_loss_prop_rant_log_trt_ck_fd = glm(loss_prop ~ r_rant_log_trt_ck + nd_focal_log_trt_ck+
                       lgfd_focal_log_trt_ck,
                     family = quasibinomial, data = dat_loss_prop_0.5)
plot(mod_loss_prop_rant_log_trt_ck_fd)
summary(mod_loss_prop_rant_log_trt_ck_fd)
plot_model(mod_loss_prop_rant_log_trt_ck_fd, type = 'pred',
           show.data = T)

mod_loss_prop_rant_log_trt_ck_abfd = glm(loss_prop ~ r_log_trt_ck + nd_focal_log_trt_ck+
                        ablgfd_focal_log_trt_ck,
                      family = quasibinomial, data = dat_loss_prop_0.5)
summary(mod_loss_prop_rant_log_trt_ck_abfd)
plot_model(mod_loss_prop_rant_log_trt_ck_abfd, type = 'pred',
           show.data = T)



# predict data for r_rant_trt_ck
max(dat_loss_prop_0.3$r_rant_trt_ck)
min(dat_loss_prop_0.3$r_rant_trt_ck)
v = seq(-1.9, 0.6, 0.01)
pre_mod_loss_r_rant_trt_ck = as.data.frame(ggpredict(mod_loss_prop_rant_trt_ck_fd_0.3,
                                       terms=c("r_rant_trt_ck[v]"),
                                       type = 'fixed'))
colnames(pre_mod_loss_r_rant_trt_ck)[1] = 'r_rant_trt_ck'
pre_mod_loss_r_rant_trt_ck$r_rant_trt_ck = as.numeric(as.character(pre_mod_loss_r_rant_trt_ck$r_rant_trt_ck))

# predict data for nd_focal_trt_ck 
max(dat_loss_prop_0.3$nd_focal_trt_ck)
min(dat_loss_prop_0.3$nd_focal_trt_ck)
v = seq(-0.05, 0.09, 0.01)
pre_mod_loss_nd_focal_trt_ck = as.data.frame(ggpredict(mod_loss_prop_rant_trt_ck_fd_0.3,
                                                     terms=c("nd_focal_trt_ck[v]"),
                                                     type = 'fixed'))
colnames(pre_mod_loss_nd_focal_trt_ck)[1] = 'nd_focal_trt_ck'
pre_mod_loss_nd_focal_trt_ck$nd_focal_trt_ck = as.numeric(as.character(pre_mod_loss_nd_focal_trt_ck$nd_focal_trt_ck))

# predict data for lgfd_focal_trt_ck
max(dat_loss_prop_0.3$lgfd_focal_trt_ck)
min(dat_loss_prop_0.3$lgfd_focal_trt_ck)
v = seq(-0.31, 0.2, 0.01)
pre_mod_loss_lgfd_focal_trt_ck = as.data.frame(ggpredict(mod_loss_prop_rant_trt_ck_fd_0.3,
                                                     terms=c("lgfd_focal_trt_ck[v]"),
                                                     type = 'fixed'))
colnames(pre_mod_loss_lgfd_focal_trt_ck)[1] = 'lgfd_focal_trt_ck'
pre_mod_loss_lgfd_focal_trt_ck$lgfd_focal_trt_ck = as.numeric(as.character(pre_mod_loss_lgfd_focal_trt_ck$lgfd_focal_trt_ck))


(pre_loss_r_rant_trt_ck = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = dat_loss_prop_0.3, mapping = aes(x = r_rant_trt_ck,
                                                        y = loss_prop),
                shape = 21, size = 4, color = colors_3d[1], alpha = 0.5, 
                stroke = 1.5)+
    geom_ribbon(data = pre_mod_loss_r_rant_trt_ck, aes(x = r_rant_trt_ck,
                                         y = predicted,
                                         ymin = conf.low,
                                         ymax = conf.high),
                fill = colors_3d[1],
                alpha = .2) +
    geom_line(data = pre_mod_loss_r_rant_trt_ck, 
              linewidth = 2,
              color = colors_3d[1],
              aes(x = r_rant_trt_ck,
                  y = predicted))+
    labs(x = 'r_rant (trt - ck)', y = 'Loss probability')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    theme_regular()+ 
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))


(pre_loss_nd_focal_trt_ck = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = dat_loss_prop_0.3, mapping = aes(x = nd_focal_trt_ck,
                                                       y = loss_prop),
               shape = 21, size = 4, color = colors_3d[2], alpha = 0.5, 
               stroke = 1.5)+
    geom_ribbon(data = pre_mod_loss_nd_focal_trt_ck, aes(x = nd_focal_trt_ck,
                                                       y = predicted,
                                                       ymin = conf.low,
                                                       ymax = conf.high),
                fill = colors_3d[2],
                alpha = .2) +
    geom_line(data = pre_mod_loss_nd_focal_trt_ck, 
              linewidth = 2,
              linetype = 2,
              color = colors_3d[2],
              aes(x = nd_focal_trt_ck,
                  y = predicted))+
    labs(x = 'Niche differnce (trt - ck)', y = '  ')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    theme_regular()+ 
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))

(pre_loss_lgfd_focal_trt_ck = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = dat_loss_prop_0.3, mapping = aes(x = lgfd_focal_trt_ck,
                                                       y = loss_prop),
               shape = 21, size = 4, color = colors_3d[3], alpha = 0.5, 
               stroke = 1.5)+
    geom_ribbon(data = pre_mod_loss_lgfd_focal_trt_ck, aes(x = lgfd_focal_trt_ck,
                                                         y = predicted,
                                                         ymin = conf.low,
                                                         ymax = conf.high),
                fill = colors_3d[3],
                alpha = .2) +
    geom_line(data = pre_mod_loss_lgfd_focal_trt_ck, 
              linewidth = 2,
              linetype = 1,
              color = colors_3d[3],
              aes(x = lgfd_focal_trt_ck,
                  y = predicted))+
    labs(x = 'Fitness differnce (trt - ck)', y = '  ')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    theme_regular()+ 
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))


Fig.4_loss_trt_ck = ggarrange(pre_loss_r_rant_trt_ck,
                         pre_loss_nd_focal_trt_ck,
                         pre_loss_lgfd_focal_trt_ck,
                         nrow = 1, ncol = 3,
                         labels = c('a', 'b', 'c'),
                         common.legend = TRUE, legend="bottom",
                         hjust = 0.05, vjust = 1,
                         font.label = list(size = 20, face = "bold",
                                           color ="black"))

emf('results analysing prior/Main_plot_202504/Fig.4_loss_trt_ck.emf',
    width = 45*0.6, height = 16*0.6, coordDPI = 1200, 
    emfPlusFontToPath=TRUE, # setting emfPlusFontToPath=TRUE to 
    # ensure text looks correct on the viewing system
    units = 'cm')
Fig.4_loss_trt_ck
dev.off() #turn off device and finalize file



#### species loss prob (per plot) ~ r(treat-ck) + ND_focal(treat-ck) + FD_focal(treat-ck) ####
all_pre_ab_merge_focal_sp = split(all_pre_ab_merge_focal,
                                  all_pre_ab_merge_focal$species)

all_pre_ab_merge_focal_sp_loss = lapply(all_pre_ab_merge_focal_sp, function(x){
  #sp1 = all_pre_ab_merge_focal_sp[[1]]
  sp1 = x
  real_data_prop = nrow(sp1 %>% filter(real_data == 1))/nrow(sp1)
  treat_group = (sp1 %>% 
                   filter(!(dim == 0) | !(pH > 6.5)))$survive
  loss_ck = mean((sp1 %>% 
                    filter((dim == 0) & (pH > 6.5)))$loss_all_year,
                 na.rm = T)
  r_ck = mean((sp1 %>% 
                 filter((dim == 0) & (pH > 6.5)))$r)
  r_rant_ck = mean((sp1 %>% 
                      filter((dim == 0) & (pH > 6.5)))$r_rant)
  nd_focal_ck = mean((sp1 %>% 
                        filter((dim == 0) & (pH > 6.5)))$nd_focal)
  lgfd_focal_ck = mean((sp1 %>% 
                          filter((dim == 0) & (pH > 6.5)))$lgfd_focal)
  ablgfd_focal_ck = mean((sp1 %>% 
                            filter((dim == 0) & (pH > 6.5)))$ablgfd_focal)
  
  
  dat_trt_ck = sp1 %>% filter(!(dim == 0) | !(pH > 6.5) | is.na(dim))
  dat_trt_ck$loss_trt_ck = dat_trt_ck$loss_all_year - loss_ck
  dat_trt_ck$r_trt_ck = dat_trt_ck$r - r_ck
  dat_trt_ck$r_log_trt_ck = apply(dat_trt_ck, 1, function(x){
    r_trt_ck = as.numeric(x[which(names(x) == 'r')]) - r_ck
    y = sign(r_trt_ck) * log(1 + abs(r_trt_ck/r_ck))
    return(y)
  }) 
  
  dat_trt_ck$r_rant_trt_ck = dat_trt_ck$r_rant - r_rant_ck
  #dat_trt_ck$r_rant_log_trt_ck = log(dat_trt_ck$r_rant / r_rant_ck)
  dat_trt_ck$r_rant_log_trt_ck = apply(dat_trt_ck, 1, function(x){
    r_rant_trt_ck = as.numeric(x[which(names(x) == 'r_rant')]) - r_rant_ck
    y = sign(r_rant_trt_ck) * log(1 + abs(r_rant_trt_ck/r_rant_ck))
    return(y)
  }) 
  
  dat_trt_ck$nd_focal_trt_ck = dat_trt_ck$nd_focal - nd_focal_ck
  #dat_trt_ck$nd_focal_log_trt_ck = log(dat_trt_ck$nd_focal / nd_focal_ck)
  dat_trt_ck$nd_focal_log_trt_ck = apply(dat_trt_ck, 1, function(x){
    nd_focal_trt_ck = as.numeric(x[which(names(x) == 'nd_focal')]) - nd_focal_ck
    y = sign(nd_focal_trt_ck) * log(1 + abs(nd_focal_trt_ck/nd_focal_ck))
    return(y)
  }) 
  
  dat_trt_ck$lgfd_focal_trt_ck = dat_trt_ck$lgfd_focal - lgfd_focal_ck
  #dat_trt_ck$lgfd_focal_log_trt_ck = log(dat_trt_ck$lgfd_focal / lgfd_focal_ck)
  dat_trt_ck$lgfd_focal_log_trt_ck = apply(dat_trt_ck, 1, function(x){
    lgfd_focal_trt_ck = as.numeric(x[which(names(x) == 'lgfd_focal')]) - lgfd_focal_ck
    y = sign(lgfd_focal_trt_ck) * log(1 + abs(lgfd_focal_trt_ck/lgfd_focal_ck))
    return(y)
  }) 
  
  dat_trt_ck$ablgfd_focal_trt_ck = dat_trt_ck$ablgfd_focal - ablgfd_focal_ck
  #dat_trt_ck$ablgfd_focal_log_trt_ck = log(dat_trt_ck$ablgfd_focal / ablgfd_focal_ck)
  dat_trt_ck$ablgfd_focal_log_trt_ck = apply(dat_trt_ck, 1, function(x){
    ablgfd_focal_trt_ck = as.numeric(x[which(names(x) == 'ablgfd_focal')]) - ablgfd_focal_ck
    y = sign(ablgfd_focal_trt_ck) * log(1 + abs(ablgfd_focal_trt_ck/ablgfd_focal_ck))
    return(y)
  }) 
  
  dat_trt_ck$real_data_prop = real_data_prop 
  
  return(dat_trt_ck)
})

dat_focal_sp_loss_trt_ck = data.table::rbindlist(all_pre_ab_merge_focal_sp_loss)

dat_focal_sp_loss_trt_ck$loss_trt_ck_scale = (dat_focal_sp_loss_trt_ck$loss_trt_ck + 1) / 2
hist(dat_focal_sp_loss_trt_ck$loss_trt_ck_scale)
max(dat_focal_sp_loss_trt_ck$loss_trt_ck_scale)

dat_focal_sp_loss_trt_ck_0.3 = dat_focal_sp_loss_trt_ck %>%
  filter(real_data_prop > 0.3)
dat_focal_sp_loss_trt_ck_0.4 = dat_focal_sp_loss_trt_ck %>% 
  filter(real_data_prop > 0.4)
dat_focal_sp_loss_trt_ck_0.5 = dat_focal_sp_loss_trt_ck %>%
  filter(real_data_prop > 0.5)

hist(dat_focal_sp_loss_trt_ck$loss_trt_ck)
# Roughly symmetric and continuous around 0 of my response variable
# → lmer might be acceptable and simpler


sp_loss_trt_ck = lmer(loss_trt_ck ~ scale(r_trt_ck) + scale(nd_focal_trt_ck)+
                        scale(lgfd_focal_trt_ck) + 
                        (1|plot)  + (1|species),
                        data = dat_focal_sp_loss_trt_ck_0.3
                      #,family = gaussian(link = "identity")
                      )

car::vif(sp_loss_trt_ck)
par(mfrow = c(2,2))
plot(fitted(sp_loss_trt_ck),
     resid(sp_loss_trt_ck, type = "pearson"),
     col = "blue")
hist(resid(sp_loss_trt_ck))
qqnorm(resid(sp_loss_trt_ck))

summary(sp_loss_trt_ck)
plot_model(sp_loss_trt_ck, type = 'pred',
           show.data = T)

sp_loss_trt_ck_2 = glmmTMB(loss_trt_ck_scale ~ scale(r_log_trt_ck)  + 
                             scale(nd_focal_log_trt_ck) +
                             scale(lgfd_focal_log_trt_ck) + 
                             (1|plot)  + (1|species),
                           data = dat_focal_sp_loss_trt_ck_0.3,
                           family = beta_family(link = "logit")
)

sp_loss_trt_ck_2 = glmer(loss_trt_ck_scale ~ scale(r_log_trt_ck)  + 
                             scale(nd_focal_log_trt_ck) +
                             scale(lgfd_focal_log_trt_ck)  
                         +  (1|plot)  + (1|species),
                         weights = n_obs,
                           data = dat_focal_sp_loss_trt_ck_0.3,
                           family = binomial(link = "logit")
)
summary(sp_loss_trt_ck_2)
plot_model(sp_loss_trt_ck_2, type = 'pred',
           show.data = T)

sp_loss_trt_ck_3 = glmer(loss_trt_ck_scale ~ scale(r_log_trt_ck)  + 
                           scale(nd_focal_log_trt_ck) +
                           scale(lgfd_focal_log_trt_ck)  
                          + (1|species),
                         data = dat_focal_sp_loss_trt_ck_0.3,
                         weights = n_obs,
                         family = binomial(link = "logit")
)

summary(sp_loss_trt_ck_3)
plot_model(sp_loss_trt_ck_3, type = 'pred',
           show.data = T)


sp_loss_trt_ck_fg = lmer(loss_trt_ck ~ r_log_trt_ck * fg + nd_focal_log_trt_ck * fg+
                          lgfd_focal_log_trt_ck * fg + 
                          (1|plot)  + (1|species),
                        data = dat_focal_sp_loss_trt_ck_0.3
                        #,family = gaussian(link = "identity")
)
library(glmmTMB)
sp_loss_trt_ck_fg = glmmTMB(loss_trt_ck_scale ~ r_log_trt_ck * fg + 
                                   nd_focal_log_trt_ck * fg +
                                 lgfd_focal_log_trt_ck * fg + 
                                     (1|plot)  + (1|species),
                         data = dat_focal_sp_loss_trt_ck_0.3,
                         family = beta_family(link = "logit")
)

summary(sp_loss_trt_ck_fg)

plot_model(sp_loss_trt_ck_fg, type = 'pred',
           terms = c('r_log_trt_ck', 'fg'),
           show.data = F)

plot_model(sp_loss_trt_ck_fg, type = 'pred',
           terms = c('nd_focal_log_trt_ck', 'fg'),
           show.data = F)

plot_model(sp_loss_trt_ck_fg, type = 'pred',
           terms = c('lgfd_focal_log_trt_ck', 'fg'),
           show.data = F)

# predict data for r_log_trt_ck
max(dat_focal_sp_loss_trt_ck_0.3$r_log_trt_ck)
min(dat_focal_sp_loss_trt_ck_0.3$r_log_trt_ck)
v = seq(-0.62, 0.59, 0.01)
pre_sp_loss_r_log_trt_ck = as.data.frame(ggpredict(sp_loss_trt_ck_3,
                                                     terms=c("r_log_trt_ck[v]"),
                                                     type = 'fixed'))
colnames(pre_sp_loss_r_log_trt_ck)[1] = 'r_log_trt_ck'
pre_sp_loss_r_log_trt_ck$r_log_trt_ck = as.numeric(as.character(pre_sp_loss_r_log_trt_ck$r_log_trt_ck))

# predict data for nd_focal_log_trt_ck 
max(dat_focal_sp_loss_trt_ck_0.3$nd_focal_log_trt_ck)
min(dat_focal_sp_loss_trt_ck_0.3$nd_focal_log_trt_ck)
v = seq(-0.31, 0.30, 0.01)
pre_sp_loss_nd_focal_log_trt_ck = as.data.frame(ggpredict(sp_loss_trt_ck_3,
                                                       terms=c("nd_focal_log_trt_ck[v]"),
                                                       type = 'fixed'))
colnames(pre_sp_loss_nd_focal_log_trt_ck)[1] = 'nd_focal_log_trt_ck'
pre_sp_loss_nd_focal_log_trt_ck$nd_focal_log_trt_ck = as.numeric(as.character(pre_sp_loss_nd_focal_log_trt_ck$nd_focal_log_trt_ck))

# predict data for lgfd_focal_log_trt_ck
max(dat_focal_sp_loss_trt_ck_0.3$lgfd_focal_log_trt_ck)
min(dat_focal_sp_loss_trt_ck_0.3$lgfd_focal_log_trt_ck)
v = seq(-3.8, 4.5, 0.01)
pre_sp_loss_lgfd_focal_log_trt_ck = as.data.frame(ggpredict(sp_loss_trt_ck_3,
                                                         terms=c("lgfd_focal_log_trt_ck[v]"),
                                                         type = 'fixed'))
colnames(pre_sp_loss_lgfd_focal_log_trt_ck)[1] = 'lgfd_focal_log_trt_ck'
pre_sp_loss_lgfd_focal_log_trt_ck$lgfd_focal_log_trt_ck = as.numeric(as.character(pre_sp_loss_lgfd_focal_log_trt_ck$lgfd_focal_log_trt_ck))


(plot_sp_loss_r_log_trt_ck = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = dat_focal_sp_loss_trt_ck_0.3, mapping = aes(x = r_log_trt_ck,
                                                                  y = loss_trt_ck_scale,
                                                                  color = fg),
               shape = 21, size = 2, #color = colors_3d[2],
               alpha = 0.3, 
               stroke = 1)+
    geom_ribbon(data = pre_sp_loss_r_log_trt_ck, aes(x = r_log_trt_ck,
                                                            y = predicted,
                                                            ymin = conf.low,
                                                            ymax = conf.high),
                fill = 'gray50',
                alpha = .2) +
    geom_line(data = pre_sp_loss_r_log_trt_ck, 
              linewidth = 1.5,
              linetype = 1,
              color = 'gray50',
              aes(x = r_log_trt_ck,
                  y = predicted))+
    scale_color_manual(values = colors_3d,
                       labels=c('Grass', 'Forb', 'Legume'))+
    labs(x = 'r ((trt - ck)/ck)', y = 'Loss probability (trt - ck)')+
    #scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    theme_regular()+ 
    theme(legend.position = 'right',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))


(plot_sp_loss_nd_focal_log_trt_ck = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = dat_focal_sp_loss_trt_ck_0.3, mapping = aes(x = nd_focal_log_trt_ck,
                                                       y = loss_trt_ck_scale,
                                                       color = fg),
               shape = 21, size = 2, #color = colors_3d[2],
               alpha = 0.3, 
               stroke = 1)+
    geom_ribbon(data = pre_sp_loss_nd_focal_log_trt_ck, aes(x = nd_focal_log_trt_ck,
                                                         y = predicted,
                                                         ymin = conf.low,
                                                         ymax = conf.high),
                fill = 'gray50',
                alpha = .2) +
    geom_line(data = pre_sp_loss_nd_focal_log_trt_ck, 
              linewidth = 1.5,
              linetype = 1,
              color = 'gray50',
              aes(x = nd_focal_log_trt_ck,
                  y = predicted))+
    scale_color_manual(values = colors_3d,
                      labels=c('Grass', 'Forb', 'Legume'))+
    labs(x = 'Niche difference ((trt - ck)/ck)', y = '  ')+
    #scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    theme_regular()+ 
    theme(legend.position = 'right',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))

(plot_sp_loss_lgfd_focal_log_trt_ck = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_point(data = dat_focal_sp_loss_trt_ck_0.3, mapping = aes(x = lgfd_focal_log_trt_ck,
                                                                  y = loss_trt_ck_scale,
                                                                  color = fg),
               shape = 21, size = 2, #color = colors_3d[2],
               alpha = 0.3, 
               stroke = 1)+
    geom_ribbon(data = pre_sp_loss_lgfd_focal_log_trt_ck, aes(x = lgfd_focal_log_trt_ck,
                                                            y = predicted,
                                                            ymin = conf.low,
                                                            ymax = conf.high),
                fill = 'gray50',
                alpha = .2) +
    geom_line(data = pre_sp_loss_lgfd_focal_log_trt_ck, 
              linewidth = 1.5,
              linetype = 1,
              color = 'gray50',
              aes(x = lgfd_focal_log_trt_ck,
                  y = predicted))+
    scale_color_manual(values = colors_3d,
                       labels=c('Grass', 'Forb', 'Legume'))+
    labs(x = 'Fitness difference ((trt - ck)/ck)', y = '  ')+
    #scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    theme_regular()+ 
    theme(legend.position = 'right',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))


Fig.4_sp_loss_trt_ck = ggarrange(plot_sp_loss_r_log_trt_ck,
                                 plot_sp_loss_nd_focal_log_trt_ck,
                                 plot_sp_loss_lgfd_focal_log_trt_ck,
                                 nrow = 1, ncol = 3,
                                 labels = c('a', 'b', 'c'),
                                 common.legend = TRUE, legend="bottom",
                                 hjust = 0.05, vjust = 1,
                                 font.label = list(size = 20, face = "bold",
                                                   color ="black"))


emf('results analysing prior/Main_plot_202504/Fig.4_sp_loss_trt_ck.emf',
    width = 45*0.6, height = 16*0.6, coordDPI = 1200, 
    emfPlusFontToPath=TRUE, # setting emfPlusFontToPath=TRUE to 
    # ensure text looks correct on the viewing system
    units = 'cm')
Fig.4_sp_loss_trt_ck
dev.off() #turn off device and finalize file



#### year trends: loss_proportion ~ r(CK) + ND_focal(CK) + FD_focal(CK) ####
load("results analysing prior/Plot_code_2025_01/years_pre_ab_merge_focal_ricker_logn1.rdata")
require(glmm.hp)
require(purrr)

# filter elements whose number of row > 0
years_pre_ab_merge_focal = years_pre_ab_merge_focal[which(sapply(years_pre_ab_merge_focal,
                                                           function(x){
                                                             nrow(x)
                                                           }) > 0)]

years_pre_ab_merge_focal_loss_prop = lapply(years_pre_ab_merge_focal, function(x){
  #x = years_pre_ab_merge_focal[[28]]
  all_pre_ab_merge_focal = x
  all_pre_ab_merge_focal = all_pre_ab_merge_focal %>% filter(!is.na(r))
  all_pre_ab_merge_focal_sp = split(all_pre_ab_merge_focal,
                                    all_pre_ab_merge_focal$species)
  
  all_pre_ab_merge_focal_loss_prop = lapply(all_pre_ab_merge_focal_sp, function(x){
    #sp1 = all_pre_ab_merge_focal_sp[[28]]
    sp1 = x
    treat_group = (sp1 %>% 
                     filter(!(dim == 0) | !(pH > 6.5)))$survive
    loss_prop = length(which(treat_group == 0))/length(treat_group)
    r_ck = mean((sp1 %>% 
                   filter((dim == 0) & (pH > 6.5)))$r)
    r_trt = mean((sp1 %>% 
                    filter(!(dim == 0) | !(pH > 6.5)))$r)
    r_trt_ck = r_trt - r_ck
    r_log_trt_ck = log(r_trt / r_ck)
    
    r_rant_ck = mean((sp1 %>% 
                        filter((dim == 0) & (pH > 6.5)))$r_rant)
    r_rant_trt = mean((sp1 %>% 
                         filter(!(dim == 0) | !(pH > 6.5)))$r_rant)
    r_rant_trt_ck = r_rant_trt - r_rant_ck
    r_rant_log_trt_ck = log(r_rant_trt / r_rant_ck)
    
    nd_focal_ck = mean((sp1 %>% 
                          filter((dim == 0) & (pH > 6.5)))$nd_focal)
    nd_focal_trt = mean((sp1 %>% 
                           filter(!(dim == 0) | !(pH > 6.5)))$nd_focal)
    nd_focal_trt_ck = nd_focal_trt - nd_focal_ck
    nd_focal_log_trt_ck = log(nd_focal_trt / nd_focal_ck)
    
    fd_focal_ck = mean((sp1 %>% 
                            filter((dim == 0) & (pH > 6.5)))$fd_focal)
    fd_focal_trt = mean((sp1 %>% 
                             filter(!(dim == 0) | !(pH > 6.5)))$fd_focal)
    fd_focal_trt_ck = fd_focal_trt - fd_focal_ck
    fd_focal_log_trt_ck = log(fd_focal_trt / fd_focal_ck)
    
    lgfd_focal_ck = mean((sp1 %>% 
                            filter((dim == 0) & (pH > 6.5)))$lgfd_focal)
    lgfd_focal_trt = mean((sp1 %>% 
                             filter(!(dim == 0) | !(pH > 6.5)))$lgfd_focal)
    lgfd_focal_trt_ck = lgfd_focal_trt - lgfd_focal_ck
    lgfd_focal_log_trt_ck = log(lgfd_focal_trt / lgfd_focal_ck)
    
    ablgfd_focal_ck = mean((sp1 %>% 
                              filter((dim == 0) & (pH > 6.5)))$ablgfd_focal)
    ablgfd_focal_trt = mean((sp1 %>% 
                               filter(!(dim == 0) | !(pH > 6.5)))$ablgfd_focal)
    ablgfd_focal_trt_ck = ablgfd_focal_trt - ablgfd_focal_ck
    ablgfd_focal_log_trt_ck = log(ablgfd_focal_trt / ablgfd_focal_ck)
    
    dat1 = data.frame(species = unique(sp1$species),
                      loss_prop = loss_prop,
                      r_ck = r_ck,
                      r_trt = r_trt,
                      r_trt_ck = r_trt_ck,
                      r_log_trt_ck = r_log_trt_ck,
                      
                      r_rant_ck = r_rant_ck,
                      r_rant_trt = r_rant_trt,
                      r_rant_trt_ck = r_rant_trt_ck,
                      r_rant_log_trt_ck = r_rant_log_trt_ck,
                      
                      nd_focal_ck = nd_focal_ck,
                      nd_focal_trt = nd_focal_trt,
                      nd_focal_trt_ck = nd_focal_trt_ck,
                      nd_focal_log_trt_ck = nd_focal_log_trt_ck,
                      
                      fd_focal_ck = fd_focal_ck,
                      fd_focal_trt = fd_focal_trt,
                      fd_focal_trt_ck = fd_focal_trt_ck,
                      fd_focal_log_trt_ck = fd_focal_log_trt_ck,
                      
                      lgfd_focal_ck = lgfd_focal_ck,
                      lgfd_focal_trt = lgfd_focal_trt,
                      lgfd_focal_trt_ck = lgfd_focal_trt_ck,
                      lgfd_focal_log_trt_ck = lgfd_focal_log_trt_ck,
                      
                      ablgfd_focal_ck = ablgfd_focal_ck,
                      ablgfd_focal_trt = ablgfd_focal_trt,
                      ablgfd_focal_trt_ck = ablgfd_focal_trt_ck,
                      ablgfd_focal_log_trt_ck = ablgfd_focal_log_trt_ck
                      
    )
    
    return(dat1)
  })
  
  dat_loss_prop = data.table::rbindlist(all_pre_ab_merge_focal_loss_prop) %>% 
    mutate(year = unique(x$year)) %>% relocate(year, .before = species)
  
})

rm(x)
years_effects_r_nd_fd_on_loss_1 = map(years_pre_ab_merge_focal_loss_prop,
                                       function(x){
                                         #x = years_pre_ab_merge_focal_loss_prop[[1]]
                                         dat = x %>% filter(!is.na(r_rant_trt_ck))
                                         if (nrow(dat)>5){
                                            #check the data of this year is available
                                         mod_loss_prop_1 = glm(loss_prop ~ r_rant_trt_ck + 
                                                                 nd_focal_trt_ck+
                                                                 lgfd_focal_trt_ck,
                                                               family = quasibinomial,
                                                               data = dat)
                                         coefs_loss_prop_1 = as_tibble(summary(mod_loss_prop_1)$coefficients) %>% 
                                           mutate(variable = row.names(summary(mod_loss_prop_1)$coefficients)) %>% 
                                           relocate(variable, .before = 'Estimate')
                                         colnames(coefs_loss_prop_1) = c('variable', 'estimate', 'se',
                                                                         't_value', 'p_value')
                                         coefs_loss_prop_1_2 = coefs_loss_prop_1 %>% 
                                           mutate(upper_int = estimate + 1.96 * se,
                                                  lower_int = estimate - 1.96 * se) %>%  
                                           mutate(year = unique(x$year)) %>% 
                                           mutate(mod = 'lgfd_focal_trt_ck') 
                                         
                                         mod_loss_prop_2 = glm(loss_prop ~ r_rant_trt_ck + 
                                                                 nd_focal_trt_ck+
                                                                 ablgfd_focal_trt_ck,
                                                               family = quasibinomial,
                                                               data = dat)
                                         coefs_loss_prop_2 = as_tibble(summary(mod_loss_prop_2)$coefficients)%>% 
                                           mutate(variable = row.names(summary(mod_loss_prop_2)$coefficients)) %>% 
                                           relocate(variable, .before = 'Estimate')
                                         colnames(coefs_loss_prop_2) = c('variable', 'estimate', 'se',
                                                                         't_value', 'p_value')
                                         coefs_loss_prop_2_2 = coefs_loss_prop_2 %>% 
                                           mutate(upper_int = estimate + 1.96 * se,
                                                  lower_int = estimate - 1.96 * se) %>% 
                                           mutate(year = unique(x$year)) %>% 
                                           mutate(mod = 'ablgfd_focal_trt_ck')
                                         
                                         
                                         mod_loss_prop_3 = glm(loss_prop ~ r_rant_log_trt_ck + 
                                                                 nd_focal_log_trt_ck+
                                                                 fd_focal_log_trt_ck,
                                                               family = quasibinomial,
                                                               data = dat)
                                         coefs_loss_prop_3 = as_tibble(summary(mod_loss_prop_3)$coefficients)%>% 
                                           mutate(variable = row.names(summary(mod_loss_prop_3)$coefficients)) %>% 
                                           relocate(variable, .before = 'Estimate')
                                         colnames(coefs_loss_prop_3) = c('variable', 'estimate', 'se',
                                                                         't_value', 'p_value')
                                         coefs_loss_prop_3_2 = coefs_loss_prop_3 %>% 
                                           mutate(upper_int = estimate + 1.96 * se,
                                                  lower_int = estimate - 1.96 * se) %>% 
                                           mutate(year = unique(x$year)) %>% 
                                           mutate(mod = 'fd_focal_log_trt_ck')
                                         
                                           
                                       
                                         coefs_all = rbind(coefs_loss_prop_1_2,
                                                           coefs_loss_prop_2_2,
                                                           coefs_loss_prop_3_2)
                                         
                                         
                                         } else { # the data of this year is not available
                                           coefs_all = NULL 
                                           
                                         }
                                           
                                         return(coefs_all)
                                       })

dat_years_effects_r_nd_fd_on_loss_1 = data.table::rbindlist(years_effects_r_nd_fd_on_loss_1)

r2_split_mod = data.frame()

for (i in 1:length(years_pre_ab_merge_focal_loss_prop)) {
  #i = 1
  x = years_pre_ab_merge_focal_loss_prop[[i]]
  dat = x %>% filter(!is.na(r_rant_trt_ck))
  if (nrow(dat)>5){
    #check the data of this year is available
    mod_loss_prop_1 = glm(loss_prop ~ r_rant_trt_ck + 
                            nd_focal_trt_ck+
                            lgfd_focal_trt_ck,
                          family = quasibinomial,
                          data = dat)
    r2_split_mod_1 = as_tibble(glmm.hp(mod_loss_prop_1)$theoretical) %>% 
      mutate(variable = row.names(glmm.hp(mod_loss_prop_1)$theoretical)) %>% 
      relocate(variable, .before = 'Unique') %>% 
      rename(percent = `I.perc(%)`) %>%  
      mutate(year = unique(x$year)) %>% 
      mutate(mod = 'lgfd_focal_trt_ck')

    mod_loss_prop_2 = glm(loss_prop ~ r_rant_trt_ck + 
                            nd_focal_trt_ck+
                            ablgfd_focal_trt_ck,
                          family = quasibinomial,
                          data = dat)
    r2_split_mod_2 = as_tibble(glmm.hp(mod_loss_prop_2)$theoretical) %>% 
      mutate(variable = row.names(glmm.hp(mod_loss_prop_2)$theoretical)) %>% 
      relocate(variable, .before = 'Unique') %>% 
      rename(percent = `I.perc(%)`) %>%  
      mutate(year = unique(x$year)) %>% 
      mutate(mod = 'ablgfd_focal_trt_ck')
    
    mod_loss_prop_3 = glm(loss_prop ~ r_rant_log_trt_ck + 
                            nd_focal_log_trt_ck+
                            fd_focal_log_trt_ck,
                          family = quasibinomial,
                          data = dat)
    r2_split_mod_3 = as_tibble(glmm.hp(mod_loss_prop_3)$theoretical) %>% 
      mutate(variable = row.names(glmm.hp(mod_loss_prop_3)$theoretical)) %>% 
      relocate(variable, .before = 'Unique') %>% 
      rename(percent = `I.perc(%)`) %>%  
      mutate(year = unique(x$year)) %>% 
      mutate(mod = 'fd_focal_log_trt_ck')
    
    r2_split_mod_all = rbind(r2_split_mod_1,
                             r2_split_mod_2,
                             r2_split_mod_3)
   } else {
      r2_split_mod_all = NULL
    }
    r2_split_mod = rbind(r2_split_mod, r2_split_mod_all)
}

r2_split_mod$var_year_mod = paste(
  r2_split_mod$variable,
  r2_split_mod$year,
  r2_split_mod$mod,
  sep = '_'
)

dat_years_effects_r_nd_fd_on_loss_1$var_year_mod = paste(
  dat_years_effects_r_nd_fd_on_loss_1$variable,
  dat_years_effects_r_nd_fd_on_loss_1$year,
  dat_years_effects_r_nd_fd_on_loss_1$mod,
  sep = '_'
)

dat_years_effects_r_nd_fd_on_loss = dat_years_effects_r_nd_fd_on_loss_1 %>% 
  left_join(r2_split_mod[,c('var_year_mod', 'Individual', 'percent')],
            by = 'var_year_mod')

#### model based on lgfd_focal_trt_ck
ggplot()+
  geom_point(aes(x = year, y = estimate),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'lgfd_focal_trt_ck' &
                                variable == 'r_rant_trt_ck'&
                                year %in% c(1991:2000))))+
  #geom_errorbar(aes(x = year, y = estimate, ymin = lower_int,
                  #  ymax = upper_int),
               # data = (dat_years_effects_r_nd_fd_on_loss %>% 
                          #filter(mod == 'lgfd' &
                             #      variable == 'r_rant_trt_ck')))+ 
  labs(x = 'r_rant(trt-CK)', y = 'estimate')

ggplot()+
  geom_point(aes(x = year, y = estimate),
                    data = (dat_years_effects_r_nd_fd_on_loss %>% 
                              filter(mod == 'lgfd_focal_trt_ck' &
                                       variable == 'nd_focal_trt_ck'&
                                       year %in% c(1991:2000))))+
  #geom_errorbar(aes(x = year, y = estimate, ymin = lower_int,
               #     ymax = upper_int),
               # data = (dat_years_effects_r_nd_fd_on_loss %>% 
                    #      filter(mod == 'lgfd' &
                            #       variable == 'nd_focal_trt_ck')))+ 
  labs(x = 'nd(trt-CK)', y = 'estimate')

ggplot()+
  geom_point(aes(x = year, y = estimate),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'lgfd_focal_trt_ck' &
                                variable == 'lgfd_focal_trt_ck'&
                                year %in% c(1991:2000))))+
 # geom_errorbar(aes(x = year, y = estimate, ymin = lower_int,
                 #   ymax = upper_int),
              #  data = (dat_years_effects_r_nd_fd_on_loss %>% 
                        #  filter(mod == 'lgfd' &
                          #         variable == 'lgfd_focal_trt_ck')))+ 
  labs(x = 'fd(trt-CK)', y = 'estimate')

ggplot()+
  geom_point(aes(x = year, y = Individual),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'lgfd_focal_trt_ck' &
                                variable == 'r_rant_trt_ck')))+
  #geom_errorbar(aes(x = year, y = Individual, ymin = lower_int,
  #  ymax = upper_int),
  # data = (dat_years_effects_r_nd_fd_on_loss %>% 
  #filter(mod == 'lgfd' &
  #      variable == 'r_rant_trt_ck')))+ 
  labs(x = 'r_rant(trt-CK)', y = 'Partial-R2')

ggplot()+
  geom_point(aes(x = year, y = Individual),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'lgfd_focal_trt_ck' &
                                variable == 'nd_focal_trt_ck')))+
  #geom_errorbar(aes(x = year, y = Individual, ymin = lower_int,
  #     ymax = upper_int),
  # data = (dat_years_effects_r_nd_fd_on_loss %>% 
  #      filter(mod == 'lgfd' &
  #       variable == 'nd_focal_trt_ck')))+ 
  labs(x = 'nd(trt-CK)', y = 'Partial-R2')

ggplot()+
  geom_point(aes(x = year, y = Individual),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'lgfd_focal_trt_ck' &
                                variable == 'lgfd_focal_trt_ck')))+
  # geom_errorbar(aes(x = year, y = Individual, ymin = lower_int,
  #   ymax = upper_int),
  #  data = (dat_years_effects_r_nd_fd_on_loss %>% 
  #  filter(mod == 'lgfd' &
  #         variable == 'lgfd_focal_trt_ck')))+ 
  labs(x = 'fd(trt-CK)', y = 'Partial-R2')


#### model based on fd_focal_log_trt_ck
ggplot()+
  geom_point(aes(x = year, y = estimate),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'fd_focal_log_trt_ck' &
                                variable == 'r_rant_log_trt_ck'&
                                year %in% c(1991:2000))))+
  #geom_errorbar(aes(x = year, y = estimate, ymin = lower_int,
  #  ymax = upper_int),
  # data = (dat_years_effects_r_nd_fd_on_loss %>% 
  #filter(mod == 'lgfd' &
  #      variable == 'r_rant_log_trt_ck')))+ 
  labs(x = 'r_rant(trt-CK)', y = 'estimate')

ggplot()+
  geom_point(aes(x = year, y = estimate),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'fd_focal_log_trt_ck' &
                                variable == 'nd_focal_log_trt_ck'&
                                year %in% c(1991:2000))))+
  #geom_errorbar(aes(x = year, y = estimate, ymin = lower_int,
  #     ymax = upper_int),
  # data = (dat_years_effects_r_nd_fd_on_loss %>% 
  #      filter(mod == 'lgfd' &
  #       variable == 'nd_focal_trt_ck')))+ 
  labs(x = 'nd(trt-CK)', y = 'estimate')

ggplot()+
  geom_point(aes(x = year, y = estimate),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'fd_focal_log_trt_ck' &
                                variable == 'fd_focal_log_trt_ck'&
                                year %in% c(1991:2000))))+
  # geom_errorbar(aes(x = year, y = estimate, ymin = lower_int,
  #   ymax = upper_int),
  #  data = (dat_years_effects_r_nd_fd_on_loss %>% 
  #  filter(mod == 'lgfd' &
  #         variable == 'fd_focal_log_trt_ck')))+ 
  labs(x = 'fd(trt-CK)', y = 'estimate')

ggplot()+
  geom_point(aes(x = year, y = Individual),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'fd_focal_log_trt_ck' &
                                variable == 'r_rant_log_trt_ck')))+
  #geom_errorbar(aes(x = year, y = Individual, ymin = lower_int,
  #  ymax = upper_int),
  # data = (dat_years_effects_r_nd_fd_on_loss %>% 
  #filter(mod == 'lgfd' &
  #      variable == 'r_rant_log_trt_ck')))+ 
  labs(x = 'r_rant(trt-CK)', y = 'Partial-R2')

ggplot()+
  geom_point(aes(x = year, y = Individual),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'fd_focal_log_trt_ck' &
                                variable == 'nd_focal_log_trt_ck')))+
  #geom_errorbar(aes(x = year, y = Individual, ymin = lower_int,
  #     ymax = upper_int),
  # data = (dat_years_effects_r_nd_fd_on_loss %>% 
  #      filter(mod == 'lgfd' &
  #       variable == 'nd_focal_trt_ck')))+ 
  labs(x = 'nd(trt-CK)', y = 'Partial-R2')

ggplot()+
  geom_point(aes(x = year, y = Individual),
             data = (dat_years_effects_r_nd_fd_on_loss %>% 
                       filter(mod == 'fd_focal_log_trt_ck' &
                                variable == 'fd_focal_log_trt_ck')))+
  # geom_errorbar(aes(x = year, y = Individual, ymin = lower_int,
  #   ymax = upper_int),
  #  data = (dat_years_effects_r_nd_fd_on_loss %>% 
  #  filter(mod == 'lgfd' &
  #         variable == 'fd_focal_log_trt_ck')))+ 
  labs(x = 'fd(trt-CK)', y = 'Partial-R2')

dat_years_effects_r_nd_fd_on_loss$variable = factor(dat_years_effects_r_nd_fd_on_loss$variable,
                                                    levels = c("r_rant_trt_ck",
                                                               "nd_focal_trt_ck",
                                                               "lgfd_focal_trt_ck",  
                                                               "ablgfd_focal_trt_ck",
                                                               "(Intercept)"))
(Fig.S1_compare_estab_original = ggplot(NULL) +
    geom_point(aes(x = year, y = estimate),
               data = (dat_years_effects_r_nd_fd_on_loss %>% 
                         filter(mod == 'lgfd' &
                                  variable != '(Intercept)')))+
    geom_errorbar(aes(x = year, y = estimate, ymin = lower_int,
                      ymax = upper_int),
                  data = (dat_years_effects_r_nd_fd_on_loss %>% 
                            filter(mod == 'lgfd' &
                                     variable != '(Intercept)')))+
    facet_wrap(~variable,
               labeller=as_labeller(c("r_rant_trt_ck" = "r_rant(trt-CK)",
                                      "nd_focal_trt_ck" = "nd(trt-CK)",
                                      "lgfd_focal_trt_ck" = "fd(trt-CK)")),
               nrow = 1, ncol = 3)+
    scale_color_manual(values = c(colors_2d[1],
                                  colors_2d[2]),
                       labels = c("intro.estab_native" = "Successful",
                                  "intro.noestab_native" = "Failed"),
                       name = ' ')+
    scale_shape_manual(values = c(16,1),
                       labels = c("intro.estab_native" = "Successful",
                                  "intro.noestab_native" = "Failed"),
                       name = ' ')+
    coord_cartesian(xlim=c(-0.06, 0.11),ylim=c(-0.3, 0.42))+ # just control the lab, not the data
    labs(x = '  ', 
         y = 'Relative Fitness difference (RFD)') +
    geom_text(data = dat_text_est,
              mapping = aes(x = -0.027, y = 0.39, label = label),
              , size = 6
    ) + 
    guides(colour=guide_legend(title=NULL,
                               override.aes = list(linewidth = 0.3),
                               family = 'Arial'),
           shape=guide_legend(title=NULL,
                              family = 'Arial')) +
    
    theme_for_coe_plot() + 
    theme(legend.position = c(0.19, 0.6))
)


## export the figures
Fig.4_loss_prop = ggarrange(plot_model(mod_loss_prop_6, terms = 'r_rant_trt_ck',
                                       type = 'pred',
                                       show.data = T,title = '',
                                       axis.title = '') + 
                              labs(x = 'r_rant(Trt - Nil)', y = 'Loss probability'),
                            plot_model(mod_loss_prop_6,terms = 'nd_focal_trt_ck',
                                       type = 'pred',show.data = T,
                                       title = '',axis.title = '') + 
                              labs(x = 'ND(Trt - Nil)', y = ' '),
                            plot_model(mod_loss_prop_6,terms = 'lgfd_focal_trt_ck',
                                       type = 'pred',show.data = T,
                                       title = '',axis.title = '') + 
                              labs(x = 'FD(Trt - Nil)', y = ' '),
                            nrow = 1, ncol = 3, labels = c('a', 'b', 'c'),
                            common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
                            font.label = list(size = 17, face = "bold", color ="black"))

Fig.4 = ggarrange(r, ND, absCD,
                  pre_01_r, pre_01_nd_focal, pre_01_ablgfd_focal,
                  nrow = 2, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                 'd)', 'e)', 'f)'),
                  font.label = list(size = 120, face = "plain", color ="black"))

Fig.4_2 = ggarrange(pre_01_r, pre_01_nd_focal, pre_01_ablgfd_focal, pre_loss_ob_pred,
                  nrow = 2, ncol = 2, labels = c('a)', 'b)', 'c)', 'd)'),
                  common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
                  font.label = list(size = 100, face = "bold", color ="black"))

Fig.4_2_rant = ggarrange(pre_01_r_rant, pre_01_nd_focal, pre_01_ablgfd_focal, pre_loss_ob_pred,
                    nrow = 2, ncol = 2, labels = c('a)', 'b)', 'c)', 'd)'),
                    common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
                    font.label = list(size = 100, face = "bold", color ="black"))

emf('results analysing prior/Main_plot_202412/Fig.4_ricker_log.emf',
    width = 16*0.8*8, height = 16*0.8*8, coordDPI = 1200, 
    emfPlusFontToPath=TRUE, # setting emfPlusFontToPath=TRUE to 
    # ensure text looks correct on the viewing system
    units = 'cm')
Fig.4_2
dev.off() #turn off device and finalize file

emf('results analysing prior/Main_plot_202412/Fig.4_2_rant_ricker_log.emf',
    width = 16*0.8*8, height = 16*0.8*8, coordDPI = 1200, 
    emfPlusFontToPath=TRUE, # setting emfPlusFontToPath=TRUE to 
    # ensure text looks correct on the viewing system
    units = 'cm')
Fig.4_2_rant
dev.off() #turn off device and finalize file

emf('results analysing prior/Main_plot_202412/Fig.4_loss_prop.emf',
    width = 12*1.2, height = 4*1.2, coordDPI = 1200, 
    emfPlusFontToPath=TRUE, # setting emfPlusFontToPath=TRUE to 
    # ensure text looks correct on the viewing system
    units = 'cm')
Fig.4_loss_prop
dev.off() #turn off device and finalize file

