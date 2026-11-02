#### plot extinction ####
### Clear work place ###
rm(list = ls())

setwd("D:/R projects/Park Grass")

source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

# Package management
# list of packages
requirements = c("lme4", "lmerTest", "ggeffects", "sjPlot", "MuMIn", 
                 "devEMF", "ggplot2", "cowplot", "ggpubr",
                 "sjPlot", "stringr", "dplyr", "svglite", "export")
# Load the required packages, or if a package is not available, install from CRAN
lapply(requirements, function(x) {
  if(!require(x, character.only = T)){
    install.packages(x)
  }
})


load("results analysing prior/Plot_code_2024_12/all_pre_ab_merge_focal_ricker_logn1.rdata")

colors_2d = c('#0072b2',"#CC79A7")
colors_3d = c('#0072b2', "#019E74", "#CC79A7")

#### load data derived from best model: ricker_log
setwd("D:/R projects/Park Grass")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_rant.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_rant.rdata")


### load data

#### survivor ~ r+nd+fd ##########
all_pre_ab_merge_focal_treat = all_pre_ab_merge_focal %>% 
  filter(!(dim == 0) | !(pH > 6.5))

mod_all_ab_sp_focal_4 = glmer(survive ~ r + nd_focal + ablgfd_focal
                              + (1|plot)  + (1|species),
                            data = all_pre_ab_merge_focal,
                            family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_4)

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
              alpHa = 0.5)+
  geom_ribbon(data = pre_mod_01_r, aes(x = r,
                                       y = predicted,
                                       ymin = conf.low,
                                       ymax = conf.high),
              alpHa = .5) +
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
  theme_custom() + 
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
              alpHa = 0.5)+
  geom_ribbon(data = pre_mod_01_nd_focal, aes(x = nd_focal,
                                       y = predicted,
                                       ymin = conf.low,
                                       ymax = conf.high),
              alpHa = .5) +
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
  theme_custom() + 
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
              alpHa = 0.5)+
  geom_ribbon(data = pre_mod_01_ablgfd_focal, aes(x = ablgfd_focal,
                                              y = predicted,
                                              ymin = conf.low,
                                              ymax = conf.high),
              alpHa = .5) +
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
  theme_custom() + 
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
                alpHa = 0.5, color = "grey50",)+
    geom_ribbon(data = pre_mod_loss_ob_pred, aes(x = predicted_loss,
                                                    y = predicted,
                                                    ymin = conf.low,
                                                    ymax = conf.high),
                alpHa = .5, fill = 'darkgrey', alpHa = 0.5) +
    geom_line(data = pre_mod_loss_ob_pred, 
              aes(x = predicted_loss,
                  y = predicted),
              linewidth = 4,
              linetype = 1,color = 'black')+
    scale_x_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    labs(x = 'Predicted loss probability', y = 'Observed loss probability')+
    theme_custom() + 
    theme(legend.position = c(0.5, 0.5),
          legend.title = element_blank(),
          legend.backgrouablgfd = element_blank(),
          legend.key = element_blank()))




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
                alpHa = 0.5)+
    geom_ribbon(data = pre_mod_01_r, aes(x = r,
                                         y = predicted,
                                         ymin = conf.low,
                                         ymax = conf.high),
                alpHa = .5) +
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
    theme_custom() + 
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
                alpHa = 0.5)+
    geom_ribbon(data = pre_mod_01_r_rant, aes(x = r_rant,
                                         y = predicted,
                                         ymin = conf.low,
                                         ymax = conf.high),
                alpHa = .5) +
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
    theme_custom() + 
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
                alpHa = 0.5)+
    geom_ribbon(data = pre_mod_01_nd_focal, aes(x = nd_focal,
                                                y = predicted,
                                                ymin = conf.low,
                                                ymax = conf.high),
                alpHa = .5) +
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
    theme_custom() + 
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
                alpHa = 0.5)+
    geom_ribbon(data = pre_mod_01_ablgfd_focal, aes(x = ablgfd_focal,
                                                    y = predicted,
                                                    ymin = conf.low,
                                                    ymax = conf.high),
                alpHa = .5) +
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
    theme_custom() + 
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
                alpHa = 0.5, color = "grey50",)+
    geom_ribbon(data = pre_mod_loss_ob_pred, aes(x = predicted_loss,
                                                 y = predicted,
                                                 ymin = conf.low,
                                                 ymax = conf.high),
                alpHa = .5, fill = 'darkgrey', alpHa = 0.5) +
    geom_line(data = pre_mod_loss_ob_pred, 
              aes(x = predicted_loss,
                  y = predicted),
              linewidth = 4,
              linetype = 1,color = 'black')+
    scale_x_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    labs(x = 'Predicted loss probability', y = 'Observed loss probability')+
    theme_custom() + 
    theme(legend.position = c(0.5, 0.5),
          legend.title = element_blank(),
          legend.backgrouablgfd = element_blank(),
          legend.key = element_blank()))





#### loss_proportion ~ r(CK) + ND_focal(CK) + FD_focal(CK) ####

all_pre_ab_merge_focal_sp = split(all_pre_ab_merge_focal,
                                  all_pre_ab_merge_focal$species)

all_pre_ab_merge_focal_loss_prop = lapply(all_pre_ab_merge_focal_sp, function(x){
  #sp1 = all_pre_ab_merge_focal_sp[[1]]
  sp1 = x
  treat_group = (sp1 %>% 
                   filter(!(dim == 0) | !(pH > 6.5)))$survive
  loss_prop = length(which(treat_group == 0))/length(treat_group)
  r_ck = mean((sp1 %>% 
            filter((dim == 0) & (pH > 6.5)))$r)
  r_trt = mean((sp1 %>% 
             filter(!(dim == 0) | !(pH > 6.5)))$r)
  r_trt_ck = r_trt - r_ck
  
  r_rant_ck = mean((sp1 %>% 
                 filter((dim == 0) & (pH > 6.5)))$r_rant)
  r_rant_trt = mean((sp1 %>% 
                  filter(!(dim == 0) | !(pH > 6.5)))$r_rant)
  r_rant_trt_ck = r_rant_trt - r_rant_ck
  
  nd_focal_ck = mean((sp1 %>% 
                 filter((dim == 0) & (pH > 6.5)))$nd_focal)
  nd_focal_trt = mean((sp1 %>% 
                  filter(!(dim == 0) | !(pH > 6.5)))$nd_focal)
  nd_focal_trt_ck = nd_focal_trt - nd_focal_ck
  
  lgfd_focal_ck = mean((sp1 %>% 
                        filter((dim == 0) & (pH > 6.5)))$lgfd_focal)
  lgfd_focal_trt = mean((sp1 %>% 
                         filter(!(dim == 0) | !(pH > 6.5)))$lgfd_focal)
  lgfd_focal_trt_ck = lgfd_focal_trt - lgfd_focal_ck
  
  ablgfd_focal_ck = mean((sp1 %>% 
                          filter((dim == 0) & (pH > 6.5)))$ablgfd_focal)
  ablgfd_focal_trt = mean((sp1 %>% 
                           filter(!(dim == 0) | !(pH > 6.5)))$ablgfd_focal)
  ablgfd_focal_trt_ck = ablgfd_focal_trt - ablgfd_focal_ck
  
  dat1 = data.frame(species = unique(sp1$species),
                    loss_prop = loss_prop,
                    r_ck = r_ck,
                    r_trt = r_trt,
                    r_trt_ck = r_trt_ck,
                    
                    r_rant_ck = r_rant_ck,
                    r_rant_trt = r_rant_trt,
                    r_rant_trt_ck = r_rant_trt_ck,
                    
                    nd_focal_ck = nd_focal_ck,
                    nd_focal_trt = nd_focal_trt,
                    nd_focal_trt_ck = nd_focal_trt_ck,
                    
                    lgfd_focal_ck = lgfd_focal_ck,
                    lgfd_focal_trt = lgfd_focal_trt,
                    lgfd_focal_trt_ck = lgfd_focal_trt_ck,
                    
                    ablgfd_focal_ck = ablgfd_focal_ck,
                    ablgfd_focal_trt = ablgfd_focal_trt,
                    ablgfd_focal_trt_ck = ablgfd_focal_trt_ck)
                    
  return(dat1)
})

dat_loss_prop = data.table::rbindlist(all_pre_ab_merge_focal_loss_prop)

dat_loss_prop_c = dat_loss_prop %>% filter(loss_prop != 0)


mod_loss_prop = lm(loss_prop ~ r_ck + nd_focal_ck+
                        ablgfd_focal_ck,
                         data = dat_loss_prop)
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

mod_loss_prop_1 = lm(loss_prop ~ r_ck + nd_focal_ck+
                     lgfd_focal_ck,
                   data = dat_loss_prop)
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

mod_loss_prop_2 = lm(loss_prop ~ r_trt + nd_focal_trt+
                       ablgfd_focal_trt,
                     data = dat_loss_prop)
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
summary(mod_loss_prop_2)


mod_loss_prop_3 = lm(loss_prop ~ r_trt + nd_focal_trt+
                       lgfd_focal_trt,
                     data = dat_loss_prop)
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
summary(mod_loss_prop_3)

mod_loss_prop_4 = lm(loss_prop ~ r_trt_ck + nd_focal_trt_ck+
                       ablgfd_focal_trt_ck,
                     data = dat_loss_prop)
ggarrange(plot_model(mod_loss_prop_4, terms = 'r_trt_ck',
                     type = 'pred',
                     show.data = T,title = '',
                     axis.title = '') ,
          plot_model(mod_loss_prop_4,terms = 'nd_focal_trt_ck',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          plot_model(mod_loss_prop_4,terms = 'ablgfd_focal_trt_ck',
                     type = 'pred',show.data = T,
                     title = '',axis.title = ''),
          nrow = 1, ncol = 3, labels = c('a', 'b', 'c'),
          common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
          font.label = list(size = 17, face = "bold", color ="black"))
summary(mod_loss_prop_4)

mod_loss_prop_5 = lm(loss_prop ~ r_trt_ck + nd_focal_trt_ck+
                       lgfd_focal_trt_ck,
                     data = dat_loss_prop)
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
summary(mod_loss_prop_5)
plot_model(mod_loss_prop_5, type = 'pred',
           show.data = T)

mod_loss_prop_6 = lm(loss_prop ~ r_rant_trt_ck + nd_focal_trt_ck+
                       lgfd_focal_trt_ck,
                     data = dat_loss_prop)
summary(mod_loss_prop_6)
plot_model(mod_loss_prop_6, type = 'pred',
           show.data = T)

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

mod_loss_prop_beta_reg = betareg::betareg(loss_prop ~ r_trt_ck + nd_focal_trt_ck+
                       lgfd_focal_trt_ck,
                     data = dat_loss_prop_c)
summary(mod_loss_prop_beta_reg)


## export the figures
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

