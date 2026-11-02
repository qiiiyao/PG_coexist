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


load("results analysing prior/Plot_code_2024_10/all_pre_ab_merge_focal_ricker_logn1.rdata")

colors_2d = c("grey50","#CC79A7")
colors_3d_1 = c("grey50", "#009E73", "#f2c949")
colors_3d_2 = c("#48a3a5", "#f2c949", "#CC79A7")

## Analyzing the data derived from best model: ricker_log(n)
inter_all_merge_sp_clear = as.data.frame(inter_all_merge_sp_clear_l$ricker_log)
inter_all_merge_justclear = as.data.frame(inter_all_merge_justclear_l$ricker_log)
inter_all_recent_trans_clear = as.data.frame(inter_all_recent_trans_clear_l$ricker_log)

rm(inter_all_merge_justclear_l)
rm(inter_all_recent_trans_clear_l)
rm(inter_all_merge_sp_clear_l)

# Excluding FYM treatment
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% filter(!is.na(dim))
inter_all_merge_justclear = inter_all_merge_justclear %>% filter(!is.na(dim))


### load data
### compare species richness 
inter_all_merge_sp_clear$ablgfd = abs(inter_all_merge_sp_clear$lgfd)
inter_all_merge_sp_clear$diff_nf = inter_all_merge_sp_clear$nd-inter_all_merge_sp_clear$ablgfd 

nrow(inter_all_merge_sp_clear)
str(inter_all_merge_sp_clear)

## species richness and nd fd
## species richness
sr_ndfd = inter_all_merge_sp_clear %>%
  group_by(plot) %>%
  summarise_at(c('r_i', 'r_j',
                 'nd','lgfd','ablgfd','diff_nf','sr'), mean)
colnames(inter_all_merge_sp_clear)

sr_ndfd$r_i_j = (sr_ndfd$r_i + sr_ndfd$r_j)/2
plot(sr_ndfd$nd, sr_ndfd$sr)
plot(sr_ndfd$ablgfd, sr_ndfd$sr)
plot(sr_ndfd$r_i_j, sr_ndfd$sr)

#hist(sr_ndfd$sr)
#plot(sr_ndfd$r_i_j, sr_ndfd$sr)
#summary(lm(sr~r_i_j, data = sr_ndfd))
#plot(sr_ndfd$nd, sr_ndfd$sr)
#summary(lm(sr~nd, data = sr_ndfd))
#plot(sr_ndfd$lgfd, sr_ndfd$sr)
#summary(lm(sr~lgfd, data = sr_ndfd))
#plot(sr_ndfd$ablgfd, sr_ndfd$sr)
#summary(lm(sr~ablgfd, data = sr_ndfd))
#plot(sqrt(sr_ndfd$ablgfd), sr_ndfd$sr)
#summary(lm(sr~sqrt(ablgfd), data = sr_ndfd))

#mod_ext_nf = lm(sr ~ r_i_j + nd + ablgfd, data = sr_ndfd)
# Species richness is count data so need poisson distribution
sr_ndfds = sr_ndfd
ncol_s = which(colnames(sr_ndfds) %in% c('r_i_j', 'nd', 'ablgfd', 'diff_nf'))
sr_ndfds[,ncol_s] = scale(sr_ndfds[,ncol_s])
car::vif(glm(sr ~ r_i_j + nd + ablgfd, 
             family="poisson", data=sr_ndfds))
#### no colinearity problems

mod_ext_nfs = glm(sr ~ r_i_j + nd + ablgfd, 
                 family="poisson", data=sr_ndfds)
mod_ext_nf = glm(sr ~ r_i_j + nd + ablgfd, 
                  family="poisson", data=sr_ndfd)

plot(mod_ext_nf)
summary(mod_ext_nf)
summary(mod_ext_nfs)
write.csv(sr_single,
          'sr_single.csv')
plot_model(mod_ext_nf, type="pred", terms=c("r_i_j"))
plot_model(mod_ext_nf, type="pred", terms=c("nd"))
plot_model(mod_ext_nf, type="pred", terms=c("ablgfd"))
plot(mod_ext_nf)

#mod_ext_nf = lm(sr ~ r_i_j + nd + ablgfd + r_i_j:nd + r_i_j:ablgfd + nd:ablgfd,
#                data = sr_ndfd)
mod_ext_nf_inters = glm(sr ~ r_i_j + nd + ablgfd + r_i_j:nd + r_i_j:ablgfd + nd:ablgfd,
                 family="poisson", data = sr_ndfds)
mod_ext_nf_inter = glm(sr ~ r_i_j + nd + ablgfd + r_i_j:nd + r_i_j:ablgfd + nd:ablgfd,
                        family="poisson", data = sr_ndfd)

op = par(mfrow = c(2,2))
plot(mod_ext_nf)
summary(mod_ext_nf_inters)
sr_interac = drop1_me(mod_ext_nf_inters, 
                      scope = c('r_i_j:nd',
                                'r_i_j:ablgfd',
                                'nd:ablgfd'),
                      test="Chi")
#write.csv(sr_interac,
   #       'sr_interac.csv')
## r plot
# r ~ single
r_pred = seq(min(sr_ndfd$r_i_j), max(sr_ndfd$r_i_j), length.out = 10)
r = plot_model(mod_ext_nf, type="pred",
               terms=c("r_i_j[1.838247, 2.108385, 2.378523, 2.648662, 2.918800, 3.188938, 3.459077, 3.729215, 3.999354, 4.269492]"),
               title="",  show.data = T, colors = "#666666") +
  labs(x = 'r', y = 'Species richness') +
  scale_x_reverse() +
  theme_test()

nd_pred = seq(min(sr_ndfd$nd), max(sr_ndfd$nd), length.out = 10)
ND = plot_model(mod_ext_nf, type="pred", terms=c("nd[0.7444546, 0.7699415, 0.7954284, 0.8209153, 0.8464022, 0.8718891, 0.8973760, 0.9228629, 0.9483498, 0.9738367]"),
                title="",  show.data = T, color = "#666666") +
  labs(x = 'Niche difference', y = '') +
  theme_test()

abscd_pred = seq(min(sr_ndfd$ablgfd), max(sr_ndfd$ablgfd), length.out = 10)
absCD = plot_model(mod_ext_nf, type="pred",
                   terms=c("ablgfd[0.1114511, 0.2581460, 0.4048410, 0.5515359, 0.6982308, 0.8449258, 0.9916207, 1.1383157, 1.2850106, 1.4317056]"),
                   title="",  show.data = T, color = "#666666") +
  labs(x = 'Absolute competitive difference', y = '') +
  theme_test()

### interactive effects for r nd fd
r_pred_inter = seq(min(sr_ndfd$r_i_j), max(sr_ndfd$r_i_j), length.out = 3)
r_ND = plot_model(mod_ext_nf_inter, type="pred",
                  terms=c("nd[0.0752816, 0.1717733, 0.2682650, 0.3647568, 0.4612485, 0.5577402, 0.6542319, 0.7507237, 0.8472154, 0.9437071]",
                          "r_i_j[0.9659974, 2.2058482, 3.4456991]"),
                  title="", show.legend=T, legend.title="r",
                  show.data = F) +
  labs(x = 'Niche difference', y = 'Species richness') +
  #xlim(c(0, 0.6)) + ylim(c(-10, 100)) + 
  theme_test()

r_absCD = plot_model(mod_ext_nf_inter, type="pred",
                     terms=c("ablgfd[0.09854663,0.17895731, 0.25936799, 0.33977868, 0.42018936, 0.50060004, 0.58101072, 0.66142140, 0.74183208, 0.82224277]",
                             "r_i_j[0.9659974, 2.2058482, 3.4456991]"),
                     title="", show.legend=T, legend.title="r",
                     show.data = F) +
  labs(x = 'Absolute competitive difference', y = '') +
  #ylim(c(0, 50)) +
  theme_test()
abscd_pred_inter = seq(min(sr_ndfd$ablgfd), max(sr_ndfd$ablgfd), length.out = 3)
ND_absCD = plot_model(mod_ext_nf, type="pred",
                      terms=c("nd[0.0752816, 0.1717733, 0.2682650, 0.3647568, 0.4612485, 0.5577402, 0.6542319, 0.7507237, 0.8472154, 0.9437071]",
                              "ablgfd[0.09854663, 0.46039470, 0.82224277]"),
                      title="", show.legend=T,
                      legend.title="abs CD",
                      show.data = F) +
  labs(x = 'Niche difference', y = '') +
  #ylim(c(0, 50)) +
  theme_test()


#### species level relative abundance
#### survivor ~ r+nd+fd ##########
all_pre_ab_merge_focal_treat = all_pre_ab_merge_focal %>% 
  filter(!(dim == 0) | !(ph > 6.5))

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
  scale_fill_manual(values=rev(colors_3d_1[1:2]),
                    labels = c('Predicted data',
                               'Raw data'))+
  scale_color_manual(values=rev(colors_3d_1[1:2]),  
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
  scale_fill_manual(values=rev(colors_3d_1[1:2]),
                    labels = c('Predicted data',
                               'Raw data'))+
  scale_color_manual(values=rev(colors_3d_1[1:2]),  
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
  scale_fill_manual(values=rev(colors_3d_1[1:2]),
                    labels = c('Predicted data',
                               'Raw data'))+
  scale_color_manual(values=rev(colors_3d_1[1:2]),  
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
    theme_custom() + 
    theme(legend.position = c(0.5, 0.5),
          legend.title = element_blank(),
          legend.backgrouablgfd = element_blank(),
          legend.key = element_blank()))

coeffs_all = data.frame(para = c('r', 'nd', 'fd'),
                        point = c(summary(mod_01_ml)$coefficients[2,1],
                                  summary(mod_01_ml)$coefficients[3,1],
                                  summary(mod_01_ml)$coefficients[4,1]),
                        CI = c(summary(mod_01_ml)$coefficients[2,2]*1.96,
                               summary(mod_01_ml)$coefficients[3,2]*1.96,
                               summary(mod_01_ml)$coefficients[4,2]*1.96))

pre_res_ra_r = ggplot(coeffs_all, aes(x=point, y=para)) + 
  geom_pointrange(aes(xmin=point-CI, xmax=point+CI), size = 5) + 
  geom_vline(aes(xintercept=0), colour="#BB0000", linetype="dashed", size = 2) +
  ggtitle('all data_01~r+nd+fd')+
  labs(x = 'Coefficients estimated', y = '') +
  scale_color_manual(labels=c(0, 1), values = c(2, 4))+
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



Fig.5 = ggarrange(r, ND, absCD,
                  pre_01_r, pre_01_nd_focal, pre_01_ablgfd_focal,
                  nrow = 2, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                 'd)', 'e)', 'f)'),
                  font.label = list(size = 120, face = "plain", color ="black"))

Fig.5_2 = ggarrange(pre_01_r, pre_01_nd_focal, pre_01_ablgfd_focal, pre_loss_ob_pred,
                  nrow = 2, ncol = 2, labels = c('a)', 'b)', 'c)', 'd)'),
                  common.legend = TRUE, legend="bottom", hjust = 0.05, vjust = 1,
                  font.label = list(size = 100, face = "bold", color ="black"))



emf('results analysing prior/Main_plot_202410/Fig.5_ricker_log.emf',
    width = 16*0.8*8, height = 16*0.8*8, coordDPI = 1200, 
    emfPlusFontToPath=TRUE, # setting emfPlusFontToPath=TRUE to 
    # ensure text looks correct on the viewing system
    units = 'cm')
Fig.5_2
dev.off() #turn off device and finalize file

ggsave('results analysing prior/Main_plot_202410/Fig.5.svg',
       plot = Fig.5, 
       width = 120, height = 80, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.5_for_gradu.svg',
       plot = Fig.5_for_gradu, 
       width = 160, height = 60, dpi = 300, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.5_for_thesis.svg',
       plot = Fig.5_for_thesis, 
       width = 120, height = 80, dpi = 300, units = 'cm',
       limitsize = F)



