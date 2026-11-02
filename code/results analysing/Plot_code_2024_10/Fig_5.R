#### plot extinction ####
### Clear work place ###
rm(list = ls())

setwd("D:/R projects/Park Grass")

source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')
library(lme4)
library(lmerTest)
library(ggeffects)
library(sjPlot)
library(MuMIn)
library(ggplot2)
library(ggpubr)
library(dplyr)
library(svglite)
library(export)
library(devEMF)
library(cowplot)


load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_l.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_recent_trans_clear_l.rdata")
load("results analysing prior/Plot_code_2024_10/all_pre_ab_merge_focal.rdata")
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
#inter_all_merge = read.csv('inter_all_merge_justclear_compare_half1_new.csv', header = T)
library(readr)
inter_all_merge_sp_clear$lgfd = log10(inter_all_merge_sp_clear$fd)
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
               title="", dot.size=10, show.data = T) +
  labs(x = 'r', y = 'Species richness') +
  scale_x_reverse() +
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
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))

nd_pred = seq(min(sr_ndfd$nd), max(sr_ndfd$nd), length.out = 10)
ND = plot_model(mod_ext_nf, type="pred", terms=c("nd[0.7444546, 0.7699415, 0.7954284, 0.8209153, 0.8464022, 0.8718891, 0.8973760, 0.9228629, 0.9483498, 0.9738367]"),
                title="", dot.size=10, show.data = T) +
  labs(x = 'Niche difference', y = '') +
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
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))

abscd_pred = seq(min(sr_ndfd$ablgfd), max(sr_ndfd$ablgfd), length.out = 10)
absCD = plot_model(mod_ext_nf, type="pred",
                   terms=c("ablgfd[0.1114511, 0.2581460, 0.4048410, 0.5515359, 0.6982308, 0.8449258, 0.9916207, 1.1383157, 1.2850106, 1.4317056]"),
                   title="", dot.size=10, show.data = T) +
  labs(x = 'Absolute competitive difference', y = '') +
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
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))

### interactive effects for r nd fd
r_pred_inter = seq(min(sr_ndfd$r_i_j), max(sr_ndfd$r_i_j), length.out = 3)
r_ND = plot_model(mod_ext_nf_inter, type="pred",
                  terms=c("nd[0.0752816, 0.1717733, 0.2682650, 0.3647568, 0.4612485, 0.5577402, 0.6542319, 0.7507237, 0.8472154, 0.9437071]",
                          "r_i_j[0.9659974, 2.2058482, 3.4456991]"),
                  title="", show.legend=T, legend.title="r",
                  dot.size=10, show.data = F) +
  labs(x = 'Niche difference', y = 'Species richness') +
  #xlim(c(0, 0.6)) + ylim(c(-10, 100)) + 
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
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))

r_absCD = plot_model(mod_ext_nf_inter, type="pred",
                     terms=c("ablgfd[0.09854663,0.17895731, 0.25936799, 0.33977868, 0.42018936, 0.50060004, 0.58101072, 0.66142140, 0.74183208, 0.82224277]",
                             "r_i_j[0.9659974, 2.2058482, 3.4456991]"),
                     title="", show.legend=T, legend.title="r",
                     dot.size=10, show.data = F) +
  labs(x = 'Absolute competitive difference', y = '') +
  #ylim(c(0, 50)) +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))
abscd_pred_inter = seq(min(sr_ndfd$ablgfd), max(sr_ndfd$ablgfd), length.out = 3)
ND_absCD = plot_model(mod_ext_nf, type="pred",
                      terms=c("nd[0.0752816, 0.1717733, 0.2682650, 0.3647568, 0.4612485, 0.5577402, 0.6542319, 0.7507237, 0.8472154, 0.9437071]",
                              "ablgfd[0.09854663, 0.46039470, 0.82224277]"),
                      title="", show.legend=T,
                      legend.title="abs CD",
                      dot.size=10, show.data = F) +
  labs(x = 'Niche difference', y = '') +
  #ylim(c(0, 50)) +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))


#### species level relative abundance
#### survivor ~ r+nd+fd ##########
mod_all_ab_sp_focal_1 = glmer(survive ~ r + nd_focal + lgfd_focal + (1|species),
                            data = all_pre_ab_merge_focal, family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_1)
mod_all_ab_sp_focal_2 = glmer(survive ~ r + nd_focal + lgfd_focal + (1|plot),
                            data = all_pre_ab_merge_focal, family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_2)
mod_all_ab_sp_focal_3 = glmer(survive ~ r + nd_focal + ablgfd_focal + (1|species),
                            data = all_pre_ab_merge_focal, family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_3)
mod_all_ab_sp_focal_4 = glmer(survive ~ r + nd_focal + ablgfd_focal + (1|plot)  + (1|species),
                            data = all_pre_ab_merge_focal, family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_4)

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
max(all_pre_ab_merge_focal$ablgfd_focal)
min(all_pre_ab_merge_focal$ablgfd_focal)
v = seq(0, 0.8, 0.01)
pre_mod_01_ablgfd_focal = as.data.frame(ggpredict(mod_all_ab_sp_focal_4,
                                              terms=c("ablgfd_focal[v]"),
                                              type = 'fixed'))
colnames(pre_mod_01_ablgfd_focal)[1] = 'ablgfd_focal'
pre_mod_01_ablgfd_focal$ablgfd_focal = as.numeric(as.character(pre_mod_01_ablgfd_focal$ablgfd_focal))



pre_01_r = ggplot() +
  #ggtitle('all data_r+nd+fd') +
  #geom_rug(sides = "b", size = 1) +
  geom_point(data = all_pre_ab_merge_focal, aes(x = r, y = survive
                                               # ,color = fg
                                                ),
             size = 4,
             alpha = 0.5)+
  geom_ribbon(data = pre_mod_01_r, aes(x = r,
                                       y = predicted,
                                       ymin = conf.low,
                                       ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_01_r, 
            aes(x = r,
                y = predicted), size = 2)+
  labs(x = 'r', y = 'Survival probability')+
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


pre_01_nd_focal = ggplot() +
  #ggtitle('all data_r+nd+fd') +
  #geom_rug(sides = "b", size = 1) +
  geom_point(data = all_pre_ab_merge_focal, aes(x = nd_focal, y = survive
                                                # ,color = fg
  ),
  size = 4,
  alpha = 0.5)+
  geom_ribbon(data = pre_mod_01_nd_focal, aes(x = nd_focal ,
                                       y = predicted,
                                       ymin = conf.low,
                                       ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_01_nd_focal, 
            aes(x = nd_focal ,
                y = predicted), size = 2,
            linetype = 2)+
  labs(x = 'nd_focal ', y = '  ')+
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

pre_01_ablgfd_focal = ggplot() +
  #ggtitle('all data_r+nd+fd') +
  #geom_rug(sides = "b", size = 1) +
  geom_point(data = all_pre_ab_merge_focal, aes(x = ablgfd_focal, y = survive
                                                # ,color = fg
  ),
  size = 4,
  alpha = 0.5)+
  geom_ribbon(data = pre_mod_01_ablgfd_focal, aes(x = ablgfd_focal ,
                                              y = predicted,
                                              ymin = conf.low,
                                              ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_01_ablgfd_focal, 
            aes(x = ablgfd_focal ,
                y = predicted), size = 2,
            linetype = 1)+
  labs(x = 'ablgfd_focal ', y = '  ')+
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
                  font.label = list(size = 70, face = "plain", color ="black"))

Fig.5_for_gradu = ggarrange(r, ND, absCD,
                            nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'),
                            font.label = list(size = 50, face = "bold", color ="black"))

Fig.5_for_thesis = ggarrange(r, ND, absCD,
                             r_ND, r_absCD, ND_absCD,
                             nrow = 2, ncol = 3, labels = c('A)', 'B)', 'C)',
                                                            'D)', 'E)', 'F)'),
                             font.label = list(size = 50, face = "bold", color ="black"))

emf('results analysing prior/Main_plot_202410/Fig.5.emf',
    width = 120, height = 80, coordDPI = 1200, 
    emfPlusFontToPath=TRUE, # setting emfPlusFontToPath=TRUE to 
    # ensure text looks correct on the viewing system
    units = 'cm')
Fig.5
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



