### Clear work place ###
rm(list = ls())

setwd("D:/R projects/Park Grass")

source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')
library(lme4)
library(lmerTest)
library(ggeffects)
library(MuMIn)
library(dplyr)
library(ggplot2)
library(vegan)
library(ggpubr)
library(ggvegan)

colors_2d = c("grey50","#CC79A7")
colors_3d_1 = c("grey50", "#009E73", "#f2c949")
colors_3d_2 = c("#48a3a5", "#f2c949", "#CC79A7")

#### Get the background data
source("data preparation/data preparation for abcd_sp_rare_fg.R")
setwd("D:/R projects/Park Grass")
source("data preparation/data preparation for longul_sp_rare_fg.R")

#### load data
setwd("D:/R projects/Park Grass")
load("results analysing prior/Plot_code_2024_11/all_pre_ra_m.rdata")
load("results analysing prior/Plot_code_2024_11/all_pre_r_c.rdata")
load("results analysing prior/Plot_code_2024_11/all_pre_nd_focal_c.rdata")
load("results analysing prior/Plot_code_2024_11/all_pre_absfd_focal_c.rdata")


all_pre_ra_m$Forb = 0
all_pre_ra_m$Legume = 0
all_pre_ra_m$Grass = 0

all_pre_ra_m = as.data.frame(t(apply(all_pre_ra_m, 
                     1,
                     function(x){
                       grass = sum(as.numeric(x[which(names(x) %in% Grass)]),
                                   na.rm = T)
                       forb = sum(as.numeric(x[which(names(x) %in% Forb)]),
                                  na.rm = T)
                       legume = sum(as.numeric(x[which(names(x) %in% Legume)]),
                                    na.rm = T)
                       x[which(names(x) == 'Legume')] = legume
                       x[which(names(x) == 'Forb')] = forb  
                       x[which(names(x) == 'Grass')] = grass
                       return(x)
                         })))

#### Analyzing the data derived from best performance model: ricker_log
#### mat(species_abundance) ~ mat(N_type + N_amount + pH + P) ####
spe_ra_fg = apply(as.matrix(all_pre_ra_m[,c(colnames(all_pre_r_c)[10:ncol(all_pre_r_c)],
                                         'Grass', 'Forb', 'Legume')]),
               2,
               function(x){y = as.numeric(x)
                           y[which(is.na(x))] = 0.001
                           return(y)}) 

spe_ra = apply(as.matrix(all_pre_ra_m[,colnames(all_pre_r_c)[10:ncol(all_pre_r_c)]]),
               2,
               function(x){y = as.numeric(x)
               y[which(is.na(x))] = 0.001
               return(y)}) 

all_pre_ra_m$N_amount = as.numeric(all_pre_ra_m$N_amount)
all_pre_ra_m$P = as.numeric(all_pre_ra_m$P)
all_pre_ra_m$ph = as.numeric(all_pre_ra_m$ph)
all_pre_ra_m$N_type = as.factor(all_pre_ra_m$N_type)
rownames(all_pre_ra_m) = all_pre_ra_m$plot

rda_ra = rda(spe_ra ~ N_type + N_amount + P + ph,
             scale = T,
             data=all_pre_ra_m)

data_rda_ra = fortify(rda_ra)
data_rda_ra$fg = 0
data_rda_ra[data_rda_ra$label %in% Grass,]$fg = 'Grass'
data_rda_ra[data_rda_ra$label %in% Forb,]$fg = 'Forb'
data_rda_ra[data_rda_ra$label %in% Legume,]$fg = 'Legume'
data_rda_ra[data_rda_ra$score == 'sites',]$label = all_pre_ra_m$plot

(plot_rda_ra = ggplot()+
    geom_point(data = (data_rda_ra %>% filter(score == 'species')),
               mapping = aes(x = RDA1, y = RDA2, color = fg),
                shape = 21, size = 5, stroke = 1,
                alpha = 0.8)+
    #geom_text(data = (data_rda_ra %>% filter(score == 'sites')),
            #  aes(x = RDA1, y = RDA2, label = label),
            #  vjust = -1, size = 3)+
    #geom_text(data = (data_rda_ra %>% filter(score == 'species')),
             # aes(x = RDA1, y = RDA2, color = fg, label = label),
             # vjust = -1, size = 3)+
    geom_segment(data = (data_rda_ra %>% filter(score %in% c('biplot', 'centroids')))[3:8,],
                 aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
                 arrow = arrow(length = unit(0.5, "cm"),
                               type = 'open'),
                 linewidth = 1.7,
                 color = "gray50") +
    geom_text(data = (data_rda_ra %>% filter(score %in% c('biplot', 'centroids')))[3:8,],
              aes(x = RDA1, y = RDA2, label = label),
              color = "black", vjust = -1) +
    scale_color_manual(values = colors_3d_2)+
    #geom_pointrange(data = mod_r_i_single_lme_N_type_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    #ggplot()+
    labs(title = "Abundance",
         x = "RDA1",
         y = "RDA2") +
    scale_x_continuous(limits = c(-1.2, 1))+
    scale_y_continuous(limits = c(-1.2, 1))+
    theme_test()
  )

plot(rda_ra, disp='wa')
plot_rda_ra = autoplot(rda_ra,
                       arrows = F,
                       geom = 'point') + 
               scale_x_continuous(limits = c(-2.3, 1.5))+
               ggtitle('Abundance')+
               theme_test()


#### mat(species_presence) ~ mat(N_type + N_amount + pH + P) ####
spe_ab = apply(as.matrix(all_pre_ra_m[,colnames(all_pre_r_c)[10:ncol(all_pre_r_c)]]),
               2,
               function(x){y = as.numeric(x)
               y[which(x>0)] = 1
               y[which(is.na(x))] = 0
               return(y)}) 

all_pre_ra_m$N_amount = as.numeric(all_pre_ra_m$N_amount)
all_pre_ra_m$P = as.numeric(all_pre_ra_m$P)
all_pre_ra_m$ph = as.numeric(all_pre_ra_m$ph)
all_pre_ra_m$N_type = as.factor(all_pre_ra_m$N_type)
rownames(all_pre_ra_m) = all_pre_ra_m$plot

rda_ab = rda(spe_ab ~ N_type + N_amount + P + ph,
             scale = T,
             data=all_pre_ra_m)

data_rda_ab = fortify(rda_ab)
data_rda_ab$fg = 0
data_rda_ab[data_rda_ab$label %in% Grass,]$fg = 'Grass'
data_rda_ab[data_rda_ab$label %in% Forb,]$fg = 'Forb'
data_rda_ab[data_rda_ab$label %in% Legume,]$fg = 'Legume'
data_rda_ab[data_rda_ab$score == 'sites',]$label = all_pre_ra_m$plot

(plot_rda_ab = ggplot()+
    geom_point(data = (data_rda_ab %>% filter(score == 'species')),
               mapping = aes(x = RDA1, y = RDA2, color = fg),
               shape = 21, size = 5, stroke = 1,
               alpha = 0.8)+
    #geom_text(data = (data_rda_ab %>% filter(score == 'sites')),
    #  aes(x = RDA1, y = RDA2, label = label),
    #  vjust = -1, size = 3)+
    #geom_text(data = (data_rda_ab %>% filter(score == 'species')),
    # aes(x = RDA1, y = RDA2, color = fg, label = label),
    # vjust = -1, size = 3)+
    geom_segment(data = (data_rda_ab %>% filter(score %in% c('biplot', 'centroids')))[3:8,],
                 aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
                 arrow = arrow(length = unit(0.5, "cm"),
                               type = 'open'),
                 linewidth = 1.7,
                 color = "gray50") +
    geom_text(data = (data_rda_ab %>% filter(score %in% c('biplot', 'centroids')))[3:8,],
              aes(x = RDA1, y = RDA2, label = label),
              color = "black", vjust = -1) +
    scale_color_manual(values = colors_3d_2)+
    #geom_pointrange(data = mod_r_i_single_lme_N_type_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    #ggplot()+
    labs(title = "Presence",
         x = "RDA1",
         y = "RDA2") +
    scale_x_continuous(limits = c(-1.2, 1))+
    scale_y_continuous(limits = c(-1.2, 1))+
    theme_test()
)

plot(rda_ab, disp='wa')
plot_rda_ab = autoplot(rda_ab,
                       arrows = F,
                       geom = 'point') + 
  scale_x_continuous(limits = c(-2.3, 1.5))+
  ggtitle('Abundance')+
  theme_test()



#### mat(species_r) ~ mat(N_type + N_amount + pH + P) ####
spe_r = apply(as.matrix(all_pre_r_c[,10:ncol(all_pre_r_c)]),
              2,
              function(x){y = as.numeric(x)
              y[which(is.na(x))] = 0.001
              return(y)})

all_pre_r_c$N_amount = as.numeric(all_pre_r_c$N_amount)
all_pre_r_c$P = as.numeric(all_pre_r_c$P)
all_pre_r_c$ph = as.numeric(all_pre_r_c$ph)
all_pre_r_c$N_type = as.factor(all_pre_r_c$N_type)

rda_r = rda(spe_r ~ N_type + N_amount + P + ph,
            scale = T,
            data=all_pre_r_c)

data_rda_r = fortify(rda_r)
data_rda_r$fg = 0
data_rda_r[data_rda_r$label %in% Grass,]$fg = 'Grass'
data_rda_r[data_rda_r$label %in% Forb,]$fg = 'Forb'
data_rda_r[data_rda_r$label %in% Legume,]$fg = 'Legume'
data_rda_r[data_rda_r$score == 'sites',]$label = all_pre_r_c$plot

plot(rda_r, disp='wa')
(plot_rda_r = ggplot()+
    geom_point(data = (data_rda_r %>% filter(score == 'species')),
               mapping = aes(x = RDA1, y = RDA2, color = fg),
               shape = 21, size = 5, stroke = 1,
               alpha = 0.8)+
    #geom_text(data = (data_rda_r %>% filter(score == 'sites')),
    #  aes(x = RDA1, y = RDA2, label = label),
    #  vjust = -1, size = 3)+
    #geom_text(data = (data_rda_r %>% filter(score == 'species')),
    # aes(x = RDA1, y = RDA2, color = fg, label = label),
    # vjust = -1, size = 3)+
    geom_segment(data = (data_rda_r %>% filter(score %in% c('biplot', 'centroids')))[3:8,],
                 aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
                 arrow = arrow(length = unit(0.5, "cm"),
                               type = 'open'),
                 linewidth = 1.7,
                 color = "gray50") +
    geom_text(data = (data_rda_r %>% filter(score %in% c('biplot', 'centroids')))[3:8,],
              aes(x = RDA1, y = RDA2, label = label),
              color = "black", vjust = -1) +
    scale_color_manual(values = colors_3d_2)+
    #geom_pointrange(data = mod_r_i_single_lme_N_type_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    #ggplot()+
    labs(title = "r",
         x = "RDA1",
         y = "RDA2") +
    scale_x_continuous(limits = c(-1.2, 1.3))+
    scale_y_continuous(limits = c(-1.2, 1.3))+
    theme_test())


#### mat(species_nd) ~ mat(N_type + N_amount + pH + P) ####
spe_nd_focal = apply(as.matrix(all_pre_nd_focal_c[,10:ncol(all_pre_nd_focal_c)]),
              2,
              function(x){y = as.numeric(x)
              y[which(is.na(x))] = 0.001
              return(y)})

all_pre_nd_focal_c$N_amount = as.numeric(all_pre_nd_focal_c$N_amount)
all_pre_nd_focal_c$P = as.numeric(all_pre_nd_focal_c$P)
all_pre_nd_focal_c$ph = as.numeric(all_pre_nd_focal_c$ph)
all_pre_nd_focal_c$N_type = as.factor(all_pre_nd_focal_c$N_type)

rda_nd_focal = rda(spe_nd_focal ~ N_type + N_amount + P + ph,
            scale = T,
            data=all_pre_nd_focal_c)

data_rda_nd_focal = fortify(rda_nd_focal)
data_rda_nd_focal$fg = 0
data_rda_nd_focal[data_rda_nd_focal$label %in% Grass,]$fg = 'Grass'
data_rda_nd_focal[data_rda_nd_focal$label %in% Forb,]$fg = 'Forb'
data_rda_nd_focal[data_rda_nd_focal$label %in% Legume,]$fg = 'Legume'
data_rda_nd_focal[data_rda_nd_focal$score == 'sites',]$label = all_pre_absfd_focal_c$plot

plot(rda_nd_focal, disp='wa')
(plot_rda_nd_focal = ggplot()+
    geom_point(data = (data_rda_nd_focal %>% filter(score == 'species')),
               mapping = aes(x = RDA1, y = RDA2, color = fg),
               shape = 21, size = 5, stroke = 1,
               alpha = 0.8)+
    #geom_text(data = (data_rda_nd_focal %>% filter(score == 'sites')),
    #  aes(x = RDA1, y = RDA2, label = label),
    #  vjust = -1, size = 3)+
    #geom_text(data = (data_rda_nd_focal %>% filter(score == 'species')),
    # aes(x = RDA1, y = RDA2, color = fg, label = label),
    # vjust = -1, size = 3)+
    geom_segment(data = (data_rda_nd_focal %>% filter(score %in% c('biplot', 'centroids')))[3:8,],
                 aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
                 arrow = arrow(length = unit(0.5, "cm"),
                               type = 'open'),
                 linewidth = 1.7,
                 color = "gray50") +
    geom_text(data = (data_rda_nd_focal %>% filter(score %in% c('biplot', 'centroids')))[3:8,],
              aes(x = RDA1, y = RDA2, label = label),
              color = "black", vjust = -1) +
    scale_color_manual(values = colors_3d_2)+
    #geom_pointrange(data = mod_r_i_single_lme_N_type_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    #ggplot()+
    labs(title = "ND",
         x = "RDA1",
         y = "RDA2") +
    scale_x_continuous(limits = c(-1.2, 1.3))+
    scale_y_continuous(limits = c(-1.2, 1.3))+
    theme_test())


#### mat(species_absfd) ~ mat(N_type + N_amount + pH + P) ####
spe_absfd_focal = apply(as.matrix(all_pre_absfd_focal_c[,10:ncol(all_pre_absfd_focal_c)]),
              2,
              function(x){y = as.numeric(x)
              y[which(is.na(x))] = 0.001
              return(y)})

all_pre_absfd_focal_c$N_amount = as.numeric(all_pre_absfd_focal_c$N_amount)
all_pre_absfd_focal_c$P = as.numeric(all_pre_absfd_focal_c$P)
all_pre_absfd_focal_c$ph = as.numeric(all_pre_absfd_focal_c$ph)
all_pre_absfd_focal_c$N_type = as.factor(all_pre_absfd_focal_c$N_type)

rda_absfd_focal = rda(spe_absfd_focal ~ N_type + N_amount + P + ph,
            scale = T,
            data=all_pre_absfd_focal_c)

data_rda_absfd_focal = fortify(rda_absfd_focal)
data_rda_absfd_focal$fg = 0
data_rda_absfd_focal[data_rda_absfd_focal$label %in% Grass,]$fg = 'Grass'
data_rda_absfd_focal[data_rda_absfd_focal$label %in% Forb,]$fg = 'Forb'
data_rda_absfd_focal[data_rda_absfd_focal$label %in% Legume,]$fg = 'Legume'
data_rda_absfd_focal[data_rda_absfd_focal$score == 'sites',]$label = all_pre_absfd_focal_c$plot

plot(rda_absfd_focal, disp='wa')
(plot_rda_absfd_focal = ggplot()+
    geom_point(data = (data_rda_absfd_focal %>% filter(score == 'species')),
               mapping = aes(x = RDA1, y = RDA2, color = fg),
               shape = 21, size = 5, stroke = 1,
               alpha = 0.8)+
    #geom_text(data = (data_rda_absfd_focal %>% filter(score == 'sites')),
    #  aes(x = RDA1, y = RDA2, label = label),
    #  vjust = -1, size = 3)+
    #geom_text(data = (data_rda_absfd_focal %>% filter(score == 'species')),
    # aes(x = RDA1, y = RDA2, color = fg, label = label),
    # vjust = -1, size = 3)+
    geom_segment(data = (data_rda_absfd_focal %>% filter(score %in% c('biplot', 'centroids')))[3:8,],
                 aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
                 arrow = arrow(length = unit(0.5, "cm"),
                               type = 'open'),
                 linewidth = 1.7,
                 color = "gray50") +
    geom_text(data = (data_rda_absfd_focal %>% filter(score %in% c('biplot', 'centroids')))[3:8,],
              aes(x = RDA1, y = RDA2, label = label),
              color = "black", vjust = 1) +
    scale_color_manual(values = colors_3d_2)+
    #geom_pointrange(data = mod_r_i_single_lme_N_type_pre, mapping = aes(x = x, y = predicted,ymin = conf.low,ymax = conf.high),fatten = 50,linewidth = 10, color = 'red')+
    #ggplot()+
    labs(title = "abs(FD)",
         x = "RDA1",
         y = "RDA2") +
    scale_x_continuous(limits = c(-1.2, 1.3))+
    scale_y_continuous(limits = c(-1.2, 1.3))+
    theme_test())


#### mat(RA) ~ mat(r) + mat(ND) + mat(abs(FD)) ####
spe_ra
spe_r
spe_nd_focal
spe_absfd_focal

X_plot = data.frame(
  spe_r = rowMeans(spe_r),
  spe_nd_focal = rowMeans(spe_nd_focal),
  spe_absfd_focal = rowMeans(spe_absfd_focal)
) # convert to plot level

#### mantel test was used to 
rda_ra_r_nd_absfd = rda(spe_ra ~ spe_r + spe_nd_focal + spe_absfd_focal,
                      scale = T,
                      data = X_plot)
summary(rda_ra_r_nd_absfd)

cca_ra_r = cancor(spe_ra, spe_r)
summary(cca_ra_r)
plot(cca_ra_r)
autoplot(cca_ra_r)

#### merge plots ####
Fig_6 = ggarrange(plot_rda_ra,
                  plot_rda_ab,
                  plot_rda_r,
                  plot_rda_nd_focal,
                  plot_rda_absfd_focal,
                  labels = c('a)', 'b)', 'c)', 'd)', 'e)'),
                  legend = 'bottom',
                  common.legend = T)

ggsave('results analysing prior/Main_plot_202410/Fig_6_ricker_log.svg',
       plot = Fig_6, 
       width = 30, height = 20, dpi = 600, units = 'cm',
       limitsize = F)



#### Try SEM to demonstrate how soil envir. changes ####
#### affect r/ND/FD and then affect the species presence/absence #### 
### import packages
library("stringr") 
library('piecewiseSEM')

## import data
load("results analysing prior/SEM/sp_all_logres_pre.rdata")
load("results analysing prior/SEM/sp_all_01.rdata")

#inter_all_merge = subset(inter_all_merge, transient %in% c(NA, 0))
sp_all_01$fN_type = ordered(sp_all_01$N_type, 
                            levels =c('Control', 'NO3', 'NH4'))
sp_all_01$fN_type = as.numeric(sp_all_01$fN_type)
sp_all_01$fP = as.numeric(sp_all_01$P)
sp_all_01$fN_amount = ordered(sp_all_01$N_amount, 
                              levels =c('0', '48', '96', '148'))
sp_all_01$fN_amount = as.numeric(sp_all_01$fN_amount)
str(sp_all_01)

###### model #######
model_01_1 = psem(glmer(survivor ~ r + nd + fd + dim +
                          N_type+fN_amount+fP+ph + (1|species),
                        family = binomial(link = 'logit'),
                        sp_all_01,
                        control=glmerControl(optimizer="bobyqa",
                                             optCtrl=list(maxfun=2e5))),
                  lmer(r ~ dim + N_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  lmer(fd ~ dim + N_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  lmer(nd ~ dim + N_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  nd %~~% r,
                  fd %~~% r,
                  fd %~~% nd)

summary(model_01_1) ### cannot pass the statistical robust test and the effects of N and pH on survival
### always overwhelm r, nd and fd
fisherC(model_01_1)
AIC(model_01_1)
plot(model_01_1, show = "unstd")

model_01_2 = psem(glmer(survivor ~ r + nd + fd + (1|species),
                        family = binomial(link = 'logit'),
                        sp_all_01,
                        control=glmerControl(optimizer="bobyqa",
                                             optCtrl=list(maxfun=2e5))),
                  lmer(r ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  lmer(fd ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  lmer(nd ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  r %~~% nd,
                  nd %~~% fd,
                  r %~~% fd,
                  survivor %~~% dim,
                  survivor %~~% fN_type,
                  survivor %~~% fN_amount,
                  survivor %~~% fP,
                  survivor %~~% ph)

summary(model_01_2, .progressBar = F) ### cannot pass the statistical robust test and the effects of N and pH on survival
## always overwhelm r, nd and fd
fisherC(model_01_2)
AIC(model_01_2)

####### RA #########
sp_all_logres_pre$fN_type = factor(sp_all_logres_pre$N_type, 
                                   levels =c('Control', 'NO3', 'NH4'))
sp_all_logres_pre$fN_type = as.numeric(sp_all_logres_pre$fN_type)
sp_all_logres_pre$fP = as.numeric(sp_all_logres_pre$P)
sp_all_logres_pre$fN_amount = ordered(sp_all_logres_pre$N_amount, 
                                      levels =c('0', '48', '96', '148'))
sp_all_logres_pre$fN_amount = as.numeric(sp_all_logres_pre$fN_amount)
str(sp_all_logres_pre)

model_ra_1 = psem(lmer(ra ~ r + nd + fd + dim +
                         fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_logres_pre),
                  lmer(r ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_logres_pre),
                  lmer(fd ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_logres_pre),
                  lmer(nd ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_logres_pre),
                  nd %~~% r,
                  fd %~~% r,
                  fd %~~% nd
)
summary(model_ra_1, .progressBar = F) ### cannot pass the statistical robust test
### and the effects of N and pH on survival
fisherC(model_ra_1)
AIC(model_ra_1)
dSep(model_ra_1, conserve = T)

model_ra_2 = psem(lmer(ra ~ r + nd + fd + (1|species),
                       sp_all_logres_pre),
                  lmer(r ~ dim + fN_type + fP + ph + (1|species),
                       sp_all_logres_pre),
                  lmer(fd ~ dim + fN_type + fP + ph + (1|species),
                       sp_all_logres_pre),
                  lmer(nd ~ dim + fN_type + fP + ph + (1|species),
                       sp_all_logres_pre),
                  nd %~~% r,
                  fd %~~% r,
                  fd %~~% nd)

summary(model_ra_2, .progressBar = F) ### cannot pass the statistical robust
# test and the effects of N and pH on survival
fisherC(model_ra_2)
AIC(model_ra_2)
dSep(model_ra_2, conserve = T)
## always overwhelm r, nd and fd


plot(model_ra_2, show = "unstd", node_attrs = list(
  shape = "rectangle", color = "black",
  fillcolor = "orange"))

