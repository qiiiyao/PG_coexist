#### Clear work space
rm(list = ls())

#### load packages
library(dplyr)
library(ggpubr)
library(sjPlot)
library(sjmisc)
library(ggplot2)
library(ggsignif)
library(ggeffects)
library(stringr)
library(glmm.hp)
library(tidyr)
library(lme4)

#### Get the background data
source("data preparation/data preparation for abcd_sp_rare_fg.R")
setwd("D:/R projects/Park Grass")
source("data preparation/data preparation for longul_sp_rare_fg.R")
setwd("D:/R projects/Park Grass")

load("results analysing prior/数据分析_20221218/all_pre_fd_focal_c.rdata")
load("results analysing prior/数据分析_20221218/all_pre_nd_focal_c.rdata")
load("results analysing prior/数据分析_20221218/all_pre_r_c.rdata")
load('results analysing prior/数据分析_20221218/all_pre_a_sens_ratio_focal_c.rdata')
load('results analysing prior/数据分析_20221218/all_pre_r_ratio_focal_c.rdata')

##### Data collation #####
all_longul = c(all_longl_sp, all_longu_sp)
plot_all = unlist(lapply(all_longul, function(x){
  if ('fakeplot_l' %in% colnames(x)) { plot = unique(x$fakeplot_l)
} else {
  plot = unique(x$fakeplot_u)
}
}))
names(all_longul) = plot_all

all_ra_longul = lapply(all_longul, function(x){
  if ('fakeplot_l' %in% colnames(x)){
    y = cbind(x[,1:5], x[,6:ncol(x)]/rowSums(x[,6:ncol(x)]))
  } else {
    y = cbind(x[,1:4], x[,5:ncol(x)]/rowSums(x[,5:ncol(x)]))
  }                            
  
})

years = sort(unique(unlist(sapply(all_longul, function(x){sort(x$year)}))))
all0_longul_sp = c(all0_longl_sp, all0_longu_sp)

all0_ra_longul_sp = lapply(all0_longul_sp, function(x){
  if ('fakeplot_l' %in% colnames(x)){
    y = cbind(x[,1:5], x[,6:ncol(x)]/rowSums(x[,6:ncol(x)]))
  } else {
    y = cbind(x[,1:4], x[,5:ncol(x)]/rowSums(x[,5:ncol(x)]))
  }                            

})

plot_all_1 = unlist(lapply(all0_ra_longul_sp, function(x){
  if ('fakeplot_l' %in% colnames(x)) { plot = unique(x$fakeplot_l)
  } else {
    plot = unique(x$fakeplot_u)
  }
}))
names(all0_ra_longul_sp) = plot_all_1

all_pre_nd_focal_c = all_pre_nd_focal_c %>% pivot_longer(colnames(all_pre_nd_focal_c)[10:ncol(all_pre_nd_focal_c)],
                                                         names_to = "species",
                                                         values_to = "nd")
all_pre_fd_focal_c = all_pre_fd_focal_c %>% pivot_longer(colnames(all_pre_fd_focal_c)[10:ncol(all_pre_fd_focal_c)],
                                                         names_to = "species",
                                                         values_to = "fd")
all_pre_r_c = all_pre_r_c %>% pivot_longer(colnames(all_pre_r_c)[10:ncol(all_pre_r_c)],
                                                         names_to = "species",
                                                         values_to = "r")
all_pre_a_sens_ratio_focal_c = all_pre_a_sens_ratio_focal_c %>% pivot_longer(colnames(all_pre_a_sens_ratio_focal_c)[10:ncol(all_pre_a_sens_ratio_focal_c)],
                                           names_to = "species",
                                           values_to = "a_sens_ratio")
all_pre_r_ratio_focal_c = all_pre_r_ratio_focal_c %>% pivot_longer(colnames(all_pre_r_ratio_focal_c)[10:ncol(all_pre_r_ratio_focal_c)],
                                           names_to = "species",
                                           values_to = "r_ratio")
all_pre_dat = cbind(all_pre_r_c, nd = all_pre_nd_focal_c$nd,
                    fd = all_pre_fd_focal_c$fd,
                    r_ratio = all_pre_r_ratio_focal_c$r_ratio,
                    a_sens_ratio = all_pre_a_sens_ratio_focal_c$a_sens_ratio)
all_pre_dat$plo_sp = paste(all_pre_dat$plot, all_pre_dat$species, sep = '_')

time_dynamics = data.frame()
for (i in 1:length(years)) {
  #i = 39
  y = years[i]
  
  new_all_ra_longul = lapply(all_ra_longul, function(x){z = x[x$year == y,]
  if (nrow(z) != 0) {
    if ('fakeplot_l' %in% colnames(x)) {
      z = cbind(z[1, 1:5], t(colMeans(z[, 6:ncol(z)])))
    } else {
      z = cbind(z[1, 1:4], t(colMeans(z[, 5:ncol(z)])))
    }
    return(z)
  } else {return(NULL)}
  })
  new_all_ra_longul = new_all_ra_longul[!sapply(new_all_ra_longul, is.null)]
  
  new_all0_ra_longul = lapply(all0_ra_longul_sp, function(x){z = x[x$year == y,]
  if (nrow(z) != 0) {
    if ('fakeplot_l' %in% colnames(x)) {
      z = cbind(z[1, 1:5], t(colMeans(z[, 6:ncol(z)])))
    } else {
      z = cbind(z[1, 1:4], t(colMeans(z[, 5:ncol(z)])))
    }
    return(z)
    return(z)
  } else {return(NULL)}
  })
  new_all0_ra_longul = new_all0_ra_longul[!sapply(new_all0_ra_longul, is.null)]
  
  
  sp_all = sort(unique(unlist(lapply(new_all_ra_longul, function(x){
    if ('fakeplot_l' %in% colnames(x)) { species = colnames(x)[6:ncol(x)]
    } else {
      species = colnames(x)[5:ncol(x)]
    }
  }))))
  
  plot_all = sort(unique(unlist(lapply(new_all_ra_longul, function(x){
  if ('fakeplot_l' %in% colnames(x)) { plot = unique(x$fakeplot_l)
  } else {
    plot = unique(x$fakeplot_u)
  }
  }))))
  
  rare_position = grep('.+\\.rare', sp_all)
  if (length(rare_position) != 0) {
    sp_all = sp_all[-grep('.+\\.rare', sp_all)] ## delete rare species
  }
  
  new_dat = data.frame(plot = rep(plot_all, each = length(sp_all)),
                       species = rep(sp_all, length(plot_all)))
  if ('18_2' %in% unique(new_dat$plot)) {
    new_dat[new_dat$plot == '18_2',]$plot = '18_2_ul'
  }

  new_dat$plo_sp = paste(new_dat$plot, new_dat$species, sep = '_')
  
  sp_all_ra_2 = data.frame()
  for (i in 1:length(plot_all)) {
    #i = 19
    plo = plot_all[i]
    
    plo_1 = new_all_ra_longul[[which(names(new_all_ra_longul) == plo)]]
    plo0_1 = new_all0_ra_longul[[which(names(new_all0_ra_longul) == plo)]]
    
    if (plo == '18_2') {
      plo = '18_2_ul'
    }
    
    if ('fakeplot_l' %in% colnames(plo_1)) {
      sp_ra = as.data.frame(cbind(plo_sp = paste(plo,rownames(t(plo_1[,6:ncol(plo_1)])),
                                                 sep = '_'),
                                   t(plo_1[,6:ncol(plo_1)])))
      colnames(sp_ra)[2] = 'ra'
    } else {sp_ra = as.data.frame(cbind(plo_sp = paste(plo,rownames(t(plo_1[,5:ncol(plo_1)])),
                                                       sep = '_'),
                                         t(plo_1[,5:ncol(plo_1)])))
    colnames(sp_ra)[2] = 'ra' }
    
    
    if ('fakeplot_l' %in% colnames(plo0_1)) {
      sp0_ra = as.data.frame(cbind(plo_sp = paste(plo,rownames(t(plo0_1[,6:ncol(plo0_1)])),
                                                  sep = '_'),
                     t(plo0_1[,6:ncol(plo0_1)])))
      colnames(sp0_ra)[2] = 'ra'
      
    } else {sp0_ra = as.data.frame(cbind(plo_sp = paste(plo,rownames(t(plo0_1[,5:ncol(plo0_1)])),
                                                        sep = '_'),
                                         t(plo0_1[,5:ncol(plo0_1)])))
    colnames(sp0_ra)[2] = 'ra' }
    sr_real_1 = length(sp0_ra$ra[sp0_ra$ra!=0])
    sp_all_ra = rbind(sp_ra, sp0_ra)
    sp_all_ra_1 = sp_all_ra[!duplicated(sp_all_ra[c('plo_sp')]), ]
    sp_all_ra_1$sr_real = sr_real_1
    sp_all_ra_2 = rbind(sp_all_ra_2, sp_all_ra_1)  
    }
    
  new_dat = new_dat %>% left_join(all_pre_dat,
                                  by = 'plo_sp')
  new_dat = new_dat %>% left_join(sp_all_ra_2,
                                  by = 'plo_sp')
  new_dat$year = y
  time_dynamics = rbind(new_dat, time_dynamics)
}

unique(all_pre_dat$plot)
time_dynamics_1 = time_dynamics[!is.na(time_dynamics$fd),]
time_dynamics_1[is.na(time_dynamics_1$ra),]$ra = 0

sr_real_all = time_dynamics_1 %>% group_by(plot.y, year) %>%
                                  summarise_at(vars('sr_real'),
                                                mean, na.rm = T)
time_dynamics_2 = time_dynamics_1 %>% left_join(sr_real_all,
                                                by = c('plot.y', 'year')
                                                )
time_dynamics_3 = time_dynamics_2[,-which(colnames(time_dynamics_2) %in% c('plot.x', 'species.x', 'sr_real.x'))]
colnames(time_dynamics_3)[which(colnames(time_dynamics_3) %in% c('plot.y', 'species.y', 'sr_real.y'))] = c('plot', 'species', 'sr_real')

time_dynamics_3$survival = NA
time_dynamics_3[time_dynamics_3$ra > 0,]$survival = 1
time_dynamics_3[time_dynamics_3$ra == 0,]$survival = 0
str(time_dynamics_3)

time_dynamics_3$P = as.factor(time_dynamics_3$P)
time_dynamics_3$r = as.numeric(time_dynamics_3$r)
time_dynamics_3$nd = as.numeric(time_dynamics_3$nd)
time_dynamics_3$fd = as.numeric(time_dynamics_3$fd)
time_dynamics_3$r_ratio = as.numeric(time_dynamics_3$r_ratio)
time_dynamics_3$a_sens_ratio = as.numeric(time_dynamics_3$a_sens_ratio)
time_dynamics_3$ra = as.numeric(time_dynamics_3$ra)

save(time_dynamics_3,
     file = 'results analysing prior/数据分析_20221218/time_dynamics_3.rdata')


##### Analyzing #####
stat_dat_ra = data.frame()
stat_dat_01 = data.frame()

for (i in 1:length(years)) {
 # i = 2
  y = years[i]
  dynamics_y = time_dynamics_3 %>% filter(year == y)
  
  sp = unique(dynamics_y$species)
  ### ra ###
  sp_all_logres_pre_y = data.frame()
  for (j in 1:length(sp)) {
    #j = 1
    sp_name = sp[j]
    sp_trans = dynamics_y %>% filter(species == sp_name)
    #str(dynamics_y)
    dim_min = min(sp_trans$dim)
    
    sp_trans_base = sp_trans %>% filter(dim == dim_min) %>% filter(ph == max(ph))
    sp_trans_treat = sp_trans %>% filter(!(plot %in% sp_trans_base$plot))
    
    if (nrow(sp_trans_treat) > 1 & nrow(sp_trans_base) > 0) {
      sp_trans_base_1 = apply(sp_trans_base[,12:17],
                              2, function(x) {as.numeric(x)})
      if (nrow(sp_trans_base) > 1) {
        sp_trans_base_m = colMeans(sp_trans_base_1)} else {
          sp_trans_base_m = sp_trans_base_1
        }
      sp_trans_treat_1 = apply(sp_trans_treat[,12:17],
                               2, function(x) {as.numeric(x)})
      sp_trans_treat_2 = cbind(sp_trans_treat[,1:11], as.data.frame(
        t(apply(sp_trans_treat_1,
                1, function(x){((x-sp_trans_base_m))})))) ### relative change rates
      sp_all_logres_pre_y = rbind(sp_trans_treat_2, sp_all_logres_pre_y) } else {
        print(sp_name)
      } 
  }
  
  if (nrow(sp_all_logres_pre_y) != 0) {
  
  sp_all_logres_pre_y = sp_all_logres_pre_y %>% filter(!is.na(a_sens_ratio))
  sp_all_logres_pre_y$family = NA
  sp_all_logres_pre_y$fg = NA
  #sp_all_logres_pre_y[sp_all_logres_pre_y$species %in% Grass,]$fg = 'Grass'
  #sp_all_logres_pre_y[sp_all_logres_pre_y$species %in% Legume,]$fg = 'Legume'
  #sp_all_logres_pre_y[sp_all_logres_pre_y$species %in% Forb,]$fg = 'Forb'
  
  #### Modelling ####
  #mod_logres_y = lm(ra ~ r + nd + fd, data = sp_all_logres_pre_y)
  #summary(mod_logres_y)
  #mod_logres_ml = lmer(ra ~ r+nd+fd+(1|species), data = sp_all_logres_pre_y, 
   #                    REML = F)
  #anova(mod_logres_ml, mod_logres)
  mod_logres_reml_y = lmer(ra ~ r+nd+fd+(1|species),
                           data = sp_all_logres_pre_y, 
                         REML = T)
  results = summary(mod_logres_reml_y)
  coefficients = results$coefficients
  R2_part = glmm.hp(mod_logres_reml_y)
  R2_all = r.squaredGLMM(mod_logres_reml_y)
  stat_dat_ra_1 = data.frame(year = y, t(coefficients[2:4,1]),
                        t(coefficients[2:4,5]), 
                        t(R2_part$hierarchical.partitioning[,1]),
                        R2_part$r.squaredGLMM)
  stat_dat_ra = rbind(stat_dat_ra_1, stat_dat_ra)
  
  } else {
    print(y)
  }
  
  #### Survival ####
  ### Modelling ###
  if (length(unique(dynamics_y$survival)) > 1) {
  mod_01_reml_y = glmer(survival ~ r+nd+fd+(1|species),
                           data = dynamics_y,
                           family = binomial(link = 'logit'))
  
  results = summary(mod_01_reml_y)
  coefficients = results$coefficients
  R2_part = glmm.hp(mod_01_reml_y)
  stat_dat_01_1 = data.frame(year = y, t(coefficients[2:4,1]),
                             t(coefficients[2:4,4]), 
                             t(R2_part$theoretical[,1]),
                             R2_part$r.squaredGLMM[1,1])
  stat_dat_01 = rbind(stat_dat_01_1, stat_dat_01)
  
  } else {
    print(y)
  }
}

plot(stat_dat_ra$year, stat_dat_ra$R2m)
plot(stat_dat_ra$year, stat_dat_ra$r.2)
plot(stat_dat_ra$year, stat_dat_ra$nd.2)
plot(stat_dat_ra$year, stat_dat_ra$fd.2)
dd = lm(R2m~year, stat_dat_ra)
summary(dd)

plot(stat_dat_01$year, stat_dat_01$R2_part.r.squaredGLMM.1..1.)
dd2 = lm(R2_part.r.squaredGLMM.1..1.~year, stat_dat_01)
summary(dd2)






######### Time dynamics just for fitted species ##########
time_dynamics_fit = data.frame()
for (i in 1:length(years)) {
  #i = 39
  y = years[i]
  
  new_all_ra_longul = lapply(all_ra_longul, function(x){z = x[x$year == y,]
  if (nrow(z) != 0) {
    if ('fakeplot_l' %in% colnames(x)) {
      z = cbind(z[1, 1:5], t(colMeans(z[, 6:ncol(z)])))
    } else {
      z = cbind(z[1, 1:4], t(colMeans(z[, 5:ncol(z)])))
    }
    return(z)
  } else {return(NULL)}
  })
  new_all_ra_longul = new_all_ra_longul[!sapply(new_all_ra_longul, is.null)]
  
  new_all0_ra_longul = lapply(all0_ra_longul_sp, function(x){z = x[x$year == y,]
  if (nrow(z) != 0) {
    if ('fakeplot_l' %in% colnames(x)) {
      z = cbind(z[1, 1:5], t(colMeans(z[, 6:ncol(z)])))
    } else {
      z = cbind(z[1, 1:4], t(colMeans(z[, 5:ncol(z)])))
    }
    return(z)
    return(z)
  } else {return(NULL)}
  })
  new_all0_ra_longul = new_all0_ra_longul[!sapply(new_all0_ra_longul, is.null)]
  
  sp_all = sort(unique(unlist(lapply(new_all_ra_longul, function(x){
    if ('fakeplot_l' %in% colnames(x)) { species = colnames(x)[6:ncol(x)]
    } else {
      species = colnames(x)[5:ncol(x)]
    }
  }))))
  
  plot_all = sort(unique(unlist(lapply(new_all_ra_longul, function(x){
    if ('fakeplot_l' %in% colnames(x)) { plot = unique(x$fakeplot_l)
    } else {
      plot = unique(x$fakeplot_u)
    }
  }))))
  
 
  new_dat = data.frame(plot = rep(plot_all, each = length(sp_all)),
                       species = rep(sp_all, length(plot_all)))
  if ('18_2' %in% unique(new_dat$plot)) {
    new_dat[new_dat$plot == '18_2',]$plot = '18_2_ul'
  }
  
  new_dat$plo_sp = paste(new_dat$plot, new_dat$species, sep = '_')
  
  sp_all_ra_2 = data.frame()
  for (i in 1:length(plot_all)) {
    #i = 19
    plo = plot_all[i]
    
    plo_1 = new_all_ra_longul[[which(names(new_all_ra_longul) == plo)]]
    plo0_1 = new_all0_ra_longul[[which(names(new_all0_ra_longul) == plo)]]
    
    if (plo == '18_2') {
      plo = '18_2_ul'
    }
    
    if ('fakeplot_l' %in% colnames(plo_1)) {
      sp_ra = as.data.frame(cbind(plo_sp = paste(plo,rownames(t(plo_1[,6:ncol(plo_1)])),
                                                 sep = '_'),
                                  t(plo_1[,6:ncol(plo_1)])))
      colnames(sp_ra)[2] = 'ra'
    } else {sp_ra = as.data.frame(cbind(plo_sp = paste(plo,rownames(t(plo_1[,5:ncol(plo_1)])),
                                                       sep = '_'),
                                        t(plo_1[,5:ncol(plo_1)])))
    colnames(sp_ra)[2] = 'ra' }
    
    if ('fakeplot_l' %in% colnames(plo0_1)) {
      sp0_ra = as.data.frame(cbind(plo_sp = paste(plo,rownames(t(plo0_1[,6:ncol(plo0_1)])),
                                                  sep = '_'),
                                   t(plo0_1[,6:ncol(plo0_1)])))
      colnames(sp0_ra)[2] = 'ra'
      
    } else {sp0_ra = as.data.frame(cbind(plo_sp = paste(plo,rownames(t(plo0_1[,5:ncol(plo0_1)])),
                                                        sep = '_'),
                                         t(plo0_1[,5:ncol(plo0_1)])))
    colnames(sp0_ra)[2] = 'ra' }
  
    sr_real_1 = length(sp0_ra$ra[sp0_ra$ra!=0])
    sp_all_ra = sp_ra
    sp_all_ra$sr_real = sr_real_1
    sp_all_ra_2 = rbind(sp_all_ra_2, sp_all_ra)  
  }
  
  new_dat = new_dat %>% left_join(all_pre_dat,
                                  by = 'plo_sp')
  new_dat = new_dat %>% left_join(sp_all_ra_2,
                                  by = 'plo_sp')
  new_dat$year = y
  time_dynamics_fit = rbind(new_dat, time_dynamics_fit)
}

unique(all_pre_dat$plot)
time_dynamics_fit_1 = time_dynamics_fit[!is.na(time_dynamics_fit$fd),]
time_dynamics_fit_1[is.na(time_dynamics_fit_1$ra),]$ra = 0

sr_real_all = time_dynamics_fit_1 %>% group_by(plot.y, year) %>%
  summarise_at(vars('sr_real'),
               mean, na.rm = T)
time_dynamics_fit_2 = time_dynamics_fit_1 %>% left_join(sr_real_all,
                                                by = c('plot.y', 'year')
)
time_dynamics_fit_3 = time_dynamics_fit_2[,-which(colnames(time_dynamics_fit_2) %in% c('plot.x', 'species.x', 'sr_real.x'))]
colnames(time_dynamics_fit_3)[which(colnames(time_dynamics_fit_3) %in% c('plot.y', 'species.y', 'sr_real.y'))] = c('plot', 'species', 'sr_real')

time_dynamics_fit_3$survival = NA
time_dynamics_fit_3[time_dynamics_fit_3$ra > 0,]$survival = 1
time_dynamics_fit_3[time_dynamics_fit_3$ra == 0,]$survival = 0
str(time_dynamics_fit_3)

time_dynamics_fit_3$P = as.factor(time_dynamics_fit_3$P)
time_dynamics_fit_3$r = as.numeric(time_dynamics_fit_3$r)
time_dynamics_fit_3$nd = as.numeric(time_dynamics_fit_3$nd)
time_dynamics_fit_3$fd = as.numeric(time_dynamics_fit_3$fd)
time_dynamics_fit_3$r_ratio = as.numeric(time_dynamics_fit_3$r_ratio)
time_dynamics_fit_3$a_sens_ratio = as.numeric(time_dynamics_fit_3$a_sens_ratio)
time_dynamics_fit_3$ra = as.numeric(time_dynamics_fit_3$ra)

#save(time_dynamics_fit_3,
#     file = 'results analysing prior/数据分析_20221218/time_dynamics_fit_3.rdata')

##### Analyzing #####
stat_dat_fit_ra = data.frame()
stat_dat_fit_01 = data.frame()

for (i in 1:length(years)) {
  # i = 2
  y = years[i]
  dynamics_y = time_dynamics_fit_3 %>% filter(year == y)
  
  sp = unique(dynamics_y$species)
  ### ra ###
  sp_all_logres_pre_y = data.frame()
  for (j in 1:length(sp)) {
    #j = 1
    sp_name = sp[j]
    sp_trans = dynamics_y %>% filter(species == sp_name)
    #str(dynamics_y)
    dim_min = min(sp_trans$dim)
    
    sp_trans_base = sp_trans %>% filter(dim == dim_min) %>% filter(ph == max(ph))
    sp_trans_treat = sp_trans %>% filter(!(plot %in% sp_trans_base$plot))
    
    if (nrow(sp_trans_treat) > 1 & nrow(sp_trans_base) > 0) {
      sp_trans_base_1 = apply(sp_trans_base[,12:17],
                              2, function(x) {as.numeric(x)})
      if (nrow(sp_trans_base) > 1) {
        sp_trans_base_m = colMeans(sp_trans_base_1)} else {
          sp_trans_base_m = sp_trans_base_1
        }
      sp_trans_treat_1 = apply(sp_trans_treat[,12:17],
                               2, function(x) {as.numeric(x)})
      sp_trans_treat_2 = cbind(sp_trans_treat[,1:11], as.data.frame(
        t(apply(sp_trans_treat_1,
                1, function(x){((x-sp_trans_base_m))})))) ### relative change rates
      sp_all_logres_pre_y = rbind(sp_trans_treat_2, sp_all_logres_pre_y) } else {
        print(sp_name)
      } 
  }
  
  if (nrow(sp_all_logres_pre_y) != 0) {
    
    sp_all_logres_pre_y = sp_all_logres_pre_y %>% filter(!is.na(a_sens_ratio))
    sp_all_logres_pre_y$family = NA
    sp_all_logres_pre_y$fg = NA
    #sp_all_logres_pre_y[sp_all_logres_pre_y$species %in% Grass,]$fg = 'Grass'
    #sp_all_logres_pre_y[sp_all_logres_pre_y$species %in% Legume,]$fg = 'Legume'
    #sp_all_logres_pre_y[sp_all_logres_pre_y$species %in% Forb,]$fg = 'Forb'
    
    #### Modelling ####
    #mod_logres_y = lm(ra ~ r + nd + fd, data = sp_all_logres_pre_y)
    #summary(mod_logres_y)
    #mod_logres_ml = lmer(ra ~ r+nd+fd+(1|species), data = sp_all_logres_pre_y, 
    #                    REML = F)
    #anova(mod_logres_ml, mod_logres)
    mod_logres_reml_y = lmer(ra ~ r+nd+fd+(1|species),
                             data = sp_all_logres_pre_y, 
                             REML = T)
    results = summary(mod_logres_reml_y)
    coefficients = results$coefficients
    R2_part = glmm.hp(mod_logres_reml_y)
    R2_all = r.squaredGLMM(mod_logres_reml_y)
    stat_dat_fit_ra_1 = data.frame(year = y, t(coefficients[2:4,1]),
                               t(coefficients[2:4,5]), 
                               t(R2_part$hierarchical.partitioning[,1]),
                               R2_part$r.squaredGLMM)
    stat_dat_fit_ra = rbind(stat_dat_fit_ra_1, stat_dat_fit_ra)
    
  } else {
    print(y)
  }
  
  #### Survival ####
  ### Modelling ###
  if (length(unique(dynamics_y$survival)) > 1) {
    mod_01_reml_y = glmer(survival ~ r+nd+fd+(1|species),
                          data = dynamics_y,
                          family = binomial(link = 'logit'))
    
    results = summary(mod_01_reml_y)
    coefficients = results$coefficients
    R2_part = glmm.hp(mod_01_reml_y)
    stat_dat_fit_01_1 = data.frame(year = y, t(coefficients[2:4,1]),
                               t(coefficients[2:4,4]), 
                               t(R2_part$theoretical[,1]),
                               R2_part$r.squaredGLMM[1,1])
    stat_dat_fit_01 = rbind(stat_dat_fit_01_1, stat_dat_fit_01)
    
  } else {
    print(y)
  }
}

par(mfrow = c(2, 2))
plot(stat_dat_fit_ra$year, stat_dat_fit_ra$R2m, xlab = 'year',
     ylab = 'RA_R2M')
plot(stat_dat_fit_ra$year, stat_dat_fit_ra$r.2, xlab = 'year',
     ylab = 'r2_RA_R2M')
plot(stat_dat_fit_ra$year, stat_dat_fit_ra$nd.2, xlab = 'year',
     ylab = 'nd_RA_R2M')
plot(stat_dat_fit_ra$year, stat_dat_fit_ra$fd.2, xlab = 'year',
     ylab = 'fd_RA_R2M')
dd = lm(R2m~year, stat_dat_fit_ra)
summary(dd)

par(mfrow = c(2, 2))
plot(stat_dat_fit_01$year, stat_dat_fit_01$R2_part.r.squaredGLMM.1..1.,
     xlab = 'year', ylab = 'Survival_R2M')
plot(stat_dat_fit_01$year, stat_dat_fit_01$r.2, xlab = 'year',
     ylab = 'r_Survival_R2M')
plot(stat_dat_fit_01$year, stat_dat_fit_01$nd.2, xlab = 'year',
     ylab = 'nd_Survival_R2M')
plot(stat_dat_fit_01$year, stat_dat_fit_01$fd.2, xlab = 'year',
     ylab = 'fd_Survival_R2M')
length(unique(stat_dat_fit_01$year))
dd2 = lm(R2_part.r.squaredGLMM.1..1.~year, stat_dat_fit_01)
summary(dd2)

