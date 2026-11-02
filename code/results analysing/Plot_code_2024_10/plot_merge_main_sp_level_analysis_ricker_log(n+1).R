#### Clear work space
rm(list = ls())

#### load packages
library(dplyr)
library(ggpubr)
#library(sjPlot)
#library(sjmisc)
library(ggplot2)
library(ggsignif)
library(ggeffects)
library(stringr)
library(lme4)
library(lmerTest)
library(MuMIn)

#### Get the background data
source("D:/R projects/Park Grass/data preparation/data preparation for abcd_sp_rare_fg.R")
source("D:/R projects/Park Grass/data preparation/data preparation for longul_sp_rare_fg.R")

#### load data
setwd("D:/R projects/Park Grass")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_l.rdata")

## Analyzing the data derived from best model: ricker_log(n)
inter_all_merge_sp_clear = inter_all_merge_sp_clear_l$ricker_log
inter_all_merge_justclear = inter_all_merge_justclear_l$ricker_log

rm(inter_all_merge_justclear_l)
rm(inter_all_merge_sp_clear_l)

# Excluding FYM treatment
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% filter(!is.na(dim))


inter_all_merge_sp_clear$plot_sp_pair = paste(inter_all_merge_sp_clear$plot,
                                              inter_all_merge_sp_clear$sp_bio_pair,
                                              sep = '_')
inter_all_merge_sp_clear$r_i = round(inter_all_merge_sp_clear$r_i, 6)
inter_all_merge_sp_clear$r_j = round(inter_all_merge_sp_clear$r_j, 6)
inter_all_merge_sp_clear$aii = round(inter_all_merge_sp_clear$aii, 6)
inter_all_merge_sp_clear$aij = round(inter_all_merge_sp_clear$aij, 6)
inter_all_merge_sp_clear$nd = round(inter_all_merge_sp_clear$nd, 6)
inter_all_merge_sp_clear$fd = round(inter_all_merge_sp_clear$fd, 6)
inter_all_merge_sp_clear$ablgfd = abs(inter_all_merge_sp_clear$lgfd)
inter_all_merge_sp_clear$ffg_ij1 = as.factor(inter_all_merge_sp_clear$fg_ij1)
inter_all_merge_sp_clear = as.data.frame(inter_all_merge_sp_clear)
inter_all_merge_sp_clear[inter_all_merge_sp_clear$N_type == 0,]$N_type = 'Control'

#### Data transformation
# t/ha transform to g/m2
inter_all_merge_sp_clear$yield_cut1_trans = (inter_all_merge_sp_clear$yield_cut1)*100
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% relocate(yield_cut1_trans, .after = yield_cut1)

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
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% relocate(ffg_ij1, .after = fg_ij1)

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
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% relocate(ffg_ji1, .after = fg_ji1)

inter_all_merge_sp_clear$ffg_ij2 = factor(inter_all_merge_sp_clear$fg_ij2,
                                          levels=c("Grass-Grass",
                                                   "Grass-Forb",
                                                   "Grass-Legume",
                                                   "Forb-Forb",
                                                   "Forb-Legume",
                                                   "Legume-Legume"))
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% relocate(ffg_ij2, .after = fg_ij2)
inter_all_merge_sp_clear$log.aii = log10(inter_all_merge_sp_clear$aii)
inter_all_merge_sp_clear$log.aij = log10(inter_all_merge_sp_clear$aij)

#### get the abs value of lgfd
inter_all_merge_sp_clear$ablgfd = inter_all_merge_sp_clear$lgfd
inter_all_merge_sp_clear$ablgfd[inter_all_merge_sp_clear$ablgfd < 0] = inter_all_merge_sp_clear$ablgfd[inter_all_merge_sp_clear$ablgfd < 0]*-1

inter_all_merge_sp_clear$diff_nf= inter_all_merge_sp_clear$nd-inter_all_merge_sp_clear$ablgfd 

nrow(inter_all_merge_sp_clear)
str(inter_all_merge_sp_clear)


colnames(longu_background)[which(colnames(longu_background) %in% 'sr_all')] = 'sr'
colnames(longl_background)[which(colnames(longl_background) %in% 'sr_all')] = 'sr'
longl_background_1 = longl_background %>% select(colnames(abcd_background))
longu_background_1 = longu_background %>% select(colnames(abcd_background))
background_data = rbind(abcd_background, longl_background_1, 
                        longu_background_1)


################# Species level #####################
### r
source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
library(lme4)
library(lmerTest)
library(MuMIn)
str(inter_all_merge_sp_clear)
inter_all_merge_sp_clear %>% filter(plot == '10c')  %>%
                                  group_by(sp_bio_i) %>%
  summarise_at(vars('r_i', 'nd', 'fd',
                    'lgfd',
                    'a_sensitive_ratio',
                    'rij_ratio'),
               mean, na.rm = T)
inter_all_merge_sp_clear_s = inter_all_merge_sp_clear %>%
                             group_by(plot,N_type, N_amount, P, fg_i, sp_bio_i) %>%
                             summarise_at(vars('r_i', 'nd', 'fd',
                                               'lgfd',
                                               'a_sensitive_ratio',
                                               'rij_ratio'),
                                          mean, na.rm = T) %>% left_join(background_data,
                                          by = 'plot')
colnames(inter_all_merge_sp_clear_s)[which(colnames(inter_all_merge_sp_clear_s) == 'ph')] = 'pH'

inter_all_merge_sp_clear_s$sqrt.r_i = sqrt(inter_all_merge_sp_clear_s$r_i)
inter_all_merge_sp_clear_s$fg_i = as.factor(inter_all_merge_sp_clear_s$fg_i)
plot(inter_all_merge_sp_clear_s$r_i)

##### Create a predict data frame ####
sp_names = unique(inter_all_merge_sp_clear_s$sp_bio_i)
all_pre = background_data

plot_name = unique(inter_all_merge_sp_clear_s$plot)
all_pre = all_pre %>% filter(plot %in% plot_name)
sp_o = as.data.frame(cbind(plot_name, matrix(nrow = length(plot_name), ncol = length(sp_names)+3)))
colnames(sp_o) = c('plot','N_amount', 'N_type', 'P', sp_names)

for (i in 1:length(plot_name)) {
  #i = 77
  plot_c = plot_name[i]
  back = inter_all_merge_sp_clear_s %>% filter(plot == plot_c)
  N_type = as.character(unique(back$N_type))
  N_amount = unique(back$N_amount)
  P = as.character(unique(back$P))
  sp_o[sp_o$plot == plot_c, ]$N_type = N_type
  sp_o[sp_o$plot == plot_c, ]$N_amount = N_amount
  sp_o[sp_o$plot == plot_c, ]$P = P
}
sp_o = arrange(sp_o, sp_o$plot)
all_pre = arrange(all_pre, all_pre$plot)

sp_oc = sp_o %>% select(colnames(sp_o)[-1])
all_pre_ra_m = cbind(all_pre, sp_oc)
all_pre_ra_e = cbind(all_pre, sp_oc)
all_pre_ab = cbind(all_pre, sp_oc)
all_pre_r = cbind(all_pre, sp_oc)
all_pre_ND = cbind(all_pre, sp_oc)
all_pre_FD = cbind(all_pre, sp_oc)
all_pre_lgfd = cbind(all_pre, sp_oc)
all_pre_a_sens_ratio = cbind(all_pre, sp_oc)
all_pre_r_ratio = cbind(all_pre, sp_oc)
all_pre_persis = cbind(all_pre, sp_oc)

## Recent
for (i in c(1:79)) {
  #i = 13
  trans = ra_abcd_meany[[i]]
  trans0 = ra0_abcd_meany[[i]]
  trans_end = ra_abcd_endy[[i]]
  trans0_end = ra0_abcd_endy[[i]]
  plot_1 = trans$plot
  if (plot_1 == '18_2') {
    plot_1 = '18_2_r'
  }
  sp_c = colnames(trans)[2:ncol(trans)]
  sp_c0 = colnames(trans0)[2:ncol(trans0)]
  
  rare_position = grep('.+\\.rare', colnames(trans))
  rare_end_position = grep('.+\\.rare', colnames(trans_end))
  
  for (j in 1:length(sp_c)) {
    if (nrow(inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                   inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]) == 0) {
      r = NA
      nd = NA
      fd = NA
      lgfd = NA
      a_sens_ratio = NA
      rij_ratio =NA
    } else {
    r = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                   inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$r_i
    nd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                   inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$nd
    fd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                   inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$fd
    lgfd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                   inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$lgfd
    a_sens_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                              inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$a_sensitive_ratio
    rij_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                           inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$rij_ratio
    }
    all_pre_r[all_pre_r$plot == plot_1, sp_c[j]] = r[1]
    all_pre_ND[all_pre_r$plot == plot_1, sp_c[j]] = nd
    all_pre_FD[all_pre_r$plot == plot_1, sp_c[j]] = fd
    all_pre_lgfd[all_pre_r$plot == plot_1, sp_c[j]] = lgfd
    all_pre_a_sens_ratio[all_pre_r$plot == plot_1, sp_c[j]] = a_sens_ratio
    all_pre_r_ratio[all_pre_r$plot == plot_1, sp_c[j]] = rij_ratio
  }
  
  
  if (length(rare_position) > 0) {
    sp_c0 = c(colnames(trans0)[2:ncol(trans0)],
              colnames(trans)[rare_position])
    trans0 = cbind(trans0, trans[,rare_position])
  }
  if (length(rare_end_position) > 0) {
    trans0_end = cbind(trans0_end, trans_end[,rare_end_position])
  }
  
  for (k in 1:length(sp_c0)) {
    sp0 = sp_c0[k]
    ra_m0 = trans0[1,sp0]
    ra_e0 = trans0_end[1,sp0] 
    
    if (sp0 %in% colnames(all_pre_ra_m) & sp0 %in% sp_c){
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0
    } else if(sp0 %in% colnames(all_pre_ra_m)) {
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0 ## species exist but merged into rare 
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0 ## species exist but merged into rare 
    }
  }
}

## Longu
for (i in c(1:18)) {
  #i = 5
  trans = ra_longu_meany[[i]]
  trans0 = ra0_longu_meany[[i]]
  trans_end = ra_longu_endy[[i]]
  trans0_end = ra0_longu_endy[[i]]
  plot_1 = trans$fakeplot_u
  if (plot_1 == '18_2') {
    plot_1 = '18_2_ul'
  }
  sp_c = colnames(trans)[2:ncol(trans)]
  sp_c0 = colnames(trans0)[2:ncol(trans0)]
  
  
  for (j in 1:length(sp_c)) {
    #j = 6
    if (nrow(inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                        inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]) == 0) {
      r = NA
      nd = NA
      fd = NA
      lgfd = NA
      a_sens_ratio = NA
      rij_ratio =NA
    } else {
      r = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                       inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$r_i
      nd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                        inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$nd
      fd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                        inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$fd
      lgfd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                          inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$lgfd
      a_sens_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                                  inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$a_sensitive_ratio
      rij_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                               inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$rij_ratio
    }
    all_pre_r[all_pre_r$plot == plot_1, sp_c[j]] = r
    all_pre_ND[all_pre_r$plot == plot_1, sp_c[j]] = nd
    all_pre_FD[all_pre_r$plot == plot_1, sp_c[j]] = fd
    all_pre_lgfd[all_pre_r$plot == plot_1, sp_c[j]] = lgfd
    all_pre_a_sens_ratio[all_pre_r$plot == plot_1, sp_c[j]] = a_sens_ratio
    all_pre_r_ratio[all_pre_r$plot == plot_1, sp_c[j]] = rij_ratio
  }
  

  rare_position = grep('.+\\.rare', colnames(trans))
  rare_end_position = grep('.+\\.rare', colnames(trans_end))
  
  if (length(rare_position) > 0) {
    sp_c0 = c(colnames(trans0)[2:ncol(trans0)],
              colnames(trans)[rare_position])
    trans0 = cbind(trans0, trans[,rare_position])
  }
  if (length(rare_end_position) > 0) {
    trans0_end = cbind(trans0_end, trans_end[,rare_end_position])
  }
  
  for (k in 1:length(sp_c0)) {
    sp0 = sp_c0[k]
    ra_m0 = trans0[1,sp0]
    ra_e0 = trans0_end[1,sp0] 
    
    if (sp0 %in% colnames(all_pre_ra_m) & sp0 %in% sp_c){
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0
    } else if(sp0 %in% colnames(all_pre_ra_m)) {
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0 ## species exist but merged into rare 
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0 ## species exist but merged into rare 
    }
  }
}

## Longl
for (i in c(1:17)) {
  #i = 1
  trans = ra_longl_meany[[i]]
  trans0 = ra0_longl_meany[[i]]
  trans_end = ra_longl_endy[[i]]
  trans0_end = ra0_longl_endy[[i]]
  plot_1 = trans$fakeplot_l
  sp_c = colnames(trans)[2:ncol(trans)]
  sp_c0 = colnames(trans0)[2:ncol(trans0)]
  
  for (j in 1:length(sp_c)) {
    if (nrow(inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                        inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]) == 0) {
      r = NA
      nd = NA
      fd = NA
      lgfd = NA
      a_sens_ratio = NA
      rij_ratio =NA
    } else {
      r = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                       inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$r_i
      nd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                        inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$nd
      fd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                        inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$fd
      lgfd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                          inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$lgfd
      a_sens_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                                  inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$a_sensitive_ratio
      rij_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                               inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$rij_ratio
    }
    all_pre_r[all_pre_r$plot == plot_1, sp_c[j]] = r
    all_pre_ND[all_pre_r$plot == plot_1, sp_c[j]] = nd
    all_pre_FD[all_pre_r$plot == plot_1, sp_c[j]] = fd
    all_pre_lgfd[all_pre_r$plot == plot_1, sp_c[j]] = lgfd
    all_pre_a_sens_ratio[all_pre_r$plot == plot_1, sp_c[j]] = a_sens_ratio
    all_pre_r_ratio[all_pre_r$plot == plot_1, sp_c[j]] = rij_ratio
  }
  
  rare_position = grep('.+\\.rare', colnames(trans))
  rare_end_position = grep('.+\\.rare', colnames(trans_end))
  
  if (length(rare_position) > 0) {
    sp_c0 = c(colnames(trans0)[2:ncol(trans0)],
              colnames(trans)[rare_position])
    trans0 = cbind(trans0, trans[,rare_position])
  }
  if (length(rare_end_position) > 0) {
    trans0_end = cbind(trans0_end, trans_end[,rare_end_position])
  }
  
  for (k in 1:length(sp_c0)) {
    sp0 = sp_c0[k]
    ra_m0 = trans0[1,sp0]
    ra_e0 = trans0_end[1,sp0] 
    
    if (sp0 %in% colnames(all_pre_ra_m) & sp0 %in% sp_c){
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0
    } else if(sp0 %in% colnames(all_pre_ra_m)) {
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0 ## species exist but merged into rare 
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0 ## species exist but merged into rare 
    }
  }
}

all_pre_ab = all_pre_ra_m
all_pre_ab[,10:ncol(all_pre_ab)][is.na(all_pre_ab[,10:ncol(all_pre_ab)])] = 0
all_pre_ab[,10:ncol(all_pre_ab)][all_pre_ab[,10:ncol(all_pre_ab)] != 0] = 1


##### Analyse log response ratio using real data
sp_all_logres = data.frame()
for (i in 1:(ncol(all_pre_ra_m)-9)) {
  #i = 1
  sp_names = colnames(all_pre_ra_m)[9+i]
  sp_trans = cbind(all_pre_ra_m[,c(1:9, 9+i)],
                   r = all_pre_r[,9+i],
                   nd = all_pre_ND[,9+i],
                   fd = all_pre_FD[,9+i],
                   a_sens_ratio = all_pre_a_sens_ratio[,9+i],
                   r_ratio = all_pre_r_ratio[,9+i])
  sp_trans_treat = sp_trans %>% filter(!(dim == 0 & ph > 6.5) & !is.na(r))
  sp_trans_base = sp_trans %>% filter(dim == 0 & ph > 6.5 & !is.na(r))
  if (nrow(sp_trans_treat) > 1 & nrow(sp_trans_base) > 0) {
  sp_trans_base_1 = apply(sp_trans_base[,10:ncol(sp_trans_base)],
        2, function(x) {as.numeric(x)})
    if (nrow(sp_trans_base) > 1) {
  sp_trans_base_m = colMeans(sp_trans_base_1)} else {
    sp_trans_base_m = sp_trans_base_1
  }
  sp_trans_treat_1 = apply(sp_trans_treat[,10:ncol(sp_trans_treat)],
                           2, function(x) {as.numeric(x)})
  sp_trans_treat_2 = cbind(species = sp_names,as.data.frame(
                                   t(apply(sp_trans_treat_1,
        1, function(x){log(x/sp_trans_base_m)}))))
  colnames(sp_trans_treat_2)[2] = 'ra'
  sp_all_logres = rbind(sp_trans_treat_2, sp_all_logres)} else {
    print(sp_names)
  } 
}

#### ra ~ r+nd+fd ##########
mod_logres = lm(ra ~ r+nd+fd, data = sp_all_logres)

mod_logres_ml = lmer(ra ~ r+nd+fd+(1|species), data = sp_all_logres, 
                  REML = F)
anova(mod_logres_ml, mod_logres)
mod_logres_reml = lmer(ra ~ r+nd+fd+(1|species), data = sp_all_logres, 
                     REML = T)

par(mfrow = c(2,2))
plot(fitted(mod_logres_reml),
     resid(mod_logres_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_logres_reml))
qqnorm(resid(mod_logres_reml))
performance::check_model(mod_logres_reml)
summary(mod_logres_reml)

v = c(-2, -1.5, 0.1, 0.5, 1, 1.5, 2)
pre_mod_logres_fd = as.data.frame(ggpredict(mod_logres_reml,
                                                 terms=c("fd[v]"),
                                                 type = 'fixed'))
colnames(pre_mod_logres_fd)[1] = 'fd'
pre_mod_logres_fd$fd = as.numeric(as.character(pre_mod_logres_fd$fd))


pre_res_ra_fd = ggplot() +
  ggtitle('real data')+
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_mod_logres_fd, aes(x = fd,
                                            y = predicted,
                                            ymin = conf.low,
                                            ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_logres_fd, 
            aes(x = fd,
                y = predicted), size = 2)+
  labs(x = 'log(fd_ratio)', y = 'log(ra_ratio)')+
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

#### ra ~ nd+r_ratio+a_sens_ratio ##########
mod_logres_ratio = lm(ra ~ r+nd+r_ratio+a_sens_ratio,
                      data = sp_all_logres)

mod_logres_ratio_ml = lmer(ra ~ nd+r_ratio+a_sens_ratio+(1|species),
                           data = sp_all_logres, 
                           REML = F)
mod_logres_ratio_ml_1 = lmer(ra ~ r+nd+r_ratio+a_sens_ratio+(1|species),
                           data = sp_all_logres, 
                           REML = F)
anova(mod_logres_ratio_ml, mod_logres_ratio)
anova(mod_logres_ratio_ml_1, mod_logres_ratio_ml)
mod_logres_ratio_reml = lmer(ra ~ r+nd+r_ratio+a_sens_ratio+(1|species),
                             data = sp_all_logres, 
                             REML = T)

par(mfrow = c(2,2))
plot(fitted(mod_logres_ratio_reml),
     resid(mod_logres_ratio_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_logres_ratio_reml))
qqnorm(resid(mod_logres_ratio_reml))
performance::check_model(mod_logres_ratio_reml)
summary(mod_logres_ratio_reml)
min(sp_all_logres$r_ratio)
min(sp_all_logres$a_sens_ratio)
v = c(-2, -1.5, 0.1, 0.5, 1, 1.5, 2)
pre_mod_logres_r_ratio = as.data.frame(ggpredict(mod_logres_ratio_reml,
                                       terms=c("r_ratio[v]"),
                                       type = 'fixed'))
colnames(pre_mod_logres_r_ratio)[1] = 'r_ratio'
pre_mod_logres_r_ratio$r_ratio = as.numeric(as.character(pre_mod_logres_r_ratio$r_ratio))

pre_mod_logres_a_sens_ratio = as.data.frame(ggpredict(mod_logres_ratio_reml,
                                       terms=c("a_sens_ratio[v]"),
                                       type = 'fixed'))
colnames(pre_mod_logres_a_sens_ratio)[1] = 'a_sens_ratio'
pre_mod_logres_a_sens_ratio$a_sens_ratio = as.numeric(as.character(pre_mod_logres_a_sens_ratio$a_sens_ratio))


pre_res_ra_r_ratio = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_mod_logres_r_ratio,
              aes(x = r_ratio,
                  y = predicted,
                  ymin = conf.low,
                  ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_logres_r_ratio, 
            aes(x = r_ratio,
                y = predicted), size = 2)+
  labs(x = 'log(r_ratio)', y = 'log(ra_ratio)')+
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

pre_res_ra_a_sens_ratio = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_mod_logres_a_sens_ratio,
              aes(x = a_sens_ratio,
                  y = predicted,
                  ymin = conf.low,
                  ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_logres_a_sens_ratio, 
            aes(x = a_sens_ratio,
                y = predicted), size = 2)+
  labs(x = 'log(a_sens_ratio)', y = 'log(ra_ratio)')+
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

library(ggpubr)

Fig.4_real_data = ggarrange(pre_res_ra_fd, pre_res_ra_r_ratio,
                        pre_res_ra_a_sens_ratio,
                        nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'
                        ),
                        font.label = list(size = 70,
                                          face = "plain",
                                          color ="black"))

ggsave('results analysing prior/Main_plot/Fig.4_real_data.svg',
       plot = Fig.4_real_data, 
       width = 120, height = 40, dpi = 600, units = 'cm',
       limitsize = F)

## r predict
all_pre_r$N_amount = as.numeric(all_pre_r$N_amount)
all_pre_r_probability = all_pre_r
cofs_r_all = data.frame()
sp_names_c1 = c()

### Partial predicted
for (i in 1:length(sp_names)) {
  #i = 8
  data_r_sp = inter_all_merge_sp_clear_s %>%
              filter(sp_bio_i == sp_names[i])
  
  if (length(unique(data_r_sp$N_amount)) > 1 & length(unique(data_r_sp$P)) > 1) {
    mod_1 = lm(r_i ~ N_amount + pH + P,
               data = data_r_sp)

  # summary(mod_1)
  # op = par(mfrow = c(2,2))
  # plot(mod_1)
  cofs = data.frame(summary(mod_1)$coefficients)
  p_n = cofs['N_amount',]$Pr...t..
  p_ph = cofs['pH',]$Pr...t..
  p_p = cofs['P1',]$Pr...t..

  if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
  x1 = all_pre_r %>% select(c(sp_names[i], 'N_amount', 'ph', 'P'))
  x = all_pre_r %>% select(c(sp_names[i], 'N_amount', 'ph', 'P')) %>%
                  filter(is.na(.data[[sp_names[i]]]))
  colnames(x1)[c(1,3)] = c('r','pH')
  colnames(x)[3] = 'pH'
  x$P = as.factor(x$P)
  r_pre = predict(mod_1, x)
  x1[is.na(x1$r),]$r = r_pre
  
  } else if (!is.na(p_n) & !is.na(p_ph)) {
    mod_1 = lm(r_i ~ N_amount + pH,
               data = data_r_sp)
    x1 = all_pre_r %>% select(c(sp_names[i], 'N_amount', 'ph'))
    x = all_pre_r %>% select(c(sp_names[i], 'N_amount', 'ph')) %>% 
                       filter(is.na(.data[[sp_names[i]]]))
    colnames(x1)[c(1,3)] = c('r','pH')
    colnames(x)[3] = 'pH'
    r_pre = predict(mod_1, x)
    x1[is.na(x1$r),]$r = r_pre
  }
  all_pre_r[,sp_names[i]] = x1$r

  } else if (length(unique(data_r_sp$N_amount)) > 1) {
    mod_1 = lm(r_i ~ N_amount + pH,
               data = data_r_sp)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x1 = all_pre_r %>% select(c(sp_names[i], 'N_amount', 'ph'))
      x = all_pre_r %>% select(c(sp_names[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_names[i]]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      r_pre = predict(mod_1, x)
      x1[is.na(x1$r),]$r = r_pre
    }
    all_pre_r[,sp_names[i]] = x1
  } else {print(paste('not enough data for', i, sp_names[i], sep = ' '))
    sp_names_c1[i] = i}
  
  cofs_1 = cbind(species = sp_names[i], cofs)
  cofs_r_all = rbind(cofs_r_all, cofs_1)
}


### predicted r ~ survivor in the plot
all_pre_r_c = all_pre_r %>% select(c(colnames(all_pre_r)[1:9], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
cofs_pre_r_sp = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  data_t = data.frame(cbind(r = all_pre_r_c[,9+i], survive = all_pre_ab_c[,9+i]))
  data_t$r = as.numeric(data_t$r)
  data_t$survive = as.numeric(data_t$survive)
  
  mod_r_ab = glm(survive ~ r, data = data_t, family = binomial(link = 'logit'))
  cofs = data.frame(summary(mod_r_ab)$coefficients)
  p_r = cofs['r',]$Pr...z..
  estimate = cofs['r',]$Estimate
  
  cofs_1 = cbind(species = sp_names_c[i], cofs)
  cofs_pre_r_sp = rbind(cofs_pre_r_sp, cofs_1)
  if (p_r > 0.05) {print(i)}

}

### glmer for predicted r ~ survivor in the plot in different species
all_pre_r_c = all_pre_r %>% select(c(colnames(all_pre_r)[1:9], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
all_pre_ab_r = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:9]
  all_pre_r_1 = all_pre_r_c[,1:9]
  sp_a = colnames(all_pre_r_c)[9+i]
  data_t = data.frame(cbind(r = all_pre_r_c[,9+i], survive = all_pre_ab_c[,9+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_r = rbind(all_pre_ab_2, all_pre_ab_r)
  
}

all_pre_ab_r$r = as.numeric(all_pre_ab_r$r)
all_pre_ab_r$survive = as.numeric(all_pre_ab_r$survive)

library(lme4)
mod_r_ab_sp = glmer(survive ~ r + (1|species), data = all_pre_ab_r, family = binomial(link = 'logit'))
summary(mod_r_ab_sp)

mod_r_ab_sp_1 = glmer(survive ~ r + (1|plot), data = all_pre_ab_r, family = binomial(link = 'logit'))
summary(mod_r_ab_sp_1)

plot(all_pre_ab_r$r, jitter(all_pre_ab_r$survive))
library(MuMIn)
??r.squaredGLMM # what is it doing?
r.squaredGLMM(mod_r_ab_sp)

###### ND FD predict ######
all_pre_nd_focal = all_pre_ND 
all_pre_fd_focal = all_pre_FD

### ND prediction based on focal species mean in the plot
all_pre_nd_focal$N_amount = as.numeric(all_pre_nd_focal$N_amount)
cofs_nd_focal_all = data.frame()
sp_names_c1 = c()

for (i in 1:length(sp_names)) {
  #i = 5
  data_nd_sp_1 = inter_all_merge_sp_clear %>% filter(sp_bio_i == sp_names[i])
  data_nd_sp = data_nd_sp_1 %>% group_by(plot, N_amount, pH, P, K) %>%
    summarise_at(vars(nd), c(mean, sd), na.rm = T)
  colnames(data_nd_sp)[6:7] = c('nd', 'nd_se')
  
  if (length(unique(data_nd_sp$N_amount)) > 1 & length(unique(data_nd_sp$P)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH + P,
               data = data_nd_sp)
    # summary(mod_1) 
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['p',]$Pr...t..

    
    if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
      x = all_pre_nd_focal %>% select(c('N_amount', 'ph', 'P'))
      colnames(x)[2] = 'pH'
      x$P = as.factor(x$P)
      nd_pre = predict(mod_1, x)
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      mod_1 = lm(nd ~ N_amount + pH,
                 data = data_nd_sp)
      x = all_pre_nd_focal %>% select(c('N_amount', 'ph'))
      colnames(x)[2] = 'pH'
      nd_pre = predict(mod_1, x)
  } 
    all_pre_nd_focal[,sp_names[i]] = nd_pre 
  }else if (length(unique(data_nd_sp$N_amount)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH,
               data = data_nd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x = all_pre_nd_focal %>% select(c('N_amount', 'ph'))
      colnames(x)[2] = 'pH'
      nd_pre = predict(mod_1, x)
      }
    all_pre_nd_focal[,sp_names[i]] = nd_pre 
  }

  else {print(paste('not enough data for', i, sp_names[i], sep = ' '))
    sp_names_c1[i] = i
  }
  
  cofs_1 = cbind(species = sp_names[i], cofs)
  cofs_nd_focal_all = rbind(cofs_nd_focal_all, cofs_1)
}

sp_names_c1 = sp_names_c1[!is.na(sp_names_c1)]
sp_names_c = sp_names[-sp_names_c1]

### predicted nd ~ survivor in the plot
all_pre_nd_focal_c = all_pre_nd_focal %>% select(c(colnames(all_pre_nd_focal)[1:9], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
cofs_pre_nd_sp = data.frame()

for (i in 1:length(sp_names_c)) {
  #i = 1
  data_t = data.frame(cbind(nd = all_pre_nd_focal_c[,9+i], survive = all_pre_ab_c[,9+i]))
  data_t$nd = as.numeric(data_t$nd)
  data_t$survive = as.numeric(data_t$survive)
  
  mod_nd_ab = glm(survive ~ nd, data = data_t, family = binomial(link = 'logit'))
  cofs = data.frame(summary(mod_nd_ab)$coefficients)
  p_nd = cofs['nd',]$Pr...z..
  estimate = cofs['nd',]$Estimate
  
  cofs_1 = cbind(species = sp_names_c[i], cofs)
  cofs_pre_nd_sp = rbind(cofs_pre_nd_sp, cofs_1)
  if (p_nd > 0.05) {print(i)}
  
}

### glmer for predicted nd ~ survivor in the plot in different species
all_pre_ab_nd_focal = data.frame()
all_pre_nd_focal_c = all_pre_nd_focal %>% select(c(colnames(all_pre_nd_focal)[1:9], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:9]
  all_pre_nd_focal_1 = all_pre_nd_focal_c[,1:9]
  sp_a = colnames(all_pre_nd_focal_c)[9+i]
  data_t = data.frame(cbind(nd = all_pre_nd_focal_c[,9+i], survive = all_pre_ab_c[,9+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_nd_focal = rbind(all_pre_ab_2, all_pre_ab_nd_focal)
  
}

all_pre_ab_nd_focal$nd = as.numeric(all_pre_ab_nd_focal$nd)
all_pre_ab_nd_focal$survive = as.numeric(all_pre_ab_nd_focal$survive)

mod_nd_focal_ab_sp = glmer(survive ~ nd + (1|species), data = all_pre_ab_nd_focal, family = binomial(link = 'logit'))
summary(mod_nd_focal_ab_sp)


plot(all_pre_ab_nd_focal$nd, jitter(all_pre_ab_nd_focal$survive))
library(MuMIn)
??r.squaredGLMM # what is it doing?
r.squaredGLMM(mod_nd_focal_ab_sp)

### FD prediction based on focal species mean in the plot
all_pre_fd_focal$N_amount = as.numeric(all_pre_fd_focal$N_amount)
cofs_fd_focal_all = data.frame()
sp_names_c1 = c()

for (i in 1:length(sp_names)) {
  #i = 5
  data_fd_sp_1 = inter_all_merge_sp_clear %>% filter(sp_bio_i == sp_names[i])
  data_fd_sp = data_fd_sp_1 %>% group_by(plot, N_amount, pH, P, K) %>% summarise_at(vars(lgfd), c(mean, sd), na.rm = T)
  colnames(data_fd_sp)[6:7] = c('lgfd', 'lgfd_se')
  
  if (length(unique(data_fd_sp$N_amount)) > 1 & length(unique(data_fd_sp$P)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH + P,
               data = data_fd_sp)
    # summary(mod_1) 
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['p',]$Pr...t..
    
    
    if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
      x = all_pre_fd_focal %>% select(c('N_amount', 'ph', 'P'))
      colnames(x)[2] = 'pH'
      x$P = as.factor(x$P)
      fd_pre = predict(mod_1, x)
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      mod_1 = lm(lgfd ~ N_amount + pH,
                 data = data_fd_sp)
      x = all_pre_fd_focal %>% select(c('N_amount', 'ph'))
      colnames(x)[2] = 'pH'
      fd_pre = predict(mod_1, x)
    } 
    all_pre_fd_focal[,sp_names[i]] = fd_pre 
  }else if (length(unique(data_fd_sp$N_amount)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH,
               data = data_fd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x = all_pre_fd_focal %>% select(c('N_amount', 'ph'))
      colnames(x)[2] = 'pH'
      fd_pre = predict(mod_1, x)
    }
    all_pre_fd_focal[,sp_names[i]] = fd_pre 
  }
  
  else {print(paste('not enough data for', i, sp_names[i], sep = ' '))
    sp_names_c1[i] = i
  }
  
  cofs_1 = cbind(species = sp_names[i], cofs)
  cofs_fd_focal_all = rbind(cofs_fd_focal_all, cofs_1)
}

sp_names_c1 = sp_names_c1[!is.na(sp_names_c1)]
sp_names_c = sp_names[-sp_names_c1]

### predicted fd ~ survivor in the plot
all_pre_fd_focal_c = all_pre_fd_focal %>% select(c(colnames(all_pre_fd_focal)[1:9], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
cofs_pre_fd_sp = data.frame()

for (i in 1:length(sp_names_c)) {
  #i = 1
  data_t = data.frame(cbind(lgfd = all_pre_fd_focal_c[,9+i], survive = all_pre_ab_c[,9+i]))
  data_t$lgfd = as.numeric(data_t$lgfd)
  data_t$survive = as.numeric(data_t$survive)
  
  mod_fd_ab = glm(survive ~ lgfd, data = data_t, family = binomial(link = 'logit'))
  cofs = data.frame(summary(mod_fd_ab)$coefficients)
  p_fd = cofs['lgfd',]$Pr...z..
  estimate = cofs['lgfd',]$Estimate
  
  cofs_1 = cbind(species = sp_names_c[i], cofs)
  cofs_pre_fd_sp = rbind(cofs_pre_fd_sp, cofs_1)
  if (p_fd > 0.05) {print(i)}
  
}

### glmer for predicted fd ~ survivor in the plot in different species
all_pre_ab_fd_focal = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:9]
  all_pre_fd_focal_1 = all_pre_fd_focal_c[,1:9]
  sp_a = colnames(all_pre_fd_focal_c)[9+i]
  data_t = data.frame(cbind(lgfd = all_pre_fd_focal_c[,9+i], survive = all_pre_ab_c[,9+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_fd_focal = rbind(all_pre_ab_2, all_pre_ab_fd_focal)
  
}

all_pre_ra_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:9], sp_names_c))
all_pre_ra_fd_focal = data.frame()

for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ra_1 = all_pre_ra_c[,1:9]
  all_pre_fd_focal_1 = all_pre_fd_focal_c[,1:9]
  sp_a = colnames(all_pre_fd_focal_c)[9+i]
  data_t = data.frame(cbind(lgfd = all_pre_fd_focal_c[,9+i], survive = all_pre_ra_c[,9+i]))
  
  all_pre_ra_2 = cbind(all_pre_ra_1, species = sp_a, data_t)
  
  all_pre_ra_fd_focal = rbind(all_pre_ra_2, all_pre_ra_fd_focal)
  
}

all_pre_ab_fd_focal$lgfd = as.numeric(all_pre_ab_fd_focal$lgfd)
all_pre_ab_fd_focal$survive = as.numeric(all_pre_ab_fd_focal$survive)

mod_fd_focal_ab_sp = glmer(survive ~ lgfd + (1|species), data = all_pre_ab_fd_focal, family = binomial(link = 'logit'))
summary(mod_fd_focal_ab_sp)

plot(all_pre_ab_fd_focal$lgfd, jitter(all_pre_ab_fd_focal$survive))
library(MuMIn)
??r.squaredGLMM # what is it doing?
r.squaredGLMM(mod_nd_focal_ab_sp)
all_pre_ra_fd_focal$survive = as.numeric(all_pre_ra_fd_focal$survive)

plot(all_pre_ra_fd_focal$lgfd, jitter(log(all_pre_ra_fd_focal$survive+0.01)), xlim = c(-0.25, 0.2)) 


### abs(FD) prediction based on focal species mean in the plot
all_pre_absfd_focal = all_pre_fd_focal
all_pre_absfd_focal$N_amount = as.numeric(all_pre_absfd_focal$N_amount)
cofs_absfd_focal_all = data.frame()
sp_names_c1 = c()

for (i in 1:length(sp_names)) {
  #i = 5
  data_absfd_sp_1 = inter_all_merge_sp_clear %>% filter(sp_bio_i == sp_names[i])
  data_absfd_sp = data_absfd_sp_1 %>% group_by(plot, N_amount, pH, P, K) %>% summarise_at(vars(ablgfd), c(mean, sd), na.rm = T)
  colnames(data_absfd_sp)[6:7] = c('ablgfd', 'ablgfd_se')
  
  if (length(unique(data_absfd_sp$N_amount)) > 1 & length(unique(data_absfd_sp$P)) > 1) {
    mod_1 = lm(ablgfd ~ N_amount + pH + P,
               data = data_absfd_sp)
    # summary(mod_1) 
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['p',]$Pr...t..
    
    
    if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
      x = all_pre_absfd_focal %>% select(c('N_amount', 'ph', 'P'))
      colnames(x)[2] = 'pH'
      x$P = as.factor(x$P)
      fd_pre = predict(mod_1, x)
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      mod_1 = lm(ablgfd ~ N_amount + pH,
                 data = data_absfd_sp)
      x = all_pre_absfd_focal %>% select(c('N_amount', 'ph'))
      colnames(x)[2] = 'pH'
      fd_pre = predict(mod_1, x)
    } 
    all_pre_absfd_focal[,sp_names[i]] = fd_pre 
  }else if (length(unique(data_absfd_sp$N_amount)) > 1) {
    mod_1 = lm(ablgfd ~ N_amount + pH,
               data = data_absfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x = all_pre_absfd_focal %>% select(c('N_amount', 'ph'))
      colnames(x)[2] = 'pH'
      fd_pre = predict(mod_1, x)
    }
    all_pre_absfd_focal[,sp_names[i]] = fd_pre 
  }
  
  else {print(paste('not enough data for', i, sp_names[i], sep = ' '))
    sp_names_c1[i] = i
  }
  
  cofs_1 = cbind(species = sp_names[i], cofs)
  cofs_absfd_focal_all = rbind(cofs_absfd_focal_all, cofs_1)
}

sp_names_c1 = sp_names_c1[!is.na(sp_names_c1)]
sp_names_c = sp_names[-sp_names_c1]

### predicted fd ~ survivor in the plot
all_pre_absfd_focal_c = all_pre_absfd_focal %>% select(c(colnames(all_pre_absfd_focal)[1:9], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
cofs_pre_absfd_sp = data.frame()

for (i in 1:length(sp_names_c)) {
  #i = 1
  data_t = data.frame(cbind(ablgfd = all_pre_absfd_focal_c[,9+i], survive = all_pre_ab_c[,9+i]))
  data_t$ablgfd = as.numeric(data_t$ablgfd)
  data_t$survive = as.numeric(data_t$survive)
  
  mod_absfd_ab = glm(survive ~ ablgfd, data = data_t, family = binomial(link = 'logit'))
  cofs = data.frame(summary(mod_absfd_ab)$coefficients)
  p_fd = cofs['ablgfd',]$Pr...z..
  estimate = cofs['ablgfd',]$Estimate
  
  cofs_1 = cbind(species = sp_names_c[i], cofs)
  cofs_pre_absfd_sp = rbind(cofs_pre_absfd_sp, cofs_1)
  if (p_fd > 0.05) {print(i)}
  
}

### glmer for predicted fd ~ survivor in the plot in different species
all_pre_ab_absfd_focal = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:9]
  all_pre_absfd_focal_1 = all_pre_absfd_focal_c[,1:9]
  sp_a = colnames(all_pre_absfd_focal_c)[9+i]
  data_t = data.frame(cbind(ablgfd = all_pre_absfd_focal_c[,9+i], survive = all_pre_ab_c[,9+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_absfd_focal = rbind(all_pre_ab_2, all_pre_ab_absfd_focal)
  
}

all_pre_ra_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:9], sp_names_c))
all_pre_ra_absfd_focal = data.frame()

for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ra_1 = all_pre_ra_c[,1:9]
  all_pre_absfd_focal_1 = all_pre_absfd_focal_c[,1:9]
  sp_a = colnames(all_pre_absfd_focal_c)[9+i]
  data_t = data.frame(cbind(ablgfd = all_pre_absfd_focal_c[,9+i], survive = all_pre_ra_c[,9+i]))
  
  all_pre_ra_2 = cbind(all_pre_ra_1, species = sp_a, data_t)
  
  all_pre_ra_absfd_focal = rbind(all_pre_ra_2, all_pre_ra_absfd_focal)
  
}

all_pre_ab_absfd_focal$ablgfd = as.numeric(all_pre_ab_absfd_focal$ablgfd)
all_pre_ab_absfd_focal$survive = as.numeric(all_pre_ab_absfd_focal$survive)

mod_absfd_focal_ab_sp = glmer(survive ~ ablgfd + (1|species), data = all_pre_ab_absfd_focal, family = binomial(link = 'logit'))
summary(mod_absfd_focal_ab_sp)

plot(all_pre_ab_absfd_focal$ablgfd, jitter(all_pre_ab_absfd_focal$survive))
library(MuMIn)
??r.squaredGLMM # what is it doing?
r.squaredGLMM(mod_nd_focal_ab_sp)
all_pre_ra_absfd_focal$survive = as.numeric(all_pre_ra_absfd_focal$survive)

plot(all_pre_ra_absfd_focal$ablgfd, jitter(log(all_pre_ra_absfd_focal$survive+0.01)), xlim = c(-0.25, 0.2)) 



### merge all the metrics to analyze
all_pre_ab_merge_focal = cbind(all_pre_ab_fd_focal[,1:10], r = all_pre_ab_r$r, nd_focal = all_pre_ab_nd_focal$nd,
                         lgfd_focal = all_pre_ab_fd_focal$lgfd,
                         ablgfd_focal = all_pre_ab_absfd_focal$ablgfd,
                         survive = all_pre_ab_fd_focal$survive)
save(all_pre_ab_merge_focal,
     file = 'results analysing prior/Plot_code_2024_10/all_pre_ab_merge_focal.rdata')


mod_all_ab_sp_focal = glmer(survive ~ r + nd_focal + lgfd_focal + (1|species),
                            data = all_pre_ab_merge_focal, family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal)
mod_all_ab_sp_focal = glmer(survive ~ r + nd_focal + lgfd_focal + (1|plot),
                            data = all_pre_ab_merge_focal, family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal)
mod_all_ab_sp_focal = glmer(survive ~ r + nd_focal + ablgfd_focal + (1|species),
                            data = all_pre_ab_merge_focal, family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal)
mod_all_ab_sp_focal = glmer(survive ~ r + nd_focal + ablgfd_focal + (1|plot),
                            data = all_pre_ab_merge_focal, family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal)

cofs_merge_focal_sp = data.frame()

for (i in 1:length(sp_names_c)) {
  #i = 28
  merge_1 = all_pre_ab_merge_focal %>% filter(species == sp_names_c[i])
  
  if (sp_names_c[i] != 'rare') {
  mod_1 = glm(survive ~ r + nd_focal + lgfd_focal, data = merge_1,
              family = binomial(link = 'logit'))
  
  cofs = data.frame(summary(mod_1)$coefficients)
  
  cofs$species = sp_names_c[i]
  } else {
    mod_1 = glmer(survive ~ r + nd_focal + lgfd_focal + (1|sr_all), data = merge_1,
                  family = binomial(link = 'logit'))
    
    cofs = data.frame(summary(mod_1)$coefficients)
    
    cofs$species = sp_names_c[i]
  } 
  
  cofs_merge_focal_sp = rbind(cofs_merge_focal_sp, cofs)
  
}

positive_sp_all_focal_metrics = cofs_merge_focal_sp %>% filter(Estimate > 0)

##### ND & FD & competition coefficients: species pair prediction
sp_pair_name = unique(inter_all_merge_sp_clear_compare$sp_bio_pair)
all_pre_nd_pair = cbind(all_pre_ND[,1:9], matrix(NA, ncol = length(sp_pair_name), nrow = 105))
all_pre_fd_pair = cbind(all_pre_FD[,1:9], matrix(NA, ncol = length(sp_pair_name), nrow = 105))

colnames(all_pre_nd_pair)[10:ncol(all_pre_nd_pair)] = sp_pair_name
colnames(all_pre_fd_pair)[10:ncol(all_pre_fd_pair)] = sp_pair_name

## FD pred
all_pre_fd_pair$N_amount = as.numeric(all_pre_fd_pair$N_amount)
cofs_fd_pair_all = data.frame()
sp_pair_c1 = c()

for (i in 1:length(sp_pair_name)) {
  #i = 5
  data_fd_sp = inter_all_merge_sp_clear_compare %>% filter(sp_bio_pair == sp_pair_name[i])
  
  if (length(unique(data_fd_sp$N_amount)) > 1 & length(unique(data_fd_sp$P)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH + P,
               data = data_fd_sp)
  # summary(mod_1)
  # op = par(mfrow = c(2,2))
  # plot(mod_1)
  
  cofs = data.frame(summary(mod_1)$coefficients)
  p_n = cofs['N_amount',]$Pr...t..
  p_ph = cofs['pH',]$Pr...t..
  p_p = cofs['p',]$Pr...t..

  if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
    x = all_pre_fd_pair %>% select(c('N_amount', 'ph', 'P'))
    colnames(x)[2] = 'pH'
    x$P = as.factor(x$P)
    fd_pre = predict(mod_1, x)
  } else if (!is.na(p_n) & !is.na(p_ph)) {
    mod_1 = lm(lgfd ~ N_amount + pH,
               data = data_fd_sp)
    x = all_pre_fd_pair %>% select(c('N_amount', 'ph'))
    colnames(x)[2] = 'pH'
    fd_pre = predict(mod_1, x)
  } 
  all_pre_fd_pair[,sp_pair_name[i]] = fd_pre
  
  cofs_1 = cbind(species = sp_pair_name[i], cofs)
  cofs_fd_pair_all = rbind(cofs_fd_pair_all, cofs_1)
  
  } else if (length(unique(data_fd_sp$N_amount)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH,
               data = data_fd_sp)
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['p',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x = all_pre_fd_pair %>% select(c('N_amount', 'ph'))
      colnames(x)[2] = 'pH'
      fd_pre = predict(mod_1, x)
    }
    all_pre_fd_pair[,sp_pair_name[i]] = fd_pre
    
    cofs_1 = cbind(species = sp_pair_name[i], cofs)
    cofs_fd_pair_all = rbind(cofs_fd_pair_all, cofs_1)
    
  } else {
    print(paste('not enough data for', i, sp_pair_name[i], sep = ' '))
    sp_pair_c1[i] = i
  }
  
}

sp_pair_c1 = sp_pair_c1[!is.na(sp_pair_c1)]
sp_pair_c = sp_pair_name[-sp_pair_c1]
all_pre_fd_pair_c = all_pre_fd_pair %>% select(c(colnames(all_pre_fd_pair)[1:9], sp_pair_c))

all_pre_ab_fd_pair = data.frame()
for (i in 1:length(sp_pair_c)) {
   #i = 1
  all_pre_fd_focal_1 = all_pre_fd_pair_c[,1:9]
  sp_pair = colnames(all_pre_fd_pair_c)[9+i]
  species_i = str_split(sp_pair, '_')[[1]][1]
  species_j = str_split(sp_pair, '_')[[1]][2]
  data_t = data.frame(cbind(lgfd = all_pre_fd_pair_c[,9+i], survive_i = all_pre_ab %>% select(species_i),
                            survive_j = all_pre_ab %>% select(species_j)))
  data_t2 = cbind(all_pre_fd_focal_1, rep(species_i, 105), rep(species_j, 105), data_t)
  colnames(data_t2)[c(10, 11, 13, 14)] = c('species_i', 'species_j', 'survive_i', 'survive_j')
  
  all_pre_ab_fd_pair = rbind(data_t2, all_pre_ab_fd_pair)
}

all_pre_ab_fd_pair$lgfd = as.numeric(all_pre_ab_fd_pair$lgfd)
all_pre_ab_fd_pair$survive_i = as.numeric(all_pre_ab_fd_pair$survive_i)

mod_fd_pair_ab_sp = glmer(survive_i ~ lgfd + (1|species_i), data = all_pre_ab_fd_pair, family = binomial(link = 'logit'))
summary(mod_fd_pair_ab_sp)

plot(all_pre_ab_fd_pair$lgfd, jitter(all_pre_ab_fd_pair$survive_i))
library(MuMIn)
??r.squaredGLMM # what is it doing?
r.squaredGLMM(mod_nd_focal_ab_sp)

## ND pred
all_pre_nd_pair$N_amount = as.numeric(all_pre_nd_pair$N_amount)
cofs_nd_pair_all = data.frame()
sp_pair_c1 = c()

for (i in 1:length(sp_pair_name)) {
  #i = 5
  data_nd_sp = inter_all_merge_sp_clear_compare %>% filter(sp_bio_pair == sp_pair_name[i])
  
  if (length(unique(data_nd_sp$N_amount)) > 1 & length(unique(data_nd_sp$P)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH + P,
               data = data_nd_sp)
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['p',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
      x = all_pre_nd_pair %>% select(c('N_amount', 'ph', 'P'))
      colnames(x)[2] = 'pH'
      x$P = as.factor(x$P)
      nd_pre = predict(mod_1, x)
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      mod_1 = lm(nd ~ N_amount + pH,
                 data = data_nd_sp)
      x = all_pre_nd_pair %>% select(c('N_amount', 'ph'))
      colnames(x)[2] = 'pH'
      nd_pre = predict(mod_1, x)
    } 
    all_pre_nd_pair[,sp_pair_name[i]] = nd_pre
    
    cofs_1 = cbind(species = sp_pair_name[i], cofs)
    cofs_nd_pair_all = rbind(cofs_nd_pair_all, cofs_1)
    
  } else if (length(unique(data_nd_sp$N_amount)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH,
               data = data_nd_sp)
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['p',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x = all_pre_nd_pair %>% select(c('N_amount', 'ph'))
      colnames(x)[2] = 'pH'
      nd_pre = predict(mod_1, x)
    }
    all_pre_nd_pair[,sp_pair_name[i]] = nd_pre
    
    cofs_1 = cbind(species = sp_pair_name[i], cofs)
    cofs_nd_pair_all = rbind(cofs_nd_pair_all, cofs_1)
    
  } else {
    print(paste('not enough data for', i, sp_pair_name[i], sep = ' '))
    sp_pair_c1[i] = i
  }
  
}

sp_pair_c1 = sp_pair_c1[!is.na(sp_pair_c1)]
sp_pair_c = sp_pair_name[-sp_pair_c1]
all_pre_nd_pair_c = all_pre_nd_pair %>% select(c(colnames(all_pre_nd_pair)[1:9], sp_pair_c))

all_pre_ab_nd_pair = data.frame()
for (i in 1:length(sp_pair_c)) {
  #i = 1
  all_pre_nd_focal_1 = all_pre_nd_pair_c[,1:9]
  sp_pair = colnames(all_pre_nd_pair_c)[9+i]
  species_i = str_split(sp_pair, '_')[[1]][1]
  species_j = str_split(sp_pair, '_')[[1]][2]
  data_t = data.frame(cbind(nd = all_pre_nd_pair_c[,9+i], survive_i = all_pre_ab %>% select(species_i),
                            survive_j = all_pre_ab %>% select(species_j)))
  data_t2 = cbind(all_pre_nd_focal_1, rep(species_i, 105), rep(species_j, 105), data_t)
  colnames(data_t2)[c(10, 11, 13, 14)] = c('species_i', 'species_j', 'survive_i', 'survive_j')
  
  all_pre_ab_nd_pair = rbind(data_t2, all_pre_ab_nd_pair)
}


all_pre_ab_nd_pair$nd = as.numeric(all_pre_ab_nd_pair$nd)
all_pre_ab_nd_pair$survive_i = as.numeric(all_pre_ab_nd_pair$survive_i)

mod_nd_pair_ab_sp = glmer(survive_i ~ nd + (1|species_i), data = all_pre_ab_nd_pair, family = binomial(link = 'logit'))
summary(mod_nd_pair_ab_sp)


### merge nd fd
all_pre_ab_ndfd_pair = cbind(all_pre_ab_nd_pair, lgfd = all_pre_ab_fd_pair$lgfd)
mod_ndfd_pair_ab_sp = glmer(survive_i ~ nd + lgfd + (1|species_i), data = all_pre_ab_ndfd_pair, family = binomial(link = 'logit'))
summary(mod_ndfd_pair_ab_sp)


## focal mean based pair prediction
all_pre_ab_ndfd_pair_1 = all_pre_ab_ndfd_pair %>% group_by(plot, dim, ph, treat, sr_all, yield_cut1, N_amount,
                                                           N_type, P, species_i) %>% summarise_at(vars(nd, lgfd, survive_i), mean)

mod_ndfd_pair_ab_sp_1 = glmer(survive_i ~ nd + lgfd + (1|species_i), data = all_pre_ab_ndfd_pair_1,
                              family = binomial(link = 'logit'))
summary(mod_ndfd_pair_ab_sp_1)

fd_pH_N = fd_pH_N[!sapply(fd_pH_N,is.null)]
fd_p = fd_p[!sapply(fd_p,is.null)]
fd_pH = fd_pH[!sapply(fd_pH,is.null)]
fd_N = fd_N[!sapply(fd_N,is.null)]
fd_none = fd_none[!sapply(fd_none,is.null)]
fd_s_pH = fd_s_pH[!sapply(fd_s_pH,is.null)]
fd_none_pH = fd_none_pH[!sapply(fd_none_pH,is.null)]

fd_pH_N
fd_p
fd_pH[[1]]
fd_N
fd_none
fd_s_pH
fd_none_pH
