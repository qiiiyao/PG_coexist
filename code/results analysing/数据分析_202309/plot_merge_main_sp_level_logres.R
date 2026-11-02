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

#### Get the background data
source("D:/R projects/Park Grass/data preparation/data preparation for abcd_sp_rare_fg.R")
source("D:/R projects/Park Grass/data preparation/data preparation for longul_sp_rare_fg.R")

#### load data
setwd("D:/R projects/Park Grass")

inter_all_merge_sp_clear = read.csv('D:/R projects/Park Grass/results analysing prior/merge_sp_results_analyzing/inter_all_merge_sp_clear.csv',
                                    header = T)
inter_all_merge_sp_clear[inter_all_merge_sp_clear$N_type == 0,]$N_type = 'Control'

#### Data transformation
# t/ha transform to g/m2
inter_all_merge_sp_clear$yield_cut1_trans = (inter_all_merge_sp_clear$yield_cut1)*100
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% relocate(yield_cut1_trans,
                                                                 .after = yield_cut1)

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
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% relocate(frank_status_ij1,
                                                                 .after = rank_status_ij1)

inter_all_merge_sp_clear$log.aii = log10(inter_all_merge_sp_clear$aii)
inter_all_merge_sp_clear$log.aij = log10(inter_all_merge_sp_clear$aij)

#### get the abs value of lgfd
inter_all_merge_sp_clear$ablgfd = inter_all_merge_sp_clear$lgfd
inter_all_merge_sp_clear$ablgfd[inter_all_merge_sp_clear$ablgfd < 0] = inter_all_merge_sp_clear$ablgfd[inter_all_merge_sp_clear$ablgfd < 0]*-1

inter_all_merge_sp_clear$diff_nf= inter_all_merge_sp_clear$nd-inter_all_merge_sp_clear$ablgfd 

nrow(inter_all_merge_sp_clear)
str(inter_all_merge_sp_clear)

################# Species level #####################
#### r ####
source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
library(lme4)
library(lmerTest)
library(MuMIn)
unique(inter_all_merge_sp_clear$rank_status_i)
inter_all_merge_sp_clear_s = inter_all_merge_sp_clear %>%
  group_by(N_type, N_amount, P, K, NaMg, pH,
           fg_i, rank_status_i,
           plot, sp_bio_i) %>%
  summarise_at(vars('r_i', 'nd', 'fd',
                    'lgfd', 'ablgfd',
                    'a_sensitive_ratio',
                    'rij_ratio'),
               mean, na.rm = T)
unique(inter_all_merge_sp_clear_s$rank_status_i)

inter_all_merge_sp_clear_s$sqrt.r_i = sqrt(inter_all_merge_sp_clear_s$r_i)
inter_all_merge_sp_clear_s$fg_i = as.factor(inter_all_merge_sp_clear_s$fg_i)
inter_all_merge_sp_clear_s$rank_status_i = as.factor(inter_all_merge_sp_clear_s$rank_status_i)
plot(inter_all_merge_sp_clear_s$r_i)

##### Create a predict data frame ####
sp_name = unique(inter_all_merge_sp_clear_s$sp_bio_i)
all_pre = abcd_background
name_re = colnames(abcd_background)
colnames(abcd_background)[5] = 'sr_all'
name_re[5] = 'sr_all'
longu_background_1 = longu_background %>% select(name_re)
longl_background_1 = longl_background %>% select(name_re)
all_pre = rbind(abcd_background, longu_background_1, longl_background_1)

plot_name = unique(inter_all_merge_sp_clear_s$plot)
all_pre = all_pre %>% filter(plot %in% plot_name)
sp_o = as.data.frame(cbind(plot_name, matrix(nrow = 104, ncol = 49)))
colnames(sp_o) = c('plot','N_amount', 'N_type', 'P', sp_name)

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
all_pre_ablgfd = cbind(all_pre, sp_oc)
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
      ablgfd = NA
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
      ablgfd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                          inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$ablgfd
      a_sens_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                                  inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$a_sensitive_ratio
      rij_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                               inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$rij_ratio
    }
    all_pre_r[all_pre_r$plot == plot_1, sp_c[j]] = r
    all_pre_ND[all_pre_r$plot == plot_1, sp_c[j]] = nd
    all_pre_FD[all_pre_r$plot == plot_1, sp_c[j]] = fd
    all_pre_lgfd[all_pre_r$plot == plot_1, sp_c[j]] = lgfd
    all_pre_ablgfd[all_pre_r$plot == plot_1, sp_c[j]] = ablgfd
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
      ablgfd = NA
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
      ablgfd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                            inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$ablgfd
      a_sens_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                                  inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$a_sensitive_ratio
      rij_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                               inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$rij_ratio
    }
    all_pre_r[all_pre_r$plot == plot_1, sp_c[j]] = r
    all_pre_ND[all_pre_r$plot == plot_1, sp_c[j]] = nd
    all_pre_FD[all_pre_r$plot == plot_1, sp_c[j]] = fd
    all_pre_lgfd[all_pre_r$plot == plot_1, sp_c[j]] = lgfd
    all_pre_ablgfd[all_pre_r$plot == plot_1, sp_c[j]] = ablgfd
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
      ablgfd = NA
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
      ablgfd = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                          inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$ablgfd
      a_sens_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                                inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$a_sensitive_ratio
      rij_ratio = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                             inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$rij_ratio
    }
    all_pre_r[all_pre_r$plot == plot_1, sp_c[j]] = r
    all_pre_ND[all_pre_r$plot == plot_1, sp_c[j]] = nd
    all_pre_FD[all_pre_r$plot == plot_1, sp_c[j]] = fd
    all_pre_lgfd[all_pre_r$plot == plot_1, sp_c[j]] = lgfd
    all_pre_ablgfd[all_pre_r$plot == plot_1, sp_c[j]] = ablgfd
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
  #i = 20
  sp_name = colnames(all_pre_ra_m)[9+i]
  sp_trans = cbind(all_pre_ra_m[,c(1:9, 9+i)],
                   r = all_pre_r[,9+i],
                   nd = all_pre_ND[,9+i],
                   fd = all_pre_FD[,9+i],
                   ablgfd = all_pre_ablgfd[,9+i],
                   a_sens_ratio = all_pre_a_sens_ratio[,9+i],
                   r_ratio = all_pre_r_ratio[,9+i])
  
  sp_trans_c = sp_trans %>% filter(!is.na(r))
  dim_min = min(sp_trans_c$dim)

  sp_trans_base = sp_trans_c %>% filter(dim == dim_min) %>% filter(ph == max(ph))
  sp_trans_treat = sp_trans_c %>% filter(!(plot %in% sp_trans_base$plot))
  
  if (nrow(sp_trans_treat) > 1 & nrow(sp_trans_base) > 0) {
    sp_trans_base_1 = apply(sp_trans_base[,10:ncol(sp_trans_base)],
                            2, function(x) {as.numeric(x)})
    if (nrow(sp_trans_base) > 1) {
      sp_trans_base_m = colMeans(sp_trans_base_1)} else {
        sp_trans_base_m = sp_trans_base_1
      }
    sp_trans_treat_1 = apply(sp_trans_treat[,10:ncol(sp_trans_treat)],
                             2, function(x) {as.numeric(x)})
    sp_trans_treat_2 = cbind(species = sp_name,as.data.frame(
      t(apply(sp_trans_treat_1,
              1, function(x){log(x/sp_trans_base_m)}))))
    colnames(sp_trans_treat_2)[2] = 'ra'
    sp_all_logres = rbind(sp_trans_treat_2, sp_all_logres)} else {
      print(sp_name)
    } 
}

sp_all_logres = sp_all_logres %>% filter(!is.na(nd))
unique(sp_all_logres$species)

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

plot_model(mod_logres_reml, terms = 'fd', type = 'pred', show.data = T)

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
summary(mod_logres_ratio)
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
summary(mod_logres_ratio_reml)
plot_model(mod_logres_ratio, terms = 'r_ratio', type = 'pred',
           show.data = T)

plot_model(mod_logres_ratio, terms = 'a_sens_ratio', type = 'pred',
           show.data = T)

plot_model(mod_logres_ratio, terms = 'r', type = 'pred',
           show.data = T)

plot_model(mod_logres_ratio, terms = 'nd', type = 'pred',
           show.data = T)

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

ggsave('results analysing prior/Main_plot_202308/Fig.4_real_data.svg',
       plot = Fig.4_real_data, 
       width = 120, height = 40, dpi = 600, units = 'cm',
       limitsize = F)

## r predict
all_pre_r$N_amount = as.numeric(all_pre_r$N_amount)
all_pre_r_probability = all_pre_r
cofs_r_all = data.frame()
sp_name_c1 = c()
sp_name = unique(inter_all_merge_sp_clear_s$sp_bio_i)
### Partial predicted
for (i in 1:length(sp_name)) {
  #i = 8
  data_r_sp = inter_all_merge_sp_clear_s %>%
    filter(sp_bio_i == sp_name[i])
  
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
      x1 = all_pre_r %>% select(c(sp_name[i], 'N_amount', 'ph', 'P'))
      x = all_pre_r %>% select(c(sp_name[i], 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = predict(mod_1, x)
      x1[is.na(x1$r),]$r = r_pre
      
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      mod_1 = lm(r_i ~ N_amount + pH,
                 data = data_r_sp)
      x1 = all_pre_r %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_r %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      r_pre = predict(mod_1, x)
      x1[is.na(x1$r),]$r = r_pre
    }
    all_pre_r[,sp_name[i]] = x1$r
    
  } else if (length(unique(data_r_sp$N_amount)) > 1) {
    mod_1 = lm(r_i ~ N_amount + pH,
               data = data_r_sp)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x1 = all_pre_r %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_r %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      r_pre = predict(mod_1, x)
      x1[is.na(x1$r),]$r = r_pre
    }
    all_pre_r[,sp_name[i]] = x1$r
    
    cofs_1 = cbind(species = sp_name[i], cofs)
    cofs_r_all = rbind(cofs_r_all, cofs_1)
  } else {print(paste('not enough data for', i, sp_name[i], sep = ' '))
    sp_name_c1[i] = i}
  

}


sp_name_c1 = sp_name_c1[!is.na(sp_name_c1)]
sp_name_c = sp_name[-sp_name_c1]

all_pre_r_c = all_pre_r %>% select(c(colnames(all_pre_r)[1:9], sp_name_c))
save(all_pre_r_c,
     file = 'results analysing prior/数据分析_20221218/all_pre_r_c.rdata')
all_pre_ra_m_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:9], sp_name_c))

###### ND FD predict ######
all_pre_nd_focal = all_pre_ND
all_pre_fd_focal = all_pre_FD

### ND prediction based on focal species mean in the plot
all_pre_nd_focal$N_amount = as.numeric(all_pre_nd_focal$N_amount)
cofs_nd_focal_all = data.frame()
sp_name_c1 = c()

for (i in 1:length(sp_name)) {
  #i = 6
  data_nd_sp = inter_all_merge_sp_clear_s %>%
    filter(sp_bio_i == sp_name[i])
  
  if (length(unique(data_nd_sp$N_amount)) > 1 & length(unique(data_nd_sp$P)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH + P,
               data = data_nd_sp)
    
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['P1',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
      x1 = all_pre_nd_focal %>% select(c(sp_name[i], 'N_amount', 'ph', 'P'))
      x = all_pre_nd_focal %>% select(c(sp_name[i], 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$nd),]$nd = nd_pre
      
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      mod_1 = lm(nd ~ N_amount + pH,
                 data = data_nd_sp)
      x1 = all_pre_nd_focal %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_nd_focal %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$nd),]$nd = nd_pre
    }
    all_pre_nd_focal[,sp_name[i]] = x1$nd
    
  } else if (length(unique(data_nd_sp$N_amount)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH,
               data = data_nd_sp)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x1 = all_pre_nd_focal %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_nd_focal %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$nd),]$nd = nd_pre
    }
    all_pre_nd_focal[,sp_name[i]] = x1$nd
  } else {print(paste('not enough data for', i, sp_name[i], sep = ' '))
    sp_name_c1[i] = i}
  
  cofs_1 = cbind(species = sp_name[i], cofs)
  cofs_nd_focal_all = rbind(cofs_nd_focal_all, cofs_1)
}

sp_name_c1 = sp_name_c1[!is.na(sp_name_c1)]
sp_name_c = sp_name[-sp_name_c1]

### predicted nd ~ survivor in the plot
all_pre_nd_focal_c = all_pre_nd_focal %>% select(c(colnames(all_pre_nd_focal)[1:9],
                                                   sp_name_c))
save(all_pre_nd_focal_c,
     file = 'results analysing prior/数据分析_20221218/all_pre_nd_focal_c.rdata')
all_pre_ra_m_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:9], sp_name_c))

### FD prediction based on focal species mean in the plot
all_pre_FD = all_pre_fd_focal
all_pre_fd_focal$N_amount = as.numeric(all_pre_fd_focal$N_amount)
cofs_fd_focal_all = data.frame()
sp_name_c1 = c()

for (i in 1:length(sp_name)) {
  #i = 6
  data_fd_sp = inter_all_merge_sp_clear_s %>%
    filter(sp_bio_i == sp_name[i])
  
  if (length(unique(data_fd_sp$N_amount)) > 1 & length(unique(data_fd_sp$P)) > 1) {
    mod_1 = lm(fd ~ N_amount + pH + P,
               data = data_fd_sp)
    
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['P1',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
      x1 = all_pre_fd_focal %>% select(c(sp_name[i], 'N_amount', 'ph', 'P'))
      x = all_pre_fd_focal %>% select(c(sp_name[i], 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('fd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$fd),]$fd = nd_pre
      
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      mod_1 = lm(fd ~ N_amount + pH,
                 data = data_fd_sp)
      x1 = all_pre_fd_focal %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_fd_focal %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('fd','pH')
      colnames(x)[3] = 'pH'
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$fd),]$fd = nd_pre
    }
    all_pre_fd_focal[,sp_name[i]] = x1$fd
    
  } else if (length(unique(data_fd_sp$N_amount)) > 1) {
    mod_1 = lm(fd ~ N_amount + pH,
               data = data_fd_sp)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x1 = all_pre_fd_focal %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_fd_focal %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('fd','pH')
      colnames(x)[3] = 'pH'
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$fd),]$fd = nd_pre
    }
    all_pre_fd_focal[,sp_name[i]] = x1$fd
  } else {print(paste('not enough data for', i, sp_name[i], sep = ' '))
    sp_name_c1[i] = i}
  
  cofs_1 = cbind(species = sp_name[i], cofs)
  cofs_fd_focal_all = rbind(cofs_fd_focal_all, cofs_1)
}

sp_name_c1 = sp_name_c1[!is.na(sp_name_c1)]
sp_name_c = sp_name[-sp_name_c1]

all_pre_fd_focal_c = all_pre_fd_focal %>% select(c(colnames(all_pre_fd_focal)[1:9],
                                                   sp_name_c))
save(all_pre_fd_focal_c,
     file = 'results analysing prior/数据分析_20221218/all_pre_fd_focal_c.rdata')
all_pre_ra_m_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:9], sp_name_c))


### ablgfd prediction based on focal species mean in the plot
all_pre_ablgfd_focal = all_pre_ablgfd
all_pre_ablgfd_focal$N_amount = as.numeric(all_pre_ablgfd_focal$N_amount)
cofs_ablgfd_focal_all = data.frame()
sp_name_c1 = c()

for (i in 1:length(sp_name)) {
  #i = 6
  data_ablgfd_sp = inter_all_merge_sp_clear_s %>%
    filter(sp_bio_i == sp_name[i])
  
  if (length(unique(data_ablgfd_sp$N_amount)) > 1 & length(unique(data_ablgfd_sp$P)) > 1) {
    mod_1 = lm(ablgfd ~ N_amount + pH + P,
               data = data_ablgfd_sp)
    
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['P1',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
      x1 = all_pre_ablgfd_focal %>% select(c(sp_name[i], 'N_amount', 'ph', 'P'))
      x = all_pre_ablgfd_focal %>% select(c(sp_name[i], 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('ablgfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$ablgfd),]$ablgfd = nd_pre
      
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      mod_1 = lm(ablgfd ~ N_amount + pH,
                 data = data_ablgfd_sp)
      x1 = all_pre_ablgfd_focal %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_ablgfd_focal %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('ablgfd','pH')
      colnames(x)[3] = 'pH'
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$ablgfd),]$ablgfd = nd_pre
    }
    all_pre_ablgfd_focal[,sp_name[i]] = x1$ablgfd
    
  } else if (length(unique(data_ablgfd_sp$N_amount)) > 1) {
    mod_1 = lm(ablgfd ~ N_amount + pH,
               data = data_ablgfd_sp)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x1 = all_pre_ablgfd_focal %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_ablgfd_focal %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('ablgfd','pH')
      colnames(x)[3] = 'pH'
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$ablgfd),]$ablgfd = nd_pre
    }
    all_pre_ablgfd_focal[,sp_name[i]] = x1$ablgfd
  } else {print(paste('not enough data for', i, sp_name[i], sep = ' '))
    sp_name_c1[i] = i}
  
  cofs_1 = cbind(species = sp_name[i], cofs)
  cofs_ablgfd_focal_all = rbind(cofs_ablgfd_focal_all, cofs_1)
}

sp_name_c1 = sp_name_c1[!is.na(sp_name_c1)]
sp_name_c = sp_name[-sp_name_c1]

all_pre_ablgfd_focal_c = all_pre_ablgfd_focal %>% select(c(colnames(all_pre_ablgfd_focal)[1:9],
                                                   sp_name_c))
save(all_pre_ablgfd_focal_c,
     file = 'results analysing prior/数据分析_20221218/all_pre_ablgfd_focal_c.rdata')
all_pre_ra_m_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:9], sp_name_c))


###### r ratio prediction based on focal species mean in the plot ###### 
all_pre_r_ratio_focal = all_pre_r_ratio
all_pre_r_ratio_focal$N_amount = as.numeric(all_pre_r_ratio_focal$N_amount)
cofs_r_ratio_focal_all = data.frame()
sp_name_c1 = c()

for (i in 1:length(sp_name)) {
  #i = 6
  data_r_ratio_sp = inter_all_merge_sp_clear_s %>%
    filter(sp_bio_i == sp_name[i])
  
  if (length(unique(data_r_ratio_sp$N_amount)) > 1 & length(unique(data_r_ratio_sp$P)) > 1) {
    mod_1 = lm(rij_ratio ~ N_amount + pH + P,
               data = data_r_ratio_sp)
    
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['P1',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
      x1 = all_pre_r_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph', 'P'))
      x = all_pre_r_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('r_ratio','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$r_ratio),]$r_ratio = nd_pre
      
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      mod_1 = lm(rij_ratio ~ N_amount + pH,
                 data = data_r_ratio_sp)
      x1 = all_pre_r_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_r_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('r_ratio','pH')
      colnames(x)[3] = 'pH'
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$r_ratio),]$r_ratio = nd_pre
    }
    all_pre_r_ratio_focal[,sp_name[i]] = x1$r_ratio
    
  } else if (length(unique(data_r_ratio_sp$N_amount)) > 1) {
    mod_1 = lm(rij_ratio ~ N_amount + pH,
               data = data_r_ratio_sp)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x1 = all_pre_r_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_r_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('r_ratio','pH')
      colnames(x)[3] = 'pH'
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$r_ratio),]$r_ratio = nd_pre
    }
    all_pre_r_ratio_focal[,sp_name[i]] = x1$r_ratio
  } else {print(paste('not enough data for', i, sp_name[i], sep = ' '))
    sp_name_c1[i] = i}
  
  cofs_1 = cbind(species = sp_name[i], cofs)
  cofs_r_ratio_focal_all = rbind(cofs_r_ratio_focal_all, cofs_1)
}

sp_name_c1 = sp_name_c1[!is.na(sp_name_c1)]
sp_name_c = sp_name[-sp_name_c1]

all_pre_r_ratio_focal_c = all_pre_r_ratio_focal %>%
                          select(c(colnames(all_pre_r_ratio_focal)[1:9],
                                                   sp_name_c))
save(all_pre_r_ratio_focal_c,
     file = 'results analysing prior/数据分析_20221218/all_pre_r_ratio_focal_c.rdata')
all_pre_ra_m_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:9], sp_name_c))

### a_sens ratio prediction based on focal species mean in the plot
all_pre_a_sens_ratio_focal = all_pre_a_sens_ratio
all_pre_a_sens_ratio_focal$N_amount = as.numeric(all_pre_a_sens_ratio_focal$N_amount)
cofs_a_sens_ratio_focal_all = data.frame()
sp_name_c1 = c()

for (i in 1:length(sp_name)) {
  #i = 6
  data_a_sens_ratio_sp = inter_all_merge_sp_clear_s %>%
    filter(sp_bio_i == sp_name[i])
  
  if (length(unique(data_a_sens_ratio_sp$N_amount)) > 1 & length(unique(data_a_sens_ratio_sp$P)) > 1) {
    mod_1 = lm(a_sensitive_ratio ~ N_amount + pH + P,
               data = data_a_sens_ratio_sp)
    
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    p_p = cofs['P1',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph) & !is.na(p_p)) {
      x1 = all_pre_a_sens_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph', 'P'))
      x = all_pre_a_sens_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('a_sens_ratio','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$a_sens_ratio),]$a_sens_ratio = nd_pre
      
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      mod_1 = lm(a_sensitive_ratio ~ N_amount + pH,
                 data = data_a_sens_ratio_sp)
      x1 = all_pre_a_sens_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_a_sens_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('a_sens_ratio','pH')
      colnames(x)[3] = 'pH'
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$a_sens_ratio),]$a_sens_ratio = nd_pre
    }
    all_pre_a_sens_ratio_focal[,sp_name[i]] = x1$a_sens_ratio
    
  } else if (length(unique(data_a_sens_ratio_sp$N_amount)) > 1) {
    mod_1 = lm(a_sensitive_ratio ~ N_amount + pH,
               data = data_a_sens_ratio_sp)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_ph)) {
      x1 = all_pre_a_sens_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph'))
      x = all_pre_a_sens_ratio_focal %>% select(c(sp_name[i], 'N_amount', 'ph')) %>% 
        filter(is.na(.data[[sp_name[i]]]))
      colnames(x1)[c(1,3)] = c('a_sens_ratio','pH')
      colnames(x)[3] = 'pH'
      nd_pre = predict(mod_1, x)
      x1[is.na(x1$a_sens_ratio),]$a_sens_ratio = nd_pre
    }
    all_pre_a_sens_ratio_focal[,sp_name[i]] = x1$a_sens_ratio
  } else {print(paste('not enough data for', i, sp_name[i], sep = ' '))
    sp_name_c1[i] = i}
  
  cofs_1 = cbind(species = sp_name[i], cofs)
  cofs_a_sens_ratio_focal_all = rbind(cofs_a_sens_ratio_focal_all, cofs_1)
}

sp_name_c1 = sp_name_c1[!is.na(sp_name_c1)]
sp_name_c = sp_name[-sp_name_c1]

all_pre_a_sens_ratio_focal_c = all_pre_a_sens_ratio_focal %>%
  select(c(colnames(all_pre_a_sens_ratio_focal)[1:9],
           sp_name_c))
save(all_pre_a_sens_ratio_focal_c,
     file = 'results analysing prior/数据分析_20221218/all_pre_a_sens_ratio_focal_c.rdata')
all_pre_ra_m_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:9], sp_name_c))

##### Analyse log response ratio using all data ######
sp_all_logres_pre = data.frame()
all_pre_ra_m_c[is.na(all_pre_ra_m_c)] = 0
for (i in 1:(ncol(all_pre_ra_m_c)-9)) {
  #i = 35
  sp_name = colnames(all_pre_ra_m_c)[9+i]
  sp_trans = cbind(all_pre_ra_m_c[,c(1:9, 9+i)],
                   r = all_pre_r_c[,9+i],
                   nd = all_pre_nd_focal_c[,9+i],
                   fd = all_pre_fd_focal_c[,9+i],
                   ablgfd = all_pre_ablgfd_focal_c[,9+i],
                   a_sens_ratio = all_pre_a_sens_ratio_focal_c[,9+i],
                   r_ratio = all_pre_r_ratio_focal_c[,9+i])
  
  dim_min = min(sp_trans$dim)
  
  sp_trans_base = sp_trans %>% filter(dim == dim_min) %>% filter(ph == max(ph))
  sp_trans_treat = sp_trans %>% filter(!(plot %in% sp_trans_base$plot))
  
  if (nrow(sp_trans_treat) > 1 & nrow(sp_trans_base) > 0) {
    sp_trans_base_1 = apply(sp_trans_base[,10:ncol(sp_trans_base)],
                            2, function(x) {as.numeric(x)})
    if (nrow(sp_trans_base) > 1) {
      sp_trans_base_m = colMeans(sp_trans_base_1)} else {
        sp_trans_base_m = sp_trans_base_1
      }
    sp_trans_treat_1 = apply(sp_trans_treat[,10:ncol(sp_trans_treat)],
                             2, function(x) {as.numeric(x)})
    sp_trans_treat_2 = cbind(sp_trans_treat[,1:9], species = sp_name, as.data.frame(
      t(apply(sp_trans_treat_1,
              1, function(x){((x-sp_trans_base_m))})))) ### relative change rates
    colnames(sp_trans_treat_2)[11] = 'ra'
    sp_all_logres_pre = rbind(sp_trans_treat_2, sp_all_logres_pre)} else {
      print(sp_name)
    } 
}

sp_all_logres_pre = sp_all_logres_pre %>% filter(!is.na(a_sens_ratio))
sp_all_logres_pre$family = NA
sp_all_logres_pre$fg = NA
sp_all_logres_pre[sp_all_logres_pre$species %in% Grass,]$fg = 'Grass'
sp_all_logres_pre[sp_all_logres_pre$species %in% Legume,]$fg = 'Legume'
sp_all_logres_pre[sp_all_logres_pre$species %in% Forb,]$fg = 'Forb'

save(sp_all_logres_pre,
     file = 'results analysing prior/SEM/sp_all_logres_pre.rdata')

#### ra ~ r+nd+fd ##########
mod_logres = lm(ra ~ r+nd+fd, data = sp_all_logres_pre)

mod_logres_ml = lmer(ra ~ r+nd+fd+(1|species), data = sp_all_logres_pre, 
                     REML = F)
anova(mod_logres_ml, mod_logres)
mod_logres_reml = lmer(ra ~ r+nd+fd+(1|species), data = sp_all_logres_pre, 
                       REML = T)
summary(mod_logres_reml)

mod_logres_reml_2 = lmer(ra ~ r+nd+fd+r:nd+nd:fd+r:fd+(1|species), data = sp_all_logres_pre, 
                       REML = T)
summary(mod_logres_reml_2)
anova(mod_logres_reml, mod_logres_reml_2)

plot_model(mod_logres_reml_2, type = 'pred', terms = 'r',
           show.data = T)
plot_model(mod_logres_reml_2, type = 'pred', terms = 'nd',
           show.data = T)
plot_model(mod_logres_reml_2, type = 'pred', terms = 'fd',
           show.data = T)

par(mfrow = c(2,2))
plot(fitted(mod_logres_reml),
     resid(mod_logres_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_logres_reml))
qqnorm(resid(mod_logres_reml))
performance::check_model(mod_logres_reml)
summary(mod_logres_reml)
r.squaredGLMM(mod_logres_reml)
max(sp_all_logres_pre$fd)
min(sp_all_logres_pre$fd)

max(sp_all_logres_pre$nd)
min(sp_all_logres_pre$nd)

v = c(-2.5, 0, 2.5, 5, 7.5, 10)
pre_mod_logres_fd = as.data.frame(ggpredict(mod_logres_reml,
                                            terms=c("fd[v]"),
                                            type = 'fixed'))
colnames(pre_mod_logres_fd)[1] = 'fd'
pre_mod_logres_fd$fd = as.numeric(as.character(pre_mod_logres_fd$fd))

z = c()
pre_mod_logres_nd = as.data.frame(ggpredict(mod_logres_reml,
                                            terms=c("nd[v]"),
                                            type = 'fixed'))
colnames(pre_mod_logres_nd)[1] = 'nd'
pre_mod_logres_nd$nd = as.numeric(as.character(pre_mod_logres_nd$nd))

w = c(-5, -4, -2, 0, 2)
pre_mod_logres_r = as.data.frame(ggpredict(mod_logres_reml,
                                            terms=c("r[w]"),
                                            type = 'fixed'))
colnames(pre_mod_logres_r)[1] = 'r'
pre_mod_logres_r$r = as.numeric(as.character(pre_mod_logres_r$r))

pre_res_ra_fd = ggplot() +
#  ggtitle('all data_r+nd+fd')+
  #geom_rug(sides = "b", size = 1) +
  geom_point(data = sp_all_logres_pre, aes(x = fd, y = ra,
                                           color = fg),
             size = 4,
             alpha = 0.5)+
  geom_ribbon(data = pre_mod_logres_fd, aes(x = fd,
                                            y = predicted,
                                            ymin = conf.low,
                                            ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_logres_fd, 
            aes(x = fd,
                y = predicted), size = 2)+
  labs(x = expression(Delta*'fd'), y = expression(Delta*'ra'))+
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

pre_res_ra_nd = ggplot() +
 # ggtitle('all data')+
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_mod_logres_nd, aes(x = nd,
                                            y = predicted,
                                            ymin = conf.low,
                                            ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_logres_nd, 
            aes(x = nd,
                y = predicted), size = 2)+
  labs(x = 'log(nd_ratio)', y = 'log(ra_ratio)')+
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

pre_res_ra_r = ggplot() +
  #ggtitle('all data_r+nd+fd') +
  #geom_rug(sides = "b", size = 1) +
  geom_point(data = sp_all_logres_pre, aes(x = r, y = ra,
                                           color = fg),
             size = 4,
             alpha = 0.5)+
  geom_ribbon(data = pre_mod_logres_r, aes(x = r,
                                            y = predicted,
                                            ymin = conf.low,
                                            ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_logres_r, 
            aes(x = r,
                y = predicted), size = 2)+
  labs(x = expression(Delta*'r'), y = expression(Delta*'ra'))+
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
library(car)
mod_logres_ratio = lm(ra ~ r+nd+r_ratio+a_sens_ratio,
                      data = sp_all_logres_pre)
summary(mod_logres_ratio)
mod_logres_ratio_ml = lmer(ra ~ r+nd+r_ratio+a_sens_ratio+(1|species),
                           data = sp_all_logres_pre, 
                           REML = F)

anova(mod_logres_ratio_ml, mod_logres_ratio)

mod_logres_ratio_reml = lmer(ra ~ r+nd+r_ratio+a_sens_ratio+(1|species),
                             data = sp_all_logres_pre, 
                             REML = T)

par(mfrow = c(2,2))
plot(fitted(mod_logres_ratio_reml),
     resid(mod_logres_ratio_reml, type = "pearson"),
     col = "blue")
hist(resid(mod_logres_ratio_reml))
qqnorm(resid(mod_logres_ratio_reml))
performance::check_model(mod_logres_ratio_reml)
summary(mod_logres_ratio_reml)
min(sp_all_logres_pre$r_ratio)
min(sp_all_logres_pre$a_sens_ratio)
v = c(-2, -1.5, 0.1, 0.5, 1, 1.5, 2)
pre_mod_logres_r_ratio_ratio = as.data.frame(ggpredict(mod_logres_ratio_reml,
                                                 terms=c("r_ratio[v]"),
                                                 type = 'fixed'))
colnames(pre_mod_logres_r_ratio_ratio)[1] = 'r_ratio_ratio'
pre_mod_logres_r_ratio_ratio$r_ratio_ratio = as.numeric(as.character(pre_mod_logres_r_ratio_ratio$r_ratio_ratio))

pre_mod_logres_a_sens_ratio = as.data.frame(ggpredict(mod_logres_ratio_reml,
                                                      terms=c("a_sens_ratio[v]"),
                                                      type = 'fixed'))
colnames(pre_mod_logres_a_sens_ratio)[1] = 'a_sens_ratio'
pre_mod_logres_a_sens_ratio$a_sens_ratio = as.numeric(as.character(pre_mod_logres_a_sens_ratio$a_sens_ratio))

v = c(-2, -1.5, 0.1, 0.5, 1, 1.5, 2)
pre_mod_logres_r_ratio = as.data.frame(ggpredict(mod_logres_ratio_reml,
                                                       terms=c("r[v]"),
                                                       type = 'fixed'))
colnames(pre_mod_logres_r_ratio)[1] = 'r'
pre_mod_logres_r_ratio$r_ratio = as.numeric(as.character(pre_mod_logres_r_ratio$r))

pre_res_ra_r_ratio_ratio = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_mod_logres_r_ratio_ratio,
              aes(x = r_ratio_ratio,
                  y = predicted,
                  ymin = conf.low,
                  ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_logres_r_ratio_ratio, 
            aes(x = r_ratio_ratio,
                y = predicted), size = 2)+
  labs(x = 'log(r_ratio_ratio)', y = 'log(ra_ratio)')+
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

pre_res_ra_r_ratio = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  ggtitle('all data_r+nd+r_ratio+a_sens_ratio')+
  geom_ribbon(data = pre_mod_logres_r_ratio,
              aes(x = r,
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

library(ggpubr)

Fig.4_all_data = ggarrange(pre_res_ra_r, pre_res_ra_nd,pre_res_ra_fd,
                            pre_res_ra_r_ratio, pre_res_ra_r_ratio_ratio,
                            pre_res_ra_a_sens_ratio,
                            nrow = 2, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                           'd)', 'e)', 'f)'),
                            font.label = list(size = 70, face = "plain",
                                              color ="black"))

ggsave('results analysing prior/Main_plot/Fig.4_all_data.svg',
       plot = Fig.4_all_data, 
       width = 160, height = 80, dpi = 600, units = 'cm',
       limitsize = F)



##### Analyse presence/absence using all data
all_pre_ab_c = all_pre_ab %>% select(colnames(all_pre_ab)[1:9],
                                     sp_name_c)
sp_all_01 = data.frame()
for (i in 1:(ncol(all_pre_ra_m_c)-9)) {
    #i = 32
    sp_name = colnames(all_pre_ra_m_c)[9+i]
    sp_trans = cbind(all_pre_ab_c[,c(1:9, 9+i)],
                   r = all_pre_r_c[,9+i],
                   nd = all_pre_nd_focal_c[,9+i],
                   fd = all_pre_fd_focal_c[,9+i],
                   ablgfd = all_pre_ablgfd_focal_c[,9+i],
                   a_sens_ratio = all_pre_a_sens_ratio_focal_c[,9+i],
                   r_ratio = all_pre_r_ratio_focal_c[,9+i])
    sp_trans_treat_2 = cbind(species = sp_name, sp_trans)
    colnames(sp_trans_treat_2)[11] = 'survivor'
    sp_all_01 = rbind(sp_trans_treat_2, sp_all_01)
}

sp_all_01[,11:17] = apply(sp_all_01[,11:17], 2, function(x){as.numeric(x)})
str(sp_all_01)
sp_all_01$fg = NA
sp_all_01[sp_all_01$species %in% Grass,]$fg = 'Grass'
sp_all_01[sp_all_01$species %in% Legume,]$fg = 'Legume'
sp_all_01[sp_all_01$species %in% Forb,]$fg = 'Forb'

save(sp_all_01,
     file = 'results analysing prior/SEM/sp_all_01.rdata')
save(sp_all_01,
     file = 'results analysing prior/Plot_code_2023_11/sp_all_01.rdata')

#### survivor ~ r+nd+fd ##########
load("D:/R projects/Park Grass/results analysing prior/Plot_code_2023_11/sp_all_01.rdata")
mod_01 = glm(survivor ~ r+nd+fd, family = binomial(link = 'logit'),
             data = sp_all_01)

mod_01_ml = glmer(survivor ~ r+nd+fd+(1|species), data = sp_all_01, 
                  family = binomial(link = 'logit'))
anova(mod_01_ml, mod_01)

par(mfrow = c(2,2))
plot(fitted(mod_01_ml),
     resid(mod_01_ml, type = "pearson"),
     col = "blue")
hist(resid(mod_01_ml))
qqnorm(resid(mod_01_ml))
performance::check_model(mod_01_ml)
summary(mod_01_ml)
r.squaredGLMM(mod_01_ml)
plot_model(mod_01_ml, type = 'pred', terms = 'r')
max(sp_all_01$r)
min(sp_all_01$r)
v = seq(-1, 4.5, 0.5)
pre_mod_01_r = as.data.frame(ggpredict(mod_01_ml,
                                                 terms=c("r[v]"),
                                                 type = 'fixed'))
colnames(pre_mod_01_r)[1] = 'r'
pre_mod_01_r$r = as.numeric(as.character(pre_mod_01_r$r))

pre_01_r = ggplot() +
  #ggtitle('all data_r+nd+fd') +
  #geom_rug(sides = "b", size = 1) +
  geom_point(data = sp_all_01, aes(x = r, y = survivor,
                                           color = fg),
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

ggsave('results analysing prior/Main_plot/Fig4_all_data_01.svg',
       plot = pre_res_ra_r, 
       width = 80, height = 80, dpi = 600, units = 'cm',
       limitsize = F)

#### ra ~ nd+r_ratio+a_sens_ratio ##########
library(car)
mod_01_ratio = lm(ra ~ r+nd+r_ratio+a_sens_ratio,
                      data = sp_all_01)
summary(mod_01_ratio)
mod_01_ratio_ml = lmer(ra ~ r+nd+r_ratio+a_sens_ratio+(1|species),
                           data = sp_all_01, 
                           REML = T)

anova(mod_01_ratio_ml, mod_01_ratio)

mod_01_ratio_ml = lmer(ra ~ r+nd+r_ratio+a_sens_ratio+(1|species),
                             data = sp_all_01, 
                             REML = T)

par(mfrow = c(2,2))
plot(fitted(mod_01_ratio_ml),
     resid(mod_01_ratio_ml, type = "pearson"),
     col = "blue")
hist(resid(mod_01_ratio_ml))
qqnorm(resid(mod_01_ratio_ml))
performance::check_model(mod_01_ratio_ml)
summary(mod_01_ratio_ml)
min(sp_all_01$r_ratio)
min(sp_all_01$a_sens_ratio)
v = c(-2, -1.5, 0.1, 0.5, 1, 1.5, 2)
pre_mod_01_r_ratio_ratio = as.data.frame(ggpredict(mod_01_ratio_ml,
                                                       terms=c("r_ratio[v]"),
                                                       type = 'fixed'))
colnames(pre_mod_01_r_ratio_ratio)[1] = 'r_ratio_ratio'
pre_mod_01_r_ratio_ratio$r_ratio_ratio = as.numeric(as.character(pre_mod_01_r_ratio_ratio$r_ratio_ratio))

pre_mod_01_a_sens_ratio = as.data.frame(ggpredict(mod_01_ratio_ml,
                                                      terms=c("a_sens_ratio[v]"),
                                                      type = 'fixed'))
colnames(pre_mod_01_a_sens_ratio)[1] = 'a_sens_ratio'
pre_mod_01_a_sens_ratio$a_sens_ratio = as.numeric(as.character(pre_mod_01_a_sens_ratio$a_sens_ratio))

v = c(-2, -1.5, 0.1, 0.5, 1, 1.5, 2)
pre_mod_01_r_ratio = as.data.frame(ggpredict(mod_01_ratio_ml,
                                                 terms=c("r[v]"),
                                                 type = 'fixed'))
colnames(pre_mod_01_r_ratio)[1] = 'r'
pre_mod_01_r_ratio$r_ratio = as.numeric(as.character(pre_mod_01_r_ratio$r))

pre_res_ra_r_ratio_ratio = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  geom_ribbon(data = pre_mod_01_r_ratio_ratio,
              aes(x = r_ratio_ratio,
                  y = predicted,
                  ymin = conf.low,
                  ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_01_r_ratio_ratio, 
            aes(x = r_ratio_ratio,
                y = predicted), size = 2)+
  labs(x = 'log(r_ratio_ratio)', y = 'log(ra_ratio)')+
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
  geom_ribbon(data = pre_mod_01_a_sens_ratio,
              aes(x = a_sens_ratio,
                  y = predicted,
                  ymin = conf.low,
                  ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_01_a_sens_ratio, 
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

pre_res_ra_r_ratio = ggplot() +
  #geom_rug(sides = "b", size = 1) +
  ggtitle('all data_r+nd+r_ratio+a_sens_ratio')+
  geom_ribbon(data = pre_mod_01_r_ratio,
              aes(x = r,
                  y = predicted,
                  ymin = conf.low,
                  ymax = conf.high),
              alpha = .15) +
  geom_line(data = pre_mod_01_r_ratio, 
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

library(ggpubr)

Fig.4_all_data = ggarrange(pre_res_ra_r, pre_res_ra_fd, pre_01_r,
                           nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'
                           ),
                           font.label = list(size = 70,
                                             face = "plain",
                                             color ="black"))

ggsave('results analysing prior/Main_plot_202309/Fig.4_all_data.svg',
       plot = Fig.4_all_data, 
       width = 160, height = 40, dpi = 600, units = 'cm',
       limitsize = F)

############ SEM ##############


