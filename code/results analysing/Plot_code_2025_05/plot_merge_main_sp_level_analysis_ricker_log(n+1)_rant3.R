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
library(svglite)
library(minpack.lm)

#### Get the background data
source("D:/R projects/Park_Grass_new_clear/code/data preparation/data prepa wzy/data preparation for abcd_sp_rare_fg.R")
source("D:/R projects/Park_Grass_new_clear/code/data preparation/data prepa wzy/data preparation for longul_sp_rare_fg.R")


#### load data derived from best model: ricker_log
setwd("D:/R projects/Park_Grass_new_clear")
load("code/model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_rant.rdata")
load("code/model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_rant.rdata")


inter_all_merge_justclear$plot_sp_pair = paste(inter_all_merge_justclear$plot,
                                              inter_all_merge_justclear$sp_bio_pair,
                                              sep = '_')

#### Data transformation
# t/ha transform to g/m2
inter_all_merge_justclear$N_type = factor(inter_all_merge_justclear$N_type)
inter_all_merge_justclear$P = as.factor(inter_all_merge_justclear$P)
inter_all_merge_justclear$K = as.factor(inter_all_merge_justclear$K)
inter_all_merge_justclear$NaMg = as.factor(inter_all_merge_justclear$NaMg)
inter_all_merge_justclear$ffg_ij1 = factor(inter_all_merge_justclear$fg_ij1,
                                          levels=c("Grass-Grass",
                                                   "Grass-Forb",
                                                   "Grass-Legume",
                                                   "Forb-Grass",
                                                   "Forb-Forb",
                                                   "Forb-Legume",
                                                   "Legume-Grass",
                                                   "Legume-Forb",
                                                   "Legume-Legume"))
inter_all_merge_justclear = inter_all_merge_justclear %>% relocate(ffg_ij1, .after = fg_ij1)

inter_all_merge_justclear$fg_ji1 = inter_all_merge_justclear$fg_ij1
inter_all_merge_justclear[inter_all_merge_justclear$fg_ij1 == 'Forb_Grass',]$fg_ji1 = 'Grass_Forb'
inter_all_merge_justclear[inter_all_merge_justclear$fg_ij1 == 'Legume_Forb',]$fg_ji1 = 'Forb_Legume'
inter_all_merge_justclear[inter_all_merge_justclear$fg_ij1 == 'Legume_Grass',]$fg_ji1 = 'Grass_Legume'
inter_all_merge_justclear[inter_all_merge_justclear$fg_ij1 == 'Grass_Forb',]$fg_ji1 = 'Forb_Grass'
inter_all_merge_justclear[inter_all_merge_justclear$fg_ij1 == 'Forb_Legume',]$fg_ji1 = 'Legume_Forb'
inter_all_merge_justclear[inter_all_merge_justclear$fg_ij1 == 'Grass_Legume',]$fg_ji1 = 'Legume_Grass'

inter_all_merge_justclear$ffg_ji1 = factor(inter_all_merge_justclear$fg_ji1,
                                          levels=c("Grass-Grass",
                                                   "Grass-Forb",
                                                   "Grass-Legume",
                                                   "Forb-Grass",
                                                   "Forb-Forb",
                                                   "Forb-Legume",
                                                   "Legume-Grass",
                                                   "Legume-Forb",
                                                   "Legume-Legume"))

inter_all_merge_justclear = inter_all_merge_justclear %>% relocate(ffg_ji1, .after = fg_ji1)

inter_all_merge_justclear$ffg_ij2 = factor(inter_all_merge_justclear$fg_ij2,
                                          levels=c("Grass-Grass",
                                                   "Grass-Forb",
                                                   "Grass-Legume",
                                                   "Forb-Forb",
                                                   "Forb-Legume",
                                                   "Legume-Legume"))
inter_all_merge_justclear = inter_all_merge_justclear %>% relocate(ffg_ij2, .after = fg_ij2)
inter_all_merge_justclear$log.aii = log10(inter_all_merge_justclear$aii)
inter_all_merge_justclear$log.aij = log10(inter_all_merge_justclear$aij)

#### get the abs value of lgfd
inter_all_merge_justclear$lgfd = log10(inter_all_merge_justclear$fd)
inter_all_merge_justclear$ablgfd = abs(inter_all_merge_justclear$lgfd)
inter_all_merge_justclear$diff_nf= inter_all_merge_justclear$nd-inter_all_merge_justclear$ablgfd 

nrow(inter_all_merge_justclear)
str(inter_all_merge_justclear)

################# Species level #####################
### r
source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
library(lme4)
library(lmerTest)
library(MuMIn)
str(inter_all_merge_justclear)
colnames(inter_all_merge_justclear)


inter_all_merge_justclear$yield_cut1 = round(inter_all_merge_justclear$yield_cut1,
                                             5)
inter_all_merge_justclear$pH = round(inter_all_merge_justclear$pH,
                                             2) 

background_data = inter_all_merge_justclear %>%
  group_by(plot) %>%
  summarise_at(vars("dim",  "pH",
                    "treat",  "sr"),
               unique)

inter_all_merge_justclear_s = inter_all_merge_justclear %>%
  group_by(plot,N_type, N_amount, P, fg_i, sp_bio_i) %>%
  summarise_at(vars('r_i', 'r_i_withran', 'nd', 'fd',
                    'lgfd', 'ablgfd',
                    'a_sensitive_ratio',
                    'rij_ratio'),
               mean, na.rm = T) %>% left_join(background_data,
                                              by = 'plot')

inter_all_merge_justclear_s$sqrt.r_i = sqrt(inter_all_merge_justclear_s$r_i)
inter_all_merge_justclear_s$fg_i = as.factor(inter_all_merge_justclear_s$fg_i)
plot(inter_all_merge_justclear_s$r_i)

#### Create a predict data frame ####
sp_names = unique(inter_all_merge_justclear_s$sp_bio_i)
all_pre = background_data

plot_name = unique(inter_all_merge_justclear_s$plot)
setdiff(plot_name, all_pre$plot)
setdiff(all_pre$plot, plot_name)
all_pre = all_pre %>% filter(plot %in% plot_name)
sp_o = as.data.frame(cbind(plot_name,
                           matrix(nrow = length(plot_name),
                                  ncol = length(sp_names)+3)))
colnames(sp_o) = c('plot','N_amount', 'N_type', 'P', sp_names)

for (i in 1:length(plot_name)) {
  #i = 77
  plot_c = plot_name[i]
  back = inter_all_merge_justclear_s %>% filter(plot == plot_c)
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
all_pre_r_rant = cbind(all_pre, sp_oc)
all_pre_ND = cbind(all_pre, sp_oc)
all_pre_FD = cbind(all_pre, sp_oc)
all_pre_lgfd = cbind(all_pre, sp_oc)
all_pre_ablgfd = cbind(all_pre, sp_oc)
all_pre_a_sens_ratio = cbind(all_pre, sp_oc)
all_pre_r_ratio = cbind(all_pre, sp_oc)
all_pre_loss_all = cbind(all_pre, sp_oc)
all_pre_loss_obs_all = cbind(all_pre, sp_oc)
all_pre_loss_end = cbind(all_pre, sp_oc)

## Recent
for (i in c(1:length(all_abcd_sp_withfym))) {
  #i = 1
  trans_raw_0 = all0_abcd_sp[[i]] %>% filter(year %in% c(1991:2000)) %>% 
    as_tibble()
  trans_raw = all_abcd_sp[[i]] %>% filter(year %in% c(1991:2000)) %>% 
    as_tibble()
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
  rare_raw_position = grep('.+\\.rare', colnames(trans_raw))
  rare_end_position = grep('.+\\.rare', colnames(trans_end))
  
  for (j in 1:length(sp_c)) {
    if (nrow(inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                        inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]) == 0) {
      r = NA
      r_rant = NA
      nd = NA
      fd = NA
      lgfd = NA
      ablgfd = NA
      a_sens_ratio = NA
      rij_ratio =NA
    } else {
      r = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                       inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$r_i
      r_rant = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                            inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$r_i_withran
      nd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                        inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$nd
      fd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                        inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$fd
      lgfd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                          inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$lgfd
      ablgfd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                            inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$ablgfd
      a_sens_ratio = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                                  inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$a_sensitive_ratio
      rij_ratio = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                               inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$rij_ratio
    }
    all_pre_r[all_pre_r$plot == plot_1, sp_c[j]] = r[1]
    all_pre_r_rant[all_pre_r_rant$plot == plot_1, sp_c[j]] = r_rant[1]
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
    trans_raw_0 = cbind(trans_raw_0, trans_raw[,rare_raw_position])
  }
  if (length(rare_end_position) > 0) {
    trans0_end = cbind(trans0_end, trans_end[,rare_end_position])
  }
  
  for (k in 1:length(sp_c0)) {
    sp0 = sp_c0[k]
    ra_m0 = trans0[1,sp0]
    ra_e0 = trans0_end[1,sp0] 
    loss_all = length(which((trans_raw_0 %>% pull(sp0)) == 0))/nrow(trans_raw_0)
    n_obs = nrow(trans_raw_0)
    loss_end = length(which((trans_raw_0 %>% filter(year == 2000) 
                            %>% pull(sp0)) == 0))/nrow(trans_raw_0 %>% 
                                                         filter(year == 2000))
    
    if (sp0 %in% colnames(all_pre_ra_m) & sp0 %in% sp_c){
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0
      all_pre_loss_all[all_pre_loss_all$plot == plot_1, sp0] = loss_all
      all_pre_loss_end[all_pre_loss_end$plot == plot_1, sp0] = loss_end
      all_pre_loss_obs_all[all_pre_loss_end$plot == plot_1, sp0] = n_obs
      
    } else if(sp0 %in% colnames(all_pre_ra_m)) {
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0 ## species exist but merged into rare 
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0 ## species exist but merged into rare 
      all_pre_loss_all[all_pre_loss_all$plot == plot_1, sp0] = loss_all
      all_pre_loss_end[all_pre_loss_end$plot == plot_1, sp0] = loss_end
    }
  }
}

## Longu
for (i in c(1:length(all_longu_sp))) {
  #i = 5
  trans_raw_0 = all0_longu_sp[[i]] %>% as_tibble()
  trans_raw = all_longu_sp[[i]] %>% as_tibble()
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
    if (nrow(inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                        inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]) == 0) {
      r = NA
      r_rant = NA
      nd = NA
      fd = NA
      lgfd = NA
      a_sens_ratio = NA
      rij_ratio =NA
    } else {
      r = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                       inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$r_i
      r_rant = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                            inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$r_i_withran
      nd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                        inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$nd
      fd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                        inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$fd
      lgfd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                          inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$lgfd
      ablgfd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                            inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$ablgfd
      a_sens_ratio = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                                  inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$a_sensitive_ratio
      rij_ratio = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                               inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$rij_ratio
    }
    all_pre_r[all_pre_r$plot == plot_1, sp_c[j]] = r
    all_pre_r_rant[all_pre_r_rant$plot == plot_1, sp_c[j]] = r_rant
    all_pre_ND[all_pre_r$plot == plot_1, sp_c[j]] = nd
    all_pre_FD[all_pre_r$plot == plot_1, sp_c[j]] = fd
    all_pre_lgfd[all_pre_r$plot == plot_1, sp_c[j]] = lgfd
    all_pre_ablgfd[all_pre_r$plot == plot_1, sp_c[j]] = ablgfd
    all_pre_a_sens_ratio[all_pre_r$plot == plot_1, sp_c[j]] = a_sens_ratio
    all_pre_r_ratio[all_pre_r$plot == plot_1, sp_c[j]] = rij_ratio
  }
  
  
  rare_position = grep('.+\\.rare', colnames(trans))
  rare_raw_position = grep('.+\\.rare', colnames(trans_raw))
  rare_end_position = grep('.+\\.rare', colnames(trans_end))

  
  if (length(rare_position) > 0) {
    sp_c0 = c(colnames(trans0)[2:ncol(trans0)],
              colnames(trans)[rare_position])
    trans0 = cbind(trans0, trans[,rare_position])
    trans_raw_0 = cbind(trans_raw_0, trans_raw[,rare_raw_position])
  }
  if (length(rare_end_position) > 0) {
    trans0_end = cbind(trans0_end, trans_end[,rare_end_position])
  }
  
  for (k in 1:length(sp_c0)) {
    sp0 = sp_c0[k]
    ra_m0 = trans0[1,sp0]
    ra_e0 = trans0_end[1,sp0] 
    loss_all = length(which((trans_raw_0 %>% pull(sp0)) == 0))/nrow(trans_raw_0)
    n_obs = nrow(trans_raw_0)
    
    if (sp0 %in% colnames(all_pre_ra_m) & sp0 %in% sp_c){
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0
      all_pre_loss_all[all_pre_loss_all$plot == plot_1, sp0] = loss_all
      all_pre_loss_obs_all[all_pre_loss_end$plot == plot_1, sp0] = n_obs
      
    } else if(sp0 %in% colnames(all_pre_ra_m)) {
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0 ## species exist but merged into rare 
      all_pre_loss_all[all_pre_loss_all$plot == plot_1, sp0] = loss_all
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0 ## species exist but merged into rare 
    }
  }
}

## Longl
for (i in c(1:length(all_longl_sp))) {
  #i = 1
  trans_raw_0 = all0_longl_sp[[i]] %>% as_tibble()
  trans_raw = all_longl_sp[[i]] %>% as_tibble()
  trans = ra_longl_meany[[i]]
  trans0 = ra0_longl_meany[[i]]
  trans_end = ra_longl_endy[[i]]
  trans0_end = ra0_longl_endy[[i]]
  plot_1 = trans$fakeplot_l
  sp_c = colnames(trans)[2:ncol(trans)]
  sp_c0 = colnames(trans0)[2:ncol(trans0)]
  
  for (j in 1:length(sp_c)) {
    if (nrow(inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                        inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]) == 0) {
      r = NA
      r_rant = NA
      nd = NA
      fd = NA
      lgfd = NA
      a_sens_ratio = NA
      rij_ratio =NA
    } else {
      r = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                       inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$r_i
      r_rant = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                            inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$r_i_withran
      nd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                        inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$nd
      fd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                        inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$fd
      lgfd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                          inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$lgfd
      ablgfd = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                            inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$ablgfd
      a_sens_ratio = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                                  inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$a_sensitive_ratio
      rij_ratio = inter_all_merge_justclear_s[inter_all_merge_justclear_s$plot == plot_1 &
                                               inter_all_merge_justclear_s$sp_bio_i == sp_c[j],]$rij_ratio
    }
    all_pre_r[all_pre_r$plot == plot_1, sp_c[j]] = r
    all_pre_r_rant[all_pre_r_rant$plot == plot_1, sp_c[j]] = r_rant
    all_pre_ND[all_pre_r$plot == plot_1, sp_c[j]] = nd
    all_pre_FD[all_pre_r$plot == plot_1, sp_c[j]] = fd
    all_pre_lgfd[all_pre_r$plot == plot_1, sp_c[j]] = lgfd
    all_pre_ablgfd[all_pre_r$plot == plot_1, sp_c[j]] = ablgfd
    all_pre_a_sens_ratio[all_pre_r$plot == plot_1, sp_c[j]] = a_sens_ratio
    all_pre_r_ratio[all_pre_r$plot == plot_1, sp_c[j]] = rij_ratio
  }
  
  rare_position = grep('.+\\.rare', colnames(trans))
  rare_raw_position = grep('.+\\.rare', colnames(trans_raw))
  rare_end_position = grep('.+\\.rare', colnames(trans_end))
  
  if (length(rare_position) > 0) {
    sp_c0 = c(colnames(trans0)[2:ncol(trans0)],
              colnames(trans)[rare_position])
    trans0 = cbind(trans0, trans[,rare_position])
    trans_raw_0 = cbind(trans_raw_0, trans_raw[,rare_raw_position])
  }
  if (length(rare_end_position) > 0) {
    trans0_end = cbind(trans0_end, trans_end[,rare_end_position])
  }
  
  for (k in 1:length(sp_c0)) {
    sp0 = sp_c0[k]
    ra_m0 = trans0[1,sp0]
    ra_e0 = trans0_end[1,sp0] 
    loss_all = length(which((trans_raw_0 %>% pull(sp0)) == 0))/nrow(trans_raw_0)
    n_obs = nrow(trans_raw_0)
    
    if (sp0 %in% colnames(all_pre_ra_m) & sp0 %in% sp_c){
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0
      all_pre_loss_all[all_pre_loss_all$plot == plot_1, sp0] = loss_all
      all_pre_loss_obs_all[all_pre_loss_end$plot == plot_1, sp0] = n_obs
      
    } else if(sp0 %in% colnames(all_pre_ra_m)) {
      all_pre_ra_m[all_pre_ra_m$plot == plot_1, sp0] = ra_m0 ## species exist but merged into rare 
      all_pre_ra_e[all_pre_ra_e$plot == plot_1, sp0] = ra_e0 ## species exist but merged into rare 
    }
  }
}

all_pre_ab = all_pre_ra_m
all_pre_ab[,9:ncol(all_pre_ab)][is.na(all_pre_ab[,9:ncol(all_pre_ab)])] = 0
all_pre_ab[,9:ncol(all_pre_ab)][all_pre_ab[,9:ncol(all_pre_ab)] != 0] = 1

all_pre_ab_e = all_pre_ra_e
all_pre_ab_e[,9:ncol(all_pre_ab_e)][is.na(all_pre_ab_e[,9:ncol(all_pre_ab_e)])] = 0
all_pre_ab_e[,9:ncol(all_pre_ab_e)][all_pre_ab_e[,9:ncol(all_pre_ab_e)] != 0] = 1


all_pre_loss_all[,
                 9:ncol(all_pre_loss_all)][is.na(all_pre_loss_all[,
                                                                  9:ncol(all_pre_loss_all)])] = 1
all_pre_loss_end[,
                 9:ncol(all_pre_loss_end)][is.na(all_pre_loss_end[,
                                                                  9:ncol(all_pre_loss_end)])] = 1

all_pre_loss_obs_all = t(apply(all_pre_loss_obs_all, 1, 
                             function(x){
                               sp_posi = which(names(x) == 'Rum.ace')
                               n_obs = unique(x[sp_posi:length(x)])[which(!is.na(unique(x[sp_posi:length(x)])))]
                               
                               x[sp_posi:length(x)] = n_obs
                               y = x
                               return(y)
                             })) %>% 
  as_tibble()

all_pre_r_nlm = all_pre_r

save(all_pre_ab, file = 'code/results analysing/plot_code_2025_05/all_pre_ab.rdata')
save(all_pre_loss_all, file = 'code/results analysing/plot_code_2025_05/all_pre_loss_all.rdata')
save(all_pre_loss_obs_all, file = 'code/results analysing/plot_code_2025_05/all_pre_loss_obs_all.rdata')



##### Analyse log response ratio using real data #####
sp_all_logres = data.frame()
for (i in 1:(ncol(all_pre_ra_m)-9)) {
  #i = 1
  sp_name = colnames(all_pre_ra_m)[9+i]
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
    sp_trans_treat_2 = cbind(species = sp_name,as.data.frame(
      t(apply(sp_trans_treat_1,
              1, function(x){log(x/sp_trans_base_m)}))))
    colnames(sp_trans_treat_2)[2] = 'ra'
    sp_all_logres = rbind(sp_trans_treat_2, sp_all_logres)} else {
      print(sp_name)
    } 
}


##### Analyse lossed species caused by soil environmental changes using real data #####
sp_all_loss = data.frame()

for (i in 1:length(sp_names)) {
  #i = 1
  sp_name = sp_names[i]
  sp_trans = cbind(all_pre_ab[,c(1:9)],
                   all_pre_ab[,sp_name])
  colnames(sp_trans)[ncol(sp_trans)] = sp_name
  
  sp_trans_treat = sp_trans %>% filter(!(dim == 0) | !(ph > 6.5))
  sp_trans_base = sp_trans %>% filter(dim == 0 & ph > 6.5)
  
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
    sp_all_loss = rbind(sp_trans_treat_2, sp_all_loss)} else {
      print(sp_name)
    } 
}



##### ra ~ r+nd+fd ######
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

##### ra ~ nd+r_ratio+a_sens_ratio #####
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

#### r predict ####
all_pre_r_real_pred = cbind(all_pre_r[,c(1:8)], 
                            ifelse(is.na(all_pre_r[,c(9:ncol(all_pre_r))]), 0, 1))

all_pre_r$N_amount = as.numeric(all_pre_r$N_amount)
all_pre_r_probability = all_pre_r
cofs_r_all = data.frame()
sp_names_c1 = c()

modfitting = function(x){
  #x = 26
  data_r_sp = inter_all_merge_justclear_s %>%
    filter(sp_bio_i == sp_names[x])
  if (length(unique(data_r_sp$N_amount)) > 1 &
      length(unique(data_r_sp$P)) > 1 &
      length(unique(data_r_sp$N_type)) > 1) {
    mod_1 = lm(r_i ~ N_amount + pH + P + N_type,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else if (length(unique(data_r_sp$N_amount)) > 1 &
             length(unique(data_r_sp$P)) > 1) {
    mod_1 = lm(r_i ~ N_amount + pH + P,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  }  else if (length(unique(data_r_sp$N_amount)) > 1) {
    mod_1 = lm(r_i ~ N_amount + pH,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else {results = NA}
  return(results)
}


modfitting_2 = function(x){
  #x = 26
  data_r_sp = inter_all_merge_justclear_s %>%
    filter(sp_bio_i == sp_names[x])
  if (length(unique(data_r_sp$N_amount)) > 1 &
      length(unique(data_r_sp$P)) > 1) {
    mod_1 = lm(r_i ~ N_amount + pH + P,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else if (length(unique(data_r_sp$N_amount)) > 1 &
             length(unique(data_r_sp$P)) > 1) {
    mod_1 = lm(r_i ~ N_amount + pH + P,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  }  else if (length(unique(data_r_sp$N_amount)) > 1) {
    mod_1 = lm(r_i ~ N_amount + pH,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else {results = NA}
  return(results)
}


sp_names_c1 = c()

mod_fit_results = lapply(c(1:length(sp_names)), function(i){
  modfitting_2(x = i)
  
})


r_pre_l = lapply(mod_fit_results, function(dd1){
  #dd1 = mod_fit_results[[25]]
  if (!sum(is.na(dd1))) {
    cofs = dd1$cofs
    mod_1 = dd1$mod
    cofs_all = mod_1$coefficients
    species = dd1$species
    if (length(cofs_all) == 6) {
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r) & x1$N_type %in% c(0, N_type_value),]$r = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'pH'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'pH')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre
      
    } else {
      r_pre = NA
      x1 = NA
      
    }
  } else {
    r_pre = NA
    x1 = NA
  }
  return(x1)
})



r_pre_l_2 = lapply(mod_fit_results, function(dd1){
  #dd1 = mod_fit_results[[25]]
  if (!sum(is.na(dd1))) {
    cofs = dd1$cofs
    mod_1 = dd1$mod
    cofs_all = mod_1$coefficients
    species = dd1$species
    if (length(cofs_all) == 6) {
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r) & x1$N_type %in% c(0, N_type_value),]$r = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'pH', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'pH'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'pH')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre
      
    } else {
      r_pre = NA
      x1 = NA
      
    }
  } else {
    r_pre = NA
    x1 = NA
  }
  return(x1)
})


names(r_pre_l_2) = sp_names

sp_names_c = names(which(!is.na(r_pre_l_2)))                     

for (i in 1:length(sp_names_c)) {
  all_pre_r[,sp_names_c[i]] = r_pre_l_2[sp_names_c[i]][[1]]$r 
}


### predicted r ~ survivor in the plot
all_pre_r_c = all_pre_r %>% select(c(colnames(all_pre_r)[1:8], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))

### glmer for predicted r ~ survivor in the plot in different species
all_pre_r_c = all_pre_r %>% select(c(colnames(all_pre_r)[1:8], sp_names_c))

save(all_pre_r_c,
     file = 'results analysing prior/Plot_code_2025_04/all_pre_r_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
all_pre_ab_r = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_r_1 = all_pre_r_c[,1:8]
  sp_a = colnames(all_pre_r_c)[8+i]
  data_t = data.frame(cbind(r = all_pre_r_c[,8+i], survive = all_pre_ab_c[,8+i],
                            real_data = all_pre_r_real_pred[,8+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_r = rbind(all_pre_ab_2, all_pre_ab_r)
  
}

all_pre_ab_r$r = as.numeric(all_pre_ab_r$r)
all_pre_ab_r$survive = as.numeric(all_pre_ab_r$survive)





#### r predict_nonlinear ####
all_pre_r_nlm$N_amount = as.numeric(all_pre_r_nlm$N_amount)
all_pre_r_nlm_real_pred = cbind(all_pre_r_nlm[,c(1:8)], 
                            ifelse(is.na(all_pre_r_nlm[,c(9:ncol(all_pre_r_nlm))]), 0, 1))

cofs_r_all = data.frame()
sp_names_c1 = c()

r_pred_nlm_plots = list()

for (i in 1:length(sp_names)) {
  #i = 1
  dat_r_sp = inter_all_merge_justclear_s %>%
    filter(sp_bio_i == sp_names[i])
  
  soil_pH = dat_r_sp$pH
  r_obs = dat_r_sp$r_i
  n_points = length(r_obs)
  
  data_r_sp = data.frame(soil_pH = soil_pH, r_obs = r_obs)
  
  fit = tryCatch({
    nlsLM(
      r_obs ~ (a * exp(- (soil_pH - 7)^2 / (2 * exp(log_sigma)^2))),
      data = data_r_sp,
      start = list(a = 1, log_sigma = 0),
      control = nls.lm.control(maxiter = 100)
    )
  }, error = function(e) {
    message(sprintf("Fit failed for species: %s\nReason: %s", sp_names[i], e$message))
    return(NULL)
  })
  
  if (!is.null(fit)) {
    opt_a = coef(fit)[1]
    opt_mu = 7
    opt_sigma = exp(coef(fit)[2])
    
    # Predict and calculate R²
    fitted_vals = predict(fit)
    rss = sum((r_obs - fitted_vals)^2)
    tss = sum((r_obs - mean(r_obs))^2)
    r_squared = 1 - rss / tss
    rse = summary(fit)$sigma
    
    # Rigor filter: sample size and R²
    if (n_points >= 6 && r_squared >= 0.1) {
      pH_seq = seq(3, 9, length.out = 200)
      r_fit = opt_a * exp(- (pH_seq - opt_mu)^2 / (2 * opt_sigma^2))
      
      plot_fit = ggplot() + 
        geom_point(aes(x = soil_pH, y = r_obs),
                   data = data_r_sp,
                   color = 'black') + 
        geom_line(aes(x = pH_seq, y = r_fit),
                  data = data.frame(pH_seq = pH_seq, r_fit = r_fit),
                  color = "blue") + 
        ggtitle(paste0(sp_names[i], "\nR² = ", round(r_squared, 2), 
                       ", n = ", n_points))
      
      r_pred_nlm_plots[[i]] = plot_fit
      
    } else {
      message(sprintf("Fit rejected for species: %s (R² = %.2f, n = %d)", 
                      sp_names[i], r_squared, n_points))
      r_pred_nlm_plots[[i]] = NULL
      
    }
  } else {
    r_pred_nlm_plots[[i]] = NULL
    
  }
}

r_pred_nlm_plots = r_pred_nlm_plots[!sapply(r_pred_nlm_plots, is.null)]


for (i in seq(1, 45, 4)) {
  #i = 45
  if (i > 41) { 
    r_pred_nlm_plots_sum = r_pred_nlm_plots[[i]]
    
    } else {
  r_pred_nlm_plots_sum = ggarrange(r_pred_nlm_plots[[i]],
                                   r_pred_nlm_plots[[i+1]],
                                   r_pred_nlm_plots[[i+2]],
                                   r_pred_nlm_plots[[i+3]])
    }
  ggsave(filename = paste0('results analysing prior/Main_plot_202504/plot_l_r_ph_sp_nlm', i, '.svg'),
         plot = r_pred_nlm_plots_sum,
         width = 16*0.6, height = 16*0.6,
         # ensure text looks correct on the viewing system
  )
  
}


#### if soil pH follow reverse parabola 

r_pred_nlm_plots = list()

for (i in 1:length(sp_names)) {
  #i = 1
  dat_r_sp = inter_all_merge_justclear_s %>%
    filter(sp_bio_i == sp_names[i])
  
  soil_pH = dat_r_sp$pH
  r_obs = dat_r_sp$r_i
  n_points = length(r_obs)
  
  data_r_sp = data.frame(soil_pH = soil_pH, r_obs = r_obs)
  
  fit = tryCatch({
    nlsLM(
      r_obs ~ a * (soil_pH - 7)^2 + c,
      data = data_r_sp,
      start = list(a = -1, c = 10),
      control = nls.lm.control(maxiter = 100)
    )
  }, error = function(e) {
    message(sprintf("Fit failed for species: %s\nReason: %s", sp_names[i], e$message))
    return(NULL)
  })
  
  if (!is.null(fit)) {
    opt_a = coef(fit)[1]
    opt_h = 7
    opt_c = coef(fit)[2]
    
    # Predict and calculate R²
    fitted_vals = predict(fit)
    rss = sum((r_obs - fitted_vals)^2)
    tss = sum((r_obs - mean(r_obs))^2)
    r_squared = 1 - rss / tss
    rse = summary(fit)$sigma
    
    # Rigor filter: sample size and R²
    if (n_points >= 6 && r_squared >= 0.1) {
      pH_seq = seq(3, 9, length.out = 200)
      r_fit = opt_a * (pH_seq - opt_h)^2 + opt_c
      
      plot_fit = ggplot() + 
        geom_point(aes(x = soil_pH, y = r_obs),
                   data = data_r_sp,
                   color = 'black') + 
        geom_line(aes(x = pH_seq, y = r_fit),
                  data = data.frame(pH_seq = pH_seq, r_fit = r_fit),
                  color = "blue") + 
        ggtitle(paste0(sp_names[i], "\nR² = ", round(r_squared, 2), 
                       ", n = ", n_points))
      
      r_pred_nlm_plots[[i]] = plot_fit
      
    } else {
      message(sprintf("Fit rejected for species: %s (R² = %.2f, n = %d)", 
                      sp_names[i], r_squared, n_points))
      r_pred_nlm_plots[[i]] = NULL
      
    }
  } else {
    r_pred_nlm_plots[[i]] = NULL
    
  }
}

r_pred_nlm_plots = r_pred_nlm_plots[!sapply(r_pred_nlm_plots, is.null)]


for (i in seq(1, 45, 4)) {
  #i = 45
  if (i > 41) { 
    r_pred_nlm_plots_sum = r_pred_nlm_plots[[i]]
    
  } else {
    r_pred_nlm_plots_sum = ggarrange(r_pred_nlm_plots[[i]],
                                     r_pred_nlm_plots[[i+1]],
                                     r_pred_nlm_plots[[i+2]],
                                     r_pred_nlm_plots[[i+3]])
  }
  ggsave(filename = paste0('results analysing prior/Main_plot_202504/plot_l_r_ph_sp_nlm', i, '.svg'),
         plot = r_pred_nlm_plots_sum,
         width = 16*0.6, height = 16*0.6,
         # ensure text looks correct on the viewing system
  )
  
}


inter_all_merge_justclear_s$P_numeric = as.numeric(as.character(inter_all_merge_justclear_s$P))

modfitting_2 = function(x){
  #x = 2
  data_r_sp = inter_all_merge_justclear_s %>%
    filter(sp_bio_i == sp_names[x])
  
  if (length(unique(data_r_sp$N_amount)) > 1 &
      length(unique(data_r_sp$P)) > 1) {
  mod_1 = tryCatch({
      nlsLM(
        r_obs ~ (a * exp(- (pH - 7)^2 / (2 * exp(log_sigma)^2))) 
        + b * N_amount + c * P_numeric,
        data = data_r_sp,
        start = list(a = 1, log_sigma = 0, b = 10, c = 10),
        control = nls.lm.control(maxiter = 100)
      )
    }, error = function(e) {
      message(sprintf("Fit failed for species: %s\nReason: %s", sp_names[x], e$message))
      return(NULL)
    })
    if (!is.null(mod_1)) {
      #summary(mod_1)
      cofs = data.frame(summary(mod_1)$coefficients)
      results = list(mod = mod_1, cofs = cofs, species = sp_names[x]) 
    } else {
      cofs = NULL
      results = NULL
    }
    
  } else if (length(unique(data_r_sp$N_amount)) > 1) {
    mod_1 = tryCatch({
      nlsLM(
        r_obs ~ (a * exp(- (pH - 7)^2 / (2 * exp(log_sigma)^2))) 
        + b * N_amount,
        data = data_r_sp,
        start = list(a = 1, log_sigma = 0, b = 10),
        control = nls.lm.control(maxiter = 100)
      )
    }, error = function(e) {
      message(sprintf("Fit failed for species: %s\nReason: %s", sp_names[x], e$message))
      return(NULL)
    })
    if (!is.null(mod_1)) {
      #summary(mod_1)
      cofs = data.frame(summary(mod_1)$coefficients)
      results = list(mod = mod_1, cofs = cofs, species = sp_names[x]) 
    } else {
      cofs = NULL
      results = NULL
    }
    
  } else {results = NULL
  
  }
  
  return(results)
}

nlsLM(
  r_obs ~ a * (soil_pH - 7)^2 + c,
  data = data_r_sp,
  start = list(a = -1, c = 10),
  control = nls.lm.control(maxiter = 100)
)

modfitting_3 = function(x){
  #x = 41
  data_r_sp = inter_all_merge_justclear_s %>%
    filter(sp_bio_i == sp_names[x])
  
  if (length(unique(data_r_sp$N_amount)) > 1 &
      length(unique(data_r_sp$P)) > 1) {
    mod_1 = tryCatch({
      nlsLM(
        r_i ~ (a * (pH - 7)^2 + a_c) 
        + b * N_amount + c * P_numeric,
        data = data_r_sp,
        start = list(a = -1, a_c = 10, b = -2, c = 2),
        control = nls.lm.control(maxiter = 100)
      )
    }, error = function(e) {
      message(sprintf("Fit failed for species: %s\nReason: %s", sp_names[x], e$message))
      return(NULL)
    })
    if (!is.null(mod_1)) {
      #summary(mod_1)
      cofs = data.frame(summary(mod_1)$coefficients)
      results = list(mod = mod_1, cofs = cofs, species = sp_names[x]) 
    } else {
      cofs = NULL
      results = NULL
    }
    
  } else if (length(unique(data_r_sp$N_amount)) > 1) {
    mod_1 = tryCatch({
      nlsLM(
        r_i ~ ((a * (soil_pH - 7)^2 + a_c)) 
        + b * N_amount,
        data = data_r_sp,
        start = list(a = -1, a_c = 10, b = -2),
        control = nls.lm.control(maxiter = 100)
      )
    }, error = function(e) {
      message(sprintf("Fit failed for species: %s\nReason: %s", sp_names[x], e$message))
      return(NULL)
    })
    if (!is.null(mod_1)) {
      #summary(mod_1)
      cofs = data.frame(summary(mod_1)$coefficients)
      results = list(mod = mod_1, cofs = cofs, species = sp_names[x]) 
    } else {
      cofs = NULL
      results = NULL
    }
    
  } else {results = NULL
  
  }
  
  return(results)
}


sp_names_c1 = c()

mod_fit_results = lapply(c(1:length(sp_names)), function(i){
  modfitting_3(x = i)
  
})


r_pre_l = lapply(mod_fit_results, function(dd1){
  #dd1 = mod_fit_results[[i]]
  
  if (!sum(is.na(dd1)) & !sum(is.null(dd1))) {
    cofs_all = dd1$cofs
    mod_1 = dd1$mod
    species = dd1$species
    
    if (length(cofs_all) == 6 & cofs_all["a", "Estimate"] < 0) {
      x1 = all_pre_r_nlm %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_r_nlm %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre 
      
    } else if (length(cofs_all) == 5 & cofs_all["a", "Estimate"] < 0) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_r_nlm %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_r_nlm %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r) & x1$N_type %in% c(0, N_type_value),]$r = r_pre   
      
    } else if (length(cofs_all) == 4 & cofs_all["a", "Estimate"] < 0) {
      x1 = all_pre_r_nlm %>% select(c(species, 'N_amount', 'pH', 'P'))
      x = all_pre_r_nlm %>% select(c(species, 'N_amount', 'pH', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1, 4)] = c('r','P_numeric')
      colnames(x)[4] = 'P_numeric'
      x$P_numeric = as.numeric(x$P_numeric)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre
      
    } else if (length(cofs_all) == 3 & cofs_all["a", "Estimate"] < 0) {
      x1 = all_pre_r_nlm %>% select(c(species, 'N_amount', 'pH'))
      x = all_pre_r_nlm %>% select(c(species, 'N_amount', 'pH')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[1] = 'r'
      colnames(x)[3] = 'pH'
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre
      
    } else {
      r_pre = NA
      x1 = NA
      
    }
  } else {
    r_pre = NA
    x1 = NA
  }
  
  return(x1)
})

names(r_pre_l) = sp_names

sp_names_c = names(which(!is.na(r_pre_l)))   

r_pre_l = r_pre_l[sapply(r_pre_l, function(x)(sum(is.na(x)))) == 0]

#for (i in 1:length(r_pre_l)) {

 # plot(r_pre_l[[i]]$pH, r_pre_l[[i]]$r)
 # title(main = names(r_pre_l)[i])
#}

#for (i in 1:length(r_pre_l)) {

 # plot(jitter(r_pre_l[[i]]$N_amount, factor = 1), r_pre_l[[i]]$r)
 # title(main = names(r_pre_l)[i])
#}

for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_r_nlm[,sp_names_c[i]] = r_pre_l[sp_names_c[i]][[1]]$r 
}


### partial regression for how N affect r


### predicted r ~ survivor in the plot
all_pre_r_nlm_c = all_pre_r_nlm %>% select(c(colnames(all_pre_r_nlm)[1:8], sp_names_c))

### glmer for predicted r ~ survivor in the plot in different species
all_pre_r_nlm_c = all_pre_r_nlm %>% select(c(colnames(all_pre_r_nlm)[1:8], sp_names_c))

save(all_pre_r_nlm_c,
     file = 'results analysing prior/Plot_code_2025_04/all_pre_r_nlm_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
all_pre_ab_r_nlm = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_r_nlm_1 = all_pre_r_nlm_c[,1:8]
  sp_a = colnames(all_pre_r_nlm_c)[8+i]
  data_t = data.frame(cbind(r = all_pre_r_nlm_c[,8+i], survive = all_pre_ab_c[,8+i],
                            real_data = all_pre_r_nlm_real_pred[,8+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_r_nlm = rbind(all_pre_ab_2, all_pre_ab_r_nlm)
  
}

all_pre_ab_r_nlm = all_pre_ab_r_nlm %>% filter(species != 'Tri.fla')
all_pre_ab_r_nlm$r = as.numeric(all_pre_ab_r_nlm$r)
all_pre_ab_r_nlm$survive = as.numeric(all_pre_ab_r_nlm$survive)

colnames(all_pre_ab_r_nlm)[which(colnames(all_pre_ab_r_nlm) == 'r')] = 'r_nlm'
all_pre_ab_r_nlm_real = all_pre_ab_r_nlm %>% filter(survive == 1 & 
                                                      r < 0)

plot(all_pre_ab_r_nlm$r,
     jitter(all_pre_ab_r_nlm$survive, factor = 1.5))

#### r_rant predict ####
all_pre_r_rant_real_pred = cbind(all_pre_r_rant[,c(1:8)], 
                                 ifelse(is.na(all_pre_r_rant[,c(9:ncol(all_pre_r_rant))]), 0, 1))

all_pre_r_rant$N_amount = as.numeric(all_pre_r_rant$N_amount)
all_pre_r_rant_probability = all_pre_r_rant
cofs_r_all = data.frame()
sp_names_c1 = c()

modfitting = function(x){
  #x = 25
  data_r_sp = inter_all_merge_justclear_s %>%
    filter(sp_bio_i == sp_names[x])
  if (length(unique(data_r_sp$N_amount)) > 1 &
      length(unique(data_r_sp$P)) > 1 &
      length(unique(data_r_sp$N_type)) > 1) {
    mod_1 = lm(r_i_withran ~ N_amount + pH + P + N_type,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else if (length(unique(data_r_sp$N_amount)) > 1 &
             length(unique(data_r_sp$P)) > 1) {
    mod_1 = lm(r_i_withran ~ N_amount + pH + P,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  }  else if (length(unique(data_r_sp$N_amount)) > 1) {
    mod_1 = lm(r_i_withran ~ N_amount + pH,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else {results = NA}
  return(results)
}


modfitting_2 = function(x){
  #x = 26
  data_r_sp = inter_all_merge_justclear_s %>%
    filter(sp_bio_i == sp_names[x])
  if (length(unique(data_r_sp$N_amount)) > 1 &
      length(unique(data_r_sp$P)) > 1) {
    mod_1 = lm(r_i_withran ~ N_amount + pH + P,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else if (length(unique(data_r_sp$N_amount)) > 1 &
             length(unique(data_r_sp$P)) > 1) {
    mod_1 = lm(r_i_withran ~ N_amount + pH + P,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  }  else if (length(unique(data_r_sp$N_amount)) > 1) {
    mod_1 = lm(r_i_withran ~ N_amount + pH,
               data = data_r_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else {results = NA}
  return(results)
}


sp_names_c1 = c()

mod_fit_results = lapply(c(1:length(sp_names)), function(i){
  modfitting_2(x = i)
  
})


r_rant_pre_l = lapply(mod_fit_results, function(dd1){
  #dd1 = mod_fit_results[[25]]
  if (!sum(is.na(dd1))) {
    cofs = dd1$cofs
    mod_1 = dd1$mod
    cofs_all = mod_1$coefficients
    species = dd1$species
    if (length(cofs_all) == 6) {
      x1 = all_pre_r_rant %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_r_rant %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r_rant','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_rant_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r_rant),]$r_rant = r_rant_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_r_rant %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_r_rant %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('r_rant','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_rant_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r_rant) & x1$N_type %in% c(0, N_type_value),]$r_rant = r_rant_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_r_rant %>% select(c(species, 'N_amount', 'pH', 'P'))
      x = all_pre_r_rant %>% select(c(species, 'N_amount', 'pH', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r_rant','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_rant_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r_rant),]$r_rant = r_rant_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_r_rant %>% select(c(species, 'N_amount', 'pH'))
      x = all_pre_r_rant %>% select(c(species, 'N_amount', 'pH')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r_rant','pH')
      colnames(x)[3] = 'pH'
      r_rant_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r_rant),]$r_rant = r_rant_pre
      
    } else {
      r_rant_pre = NA
      x1 = NA
      
    }
  } else {
    r_rant_pre = NA
    x1 = NA
  }
  return(x1)
})


names(r_rant_pre_l) = sp_names

sp_names_c = names(which(!is.na(r_rant_pre_l)))                     

for (i in 1:length(sp_names_c)) {
  all_pre_r_rant[,sp_names_c[i]] = r_rant_pre_l[sp_names_c[i]][[1]]$r 
}


### predicted r_rant ~ survivor in the plot
all_pre_r_rant_c = all_pre_r_rant %>% select(c(colnames(all_pre_r_rant)[1:8], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))

### glmer for_rant predicted r_rant ~ survivor in the plot in different species
all_pre_r_rant_c = all_pre_r_rant %>% select(c(colnames(all_pre_r_rant)[1:8], sp_names_c))

save(all_pre_r_rant_c,
     file = 'results analysing prior/Plot_code_2025_04/all_pre_r_rant_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
all_pre_ab_r_rant = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_r_rant_1 = all_pre_r_rant_c[,1:8]
  sp_a = colnames(all_pre_r_rant_c)[8+i]
  data_t = data.frame(cbind(r_rant = all_pre_r_rant_c[,8+i], survive = all_pre_ab_c[,8+i],
                            real_data = all_pre_r_rant_real_pred[,8+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_r_rant = rbind(all_pre_ab_2, all_pre_ab_r_rant)
  
}

all_pre_ab_r_rant$r_rant = as.numeric(all_pre_ab_r_rant$r_rant)
all_pre_ab_r_rant$survive = as.numeric(all_pre_ab_r_rant$survive)



#### ND FD predict #####
all_pre_nd_focal = all_pre_ND 

##### ND prediction based on focal species mean in the plot #####
all_pre_nd_focal_real_pred = cbind(all_pre_nd_focal[,c(1:8)], 
                                   ifelse(is.na(all_pre_nd_focal[,c(9:ncol(all_pre_nd_focal))]), 0, 1))

all_pre_nd_focal$N_amount = as.numeric(all_pre_nd_focal$N_amount)
all_pre_nd_focal_probability = all_pre_nd_focal
cofs_r_all = data.frame()
sp_names_c1 = c()

modfitting = function(x){
  #x = 26
  data_nd_sp_1 = inter_all_merge_justclear %>% filter(sp_bio_i == sp_names[x])
  data_nd_sp = data_nd_sp_1 %>% group_by(plot, N_type, N_amount, pH, P) %>%
    summarise_at(vars(nd), c(mean, sd), na.rm = T)
  colnames(data_nd_sp)[which(colnames(data_nd_sp) %in% c('fn1', 'fn2'))] = c('nd', 'nd_se')
  if (length(unique(data_nd_sp$N_amount)) > 1 &
      length(unique(data_nd_sp$P)) > 1 &
      length(unique(data_nd_sp$N_type)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH + P + N_type,
               data = data_nd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else if (length(unique(data_nd_sp$N_amount)) > 1 &
             length(unique(data_nd_sp$P)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH + P,
               data = data_nd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  }  else if (length(unique(data_nd_sp$N_amount)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH,
               data = data_nd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else {results = NA}
  return(results)
}



modfitting_2 = function(x){
  #x = 26
  data_nd_sp_1 = inter_all_merge_justclear %>% filter(sp_bio_i == sp_names[x])
  data_nd_sp = data_nd_sp_1 %>% group_by(plot, N_amount, pH, P) %>%
    summarise_at(vars(nd), c(mean, sd), na.rm = T)
  colnames(data_nd_sp)[which(colnames(data_nd_sp) %in% c('fn1', 'fn2'))] = c('nd', 'nd_se')
  if (length(unique(data_nd_sp$N_amount)) > 1 &
      length(unique(data_nd_sp$P)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH + P,
               data = data_nd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else if (length(unique(data_nd_sp$N_amount)) > 1 &
             length(unique(data_nd_sp$P)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH + P,
               data = data_nd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  }  else if (length(unique(data_nd_sp$N_amount)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH,
               data = data_nd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else {results = NA}
  return(results)
}


sp_names_c1 = c()

mod_fit_results = lapply(c(1:length(sp_names)), function(i){
  modfitting_2(x = i)
  
})


nd_pre_l = lapply(mod_fit_results, function(dd1){
  #dd1 = mod_fit_results[[26]]
  if (!sum(is.na(dd1))) {
    cofs = dd1$cofs
    mod_1 = dd1$mod
    cofs_all = mod_1$coefficients
    species = dd1$species
    if (length(cofs_all) == 6) {
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd),]$nd = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd) & x1$N_type %in% c(0, N_type_value),]$nd = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd),]$nd = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd),]$nd = r_pre
      
    } else {
      r_pre = NA
      x1 = NA
      
    }
  } else {
    r_pre = NA
    x1 = NA
  }
  return(x1)
})


nd_pre_l_2 = lapply(mod_fit_results, function(dd1){
  #dd1 = mod_fit_results[[25]]
  if (!sum(is.na(dd1))) {
    cofs = dd1$cofs
    mod_1 = dd1$mod
    cofs_all = mod_1$coefficients
    species = dd1$species
    if (length(cofs_all) == 6) {
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd),]$nd = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd) & x1$N_type %in% c(0, N_type_value),]$nd = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd),]$nd = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'pH')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd),]$nd = r_pre
      
    } else {
      r_pre = NA
      x1 = NA
      
    }
  } else {
    r_pre = NA
    x1 = NA
  }
  return(x1)
})

names(nd_pre_l_2) = sp_names

sp_names_c = names(which(!is.na(nd_pre_l_2)))                     

for (i in 1:length(sp_names_c)) {
  all_pre_nd_focal[,sp_names_c[i]] = nd_pre_l_2[sp_names_c[i]][[1]]$nd 
}


### predicted nd ~ survivor in the plot
all_pre_nd_focal_c = all_pre_nd_focal %>% select(c(colnames(all_pre_nd_focal)[1:8], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))

### glmer for predicted nd ~ survivor in the plot in different species
all_pre_ab_nd_focal = data.frame()
all_pre_nd_focal_c = all_pre_nd_focal %>% select(c(colnames(all_pre_nd_focal)[1:8], sp_names_c))

save(all_pre_nd_focal_c,
     file = 'results analysing prior/Plot_code_2025_04/all_pre_nd_focal_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_nd_focal_1 = all_pre_nd_focal_c[,1:8]
  sp_a = colnames(all_pre_nd_focal_c)[8+i]
  data_t = data.frame(cbind(nd = all_pre_nd_focal_c[,8+i], survive = all_pre_ab_c[,8+i],
                            real_data = all_pre_nd_focal_real_pred[,8+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_nd_focal = rbind(all_pre_ab_2, all_pre_ab_nd_focal)
  
}

all_pre_ab_nd_focal$nd = as.numeric(all_pre_ab_nd_focal$nd)
all_pre_ab_nd_focal$survive = as.numeric(all_pre_ab_nd_focal$survive)


##### FD prediction based on focal species mean in the plot #####
all_pre_lgfd_focal = all_pre_lgfd
all_pre_lgfd$N_amount = as.numeric(all_pre_lgfd_focal$N_amount)
sp_names_c1 = c()
all_pre_lgfd_focal_real_pred = cbind(all_pre_lgfd_focal[,c(1:8)], 
                                     ifelse(is.na(all_pre_lgfd_focal[,c(9:ncol(all_pre_lgfd_focal))]), 0, 1))

all_pre_lgfd_focal$N_amount = as.numeric(all_pre_lgfd_focal$N_amount)
all_pre_lgfd_focal_probability = all_pre_lgfd_focal
cofs_r_all = data.frame()
sp_names_c1 = c()

modfitting = function(x){
  #x = 1
  data_lgfd_sp_1 = inter_all_merge_justclear %>% filter(sp_bio_i == sp_names[x])
  data_lgfd_sp = data_lgfd_sp_1 %>% group_by(plot, N_type, N_amount, pH, P, K) %>%
    summarise_at(vars(lgfd), c(mean, sd), na.rm = T)
  colnames(data_lgfd_sp)[6:7] = c('lgfd', 'lgfd_se')
  if (length(unique(data_lgfd_sp$N_amount)) > 1 &
      length(unique(data_lgfd_sp$P)) > 1 &
      length(unique(data_lgfd_sp$N_type)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH + P + N_type,
               data = data_lgfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else if (length(unique(data_lgfd_sp$N_amount)) > 1 &
             length(unique(data_lgfd_sp$P)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH + P,
               data = data_lgfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  }  else if (length(unique(data_lgfd_sp$N_amount)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH,
               data = data_lgfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else {results = NA}
  return(results)
}


modfitting_2 = function(x){
  #x = 7
  data_lgfd_sp_1 = inter_all_merge_justclear %>% filter(sp_bio_i == sp_names[x])
  data_lgfd_sp = data_lgfd_sp_1 %>% group_by(plot, N_amount, pH, P, K) %>%
    summarise_at(vars(lgfd), c(mean, sd), na.rm = T)
  colnames(data_lgfd_sp)[6:7] = c('lgfd', 'lgfd_se')
  if (length(unique(data_lgfd_sp$N_amount)) > 1 &
      length(unique(data_lgfd_sp$P)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH + P,
               data = data_lgfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else if (length(unique(data_lgfd_sp$N_amount)) > 1 &
             length(unique(data_lgfd_sp$P)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH + P,
               data = data_lgfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  }  else if (length(unique(data_lgfd_sp$N_amount)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH,
               data = data_lgfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else {results = NA}
  return(results)
}



sp_names_c1 = c()

mod_fit_results = lapply(c(1:length(sp_names)), function(i){
  modfitting_2(x = i)
  
})


lgfd_pre_l = lapply(mod_fit_results, function(dd1){
  #dd1 = mod_fit_results[[25]]
  if (!sum(is.na(dd1))) {
    cofs = dd1$cofs
    mod_1 = dd1$mod
    cofs_all = mod_1$coefficients
    species = dd1$species
    if (length(cofs_all) == 6) {
      x1 = all_pre_lgfd %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_lgfd %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('lgfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$lgfd),]$lgfd = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_lgfd %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_lgfd %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('lgfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$lgfd) & x1$N_type %in% c(0, N_type_value),]$lgfd = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_lgfd %>% select(c(species, 'N_amount', 'pH', 'P'))
      x = all_pre_lgfd %>% select(c(species, 'N_amount', 'pH', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('lgfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$lgfd),]$lgfd = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_lgfd %>% select(c(species, 'N_amount', 'pH'))
      x = all_pre_lgfd %>% select(c(species, 'N_amount', 'pH')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('lgfd','pH')
      colnames(x)[3] = 'pH'
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$lgfd),]$lgfd = r_pre
      
    } else {
      r_pre = NA
      x1 = NA
      
    }
  } else {
    r_pre = NA
    x1 = NA
  }
  return(x1)
})


names(lgfd_pre_l) = sp_names

sp_names_c = names(which(!is.na(lgfd_pre_l)))                     

for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_lgfd_focal[,sp_names_c[i]] = lgfd_pre_l[sp_names_c[i]][[1]]$lgfd 
}


### predicted fd ~ survivor in the plot
all_pre_lgfd_focal_c = all_pre_lgfd_focal %>% 
  select(c(colnames(all_pre_lgfd_focal)[1:8], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))

### glmer for predicted fd ~ survivor in the plot in different species
all_pre_lgfd_focal_c = all_pre_lgfd_focal %>% 
  select(c(colnames(all_pre_lgfd_focal)[1:8], sp_names_c))

save(all_pre_lgfd_focal_c,
     file = 'results analysing prior/Plot_code_2025_04/all_pre_lgfd_focal_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
all_pre_ab_lgfd_focal = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_lgfd_focal_1 = all_pre_lgfd_focal_c[,1:8]
  sp_a = colnames(all_pre_lgfd_focal_c)[8+i]
  data_t = data.frame(cbind(lgfd = all_pre_lgfd_focal_c[,8+i], survive = all_pre_ab_c[,8+i],
                            real_data = all_pre_lgfd_focal_real_pred[,8+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_lgfd_focal = rbind(all_pre_ab_2, all_pre_ab_lgfd_focal)
  
}

all_pre_ab_lgfd_focal$lgfd = as.numeric(all_pre_ab_lgfd_focal$lgfd)
all_pre_ab_lgfd_focal$survive = as.numeric(all_pre_ab_lgfd_focal$survive)

##### abs(FD) prediction based on focal species mean in the plot #####
all_pre_absfd_focal = all_pre_ablgfd
all_pre_ablgfd$N_amount = as.numeric(all_pre_ablgfd$N_amount)
all_pre_absfd_focal_real_pred = cbind(all_pre_absfd_focal[,c(1:8)], 
                                      ifelse(is.na(all_pre_absfd_focal[,c(9:ncol(all_pre_absfd_focal))]),
                                             0, 1))

all_pre_absfd_focal$N_amount = as.numeric(all_pre_absfd_focal$N_amount)
all_pre_absfd_focal_probability = all_pre_absfd_focal
cofs_r_all = data.frame()
sp_names_c1 = c()

modfitting = function(x){
  #x = 1
  data_absfd_sp_1 = inter_all_merge_justclear %>% filter(sp_bio_i == sp_names[x])
  data_absfd_sp = data_absfd_sp_1 %>% group_by(plot, N_type, N_amount, pH, P, K) %>%
    summarise_at(vars(ablgfd), c(mean, sd), na.rm = T)
  colnames(data_absfd_sp)[6:7] = c('absfd', 'absfd_se')
  if (length(unique(data_absfd_sp$N_amount)) > 1 &
      length(unique(data_absfd_sp$P)) > 1 &
      length(unique(data_absfd_sp$N_type)) > 1) {
    mod_1 = lm(absfd ~ N_amount + pH + P + N_type,
               data = data_absfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else if (length(unique(data_absfd_sp$N_amount)) > 1 &
             length(unique(data_absfd_sp$P)) > 1) {
    mod_1 = lm(absfd ~ N_amount + pH + P,
               data = data_absfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  }  else if (length(unique(data_absfd_sp$N_amount)) > 1) {
    mod_1 = lm(absfd ~ N_amount + pH,
               data = data_absfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else {results = NA}
  return(results)
}


modfitting_2 = function(x){
  #x = 1
  data_absfd_sp_1 = inter_all_merge_justclear %>% filter(sp_bio_i == sp_names[x])
  data_absfd_sp = data_absfd_sp_1 %>% group_by(plot, N_amount, pH, P, K) %>%
    summarise_at(vars(ablgfd), c(mean, sd), na.rm = T)
  colnames(data_absfd_sp)[6:7] = c('absfd', 'absfd_se')
  if (length(unique(data_absfd_sp$N_amount)) > 1 &
      length(unique(data_absfd_sp$P)) > 1) {
    mod_1 = lm(absfd ~ N_amount + pH + P,
               data = data_absfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else if (length(unique(data_absfd_sp$N_amount)) > 1 &
             length(unique(data_absfd_sp$P)) > 1) {
    mod_1 = lm(absfd ~ N_amount + pH + P,
               data = data_absfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  }  else if (length(unique(data_absfd_sp$N_amount)) > 1) {
    mod_1 = lm(absfd ~ N_amount + pH,
               data = data_absfd_sp)
    cofs = data.frame(summary(mod_1)$coefficients)
    results = list(mod = mod_1, cofs = cofs, species = sp_names[x])
  } else {results = NA}
  return(results)
}


sp_names_c1 = c()

mod_fit_results = lapply(c(1:length(sp_names)), function(i){
  modfitting_2(x = i)
  
})


absfd_pre_l = lapply(mod_fit_results, function(dd1){
  #dd1 = mod_fit_results[[1]]
  if (!sum(is.na(dd1))) {
    cofs = dd1$cofs
    mod_1 = dd1$mod
    cofs_all = mod_1$coefficients
    species = dd1$species
    if (length(cofs_all) == 6) {
      x1 = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('absfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$absfd),]$absfd = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type'))
      x = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'pH', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('absfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$absfd) & x1$N_type %in% c(0, N_type_value),]$absfd = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'pH', 'P'))
      x = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'pH', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('absfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$absfd),]$absfd = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'pH'))
      x = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'pH')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('absfd','pH')
      colnames(x)[3] = 'pH'
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$absfd),]$absfd = r_pre
      
    } else {
      r_pre = NA
      x1 = NA
      
    }
  } else {
    r_pre = NA
    x1 = NA
  }
  return(x1)
})


names(absfd_pre_l) = sp_names

sp_names_c = names(which(!is.na(absfd_pre_l)))                     

for (i in 1:length(sp_names_c)) {
  all_pre_absfd_focal[,sp_names_c[i]] = absfd_pre_l[sp_names_c[i]][[1]]$absfd 
}


### predicted fd ~ survivor in the plot
all_pre_absfd_focal_c = all_pre_absfd_focal %>% select(c(colnames(all_pre_absfd_focal)[1:8], sp_names_c))

### glmer for predicted fd ~ survivor in the plot in different species
all_pre_absfd_focal_c = all_pre_absfd_focal %>% 
  select(c(colnames(all_pre_absfd_focal)[1:8], sp_names_c))

save(all_pre_absfd_focal_c,
     file = 'results analysing prior/Plot_code_2025_04/all_pre_absfd_focal_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
all_pre_ab_absfd_focal = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_absfd_focal_1 = all_pre_absfd_focal_c[,1:8]
  sp_a = colnames(all_pre_absfd_focal_c)[8+i]
  data_t = data.frame(cbind(ablgfd = all_pre_absfd_focal_c[,8+i], survive = all_pre_ab_c[,8+i],
                            real_data = all_pre_absfd_focal_real_pred[,8+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_absfd_focal = rbind(all_pre_ab_2, all_pre_ab_absfd_focal)
  
}

all_pre_ab_absfd_focal$ablgfd = as.numeric(all_pre_ab_absfd_focal$ablgfd)
all_pre_ab_absfd_focal$survive = as.numeric(all_pre_ab_absfd_focal$survive)


#### merge all the metrics to analyze ####
all_pre_ra_e_long = all_pre_ra_e %>% tidyr::pivot_longer(cols = Rum.ace:Ver.cha,
                                                         names_to = c("species"),
                                                         values_to = "ra_e") %>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)
all_pre_ra_m_long = all_pre_ra_m %>% tidyr::pivot_longer(cols = Rum.ace:Ver.cha,
                                                         names_to = c("species"),
                                                         values_to = "ra_m")%>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)
all_pre_loss_all_long = all_pre_loss_all %>% tidyr::pivot_longer(cols = Rum.ace:Ver.cha,
                                                                 names_to = c("species"),
                                                                 values_to = "loss_all_year")%>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)
all_pre_loss_obs_all_long = all_pre_loss_obs_all %>% tidyr::pivot_longer(cols = Rum.ace:Ver.cha,
                                                                 names_to = c("species"),
                                                                 values_to = "n_obs")%>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)

all_pre_loss_end_long = all_pre_loss_end %>% tidyr::pivot_longer(cols = Rum.ace:Ver.cha,
                                                                 names_to = c("species"),
                                                                 values_to = "loss_end_year")%>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)

all_pre_ab_lgfd_focal = all_pre_ab_lgfd_focal %>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)
all_pre_ab_absfd_focal = all_pre_ab_absfd_focal %>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)
all_pre_ab_r = all_pre_ab_r %>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)
all_pre_ab_r_nlm = all_pre_ab_r_nlm %>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)
all_pre_ab_r_rant = all_pre_ab_r_rant %>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)
all_pre_ab_nd_focal = all_pre_ab_nd_focal %>% 
  tidyr::unite('plot_species', c('plot', 'species'), remove = F)

all_pre_ab_merge_focal = all_pre_ab_lgfd_focal %>% 
  left_join(all_pre_ra_m_long[,c('plot_species', 'ra_m')],
            by = 'plot_species') %>% 
  left_join(all_pre_ra_e_long[,c('plot_species', 'ra_e')],
            by = 'plot_species') %>% 
  left_join(all_pre_loss_all_long[,c('plot_species', 'loss_all_year')],
            by = 'plot_species') %>% 
  left_join(all_pre_loss_end_long[,c('plot_species', 'loss_end_year')],
            by = 'plot_species') %>% 
  left_join(all_pre_ab_r[,c('plot_species',
                            "r")],
            by = 'plot_species') %>% 
  left_join(all_pre_ab_r_nlm[,c('plot_species',
                            "r_nlm")],
            by = 'plot_species') %>% 
  left_join(all_pre_ab_r_rant[,c('plot_species',
                            "r_rant")],
            by = 'plot_species') %>% 
  left_join(all_pre_ab_nd_focal[,c('plot_species',
                                   "nd")],
            by = 'plot_species') %>% 
  left_join(all_pre_ab_absfd_focal[,c('plot_species',
                                      "ablgfd")],
            by = 'plot_species') 

save(all_pre_ab_merge_focal,
     file = 'results analysing prior/Plot_code_2025_04/all_pre_ab_merge_focal_ricker_logn1.rdata')

#all_pre_ab_merge_focal = all_pre_ab_merge_focal %>% 
 # left_join(all_pre_loss_obs_all_long[,c('plot_species', 'n_obs')],
   #         by = 'plot_species')
#
##### ND & FD & competition coefficients: species pair prediction
sp_pair_name = unique(inter_all_merge_justclear_compare$sp_bio_pair)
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
  data_fd_sp = inter_all_merge_justclear_compare %>% filter(sp_bio_pair == sp_pair_name[i])
  
  if (length(unique(data_fd_sp$N_amount)) > 1 & length(unique(data_fd_sp$P)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH + P,
               data = data_fd_sp)
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_pH = cofs['pH',]$Pr...t..
    p_p = cofs['p',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_pH) & !is.na(p_p)) {
      x = all_pre_fd_pair %>% select(c('N_amount', 'pH', 'P'))
      colnames(x)[2] = 'pH'
      x$P = as.factor(x$P)
      fd_pre = predict(mod_1, x)
    } else if (!is.na(p_n) & !is.na(p_pH)) {
      mod_1 = lm(lgfd ~ N_amount + pH,
                 data = data_fd_sp)
      x = all_pre_fd_pair %>% select(c('N_amount', 'pH'))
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
    p_pH = cofs['pH',]$Pr...t..
    p_p = cofs['p',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_pH)) {
      x = all_pre_fd_pair %>% select(c('N_amount', 'pH'))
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
  data_nd_sp = inter_all_merge_justclear_compare %>% filter(sp_bio_pair == sp_pair_name[i])
  
  if (length(unique(data_nd_sp$N_amount)) > 1 & length(unique(data_nd_sp$P)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH + P,
               data = data_nd_sp)
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_pH = cofs['pH',]$Pr...t..
    p_p = cofs['p',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_pH) & !is.na(p_p)) {
      x = all_pre_nd_pair %>% select(c('N_amount', 'pH', 'P'))
      colnames(x)[2] = 'pH'
      x$P = as.factor(x$P)
      nd_pre = predict(mod_1, x)
    } else if (!is.na(p_n) & !is.na(p_pH)) {
      mod_1 = lm(nd ~ N_amount + pH,
                 data = data_nd_sp)
      x = all_pre_nd_pair %>% select(c('N_amount', 'pH'))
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
    p_pH = cofs['pH',]$Pr...t..
    p_p = cofs['p',]$Pr...t..
    
    if (!is.na(p_n) & !is.na(p_pH)) {
      x = all_pre_nd_pair %>% select(c('N_amount', 'pH'))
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
all_pre_ab_ndfd_pair_1 = all_pre_ab_ndfd_pair %>% group_by(plot, dim, pH, treat, sr_all, yield_cut1, N_amount,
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
