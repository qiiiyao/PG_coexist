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
source("D:/R projects/Park Grass/data preparation/data prepa wzy/data preparation for abcd_sp_rare_fg.R")
source("D:/R projects/Park Grass/data preparation/data prepa wzy/data preparation for longul_sp_rare_fg.R")
rm(all_abcd_sp_withfym)

#### load data derived from best model: ricker_log
setwd("D:/R projects/Park Grass")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_rant.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_rant.rdata")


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
sp_names = sort(unique(inter_all_merge_justclear_s$sp_bio_i))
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
all_pre_persis = cbind(all_pre, sp_oc)

## Recent
for (i in c(1:length(all_abcd_sp))) {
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
for (i in c(1:length(all_longu_sp))) {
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
for (i in c(1:length(all_longl_sp))) {
  #i = 1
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
all_pre_ab[,9:ncol(all_pre_ab)][is.na(all_pre_ab[,9:ncol(all_pre_ab)])] = 0
all_pre_ab[,9:ncol(all_pre_ab)][all_pre_ab[,9:ncol(all_pre_ab)] != 0] = 1

save(all_pre_ra_m,
     file = 'results analysing prior/Plot_code_2025_01/all_pre_ra_m.rdata')
save(all_pre_r,
     file = 'results analysing prior/Plot_code_2025_01/all_pre_raw_r.rdata')
save(all_pre_r_rant,
     file = 'results analysing prior/Plot_code_2025_01/all_pre_raw_r_rant.rdata')
save(all_pre_ablgfd,
     file = 'results analysing prior/Plot_code_2025_01/all_pre_raw_ablgfd.rdata')
save(all_pre_lgfd,
     file = 'results analysing prior/Plot_code_2025_01/all_pre_raw_lgfd.rdata')
save(all_pre_ND,
     file = 'results analysing prior/Plot_code_2025_01/all_pre_raw_ND.rdata')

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
cofs_pre_r_sp = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  data_t = data.frame(cbind(r = all_pre_r_c[,8+i], survive = all_pre_ab_c[,8+i]))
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
all_pre_r_c = all_pre_r %>% select(c(colnames(all_pre_r)[1:8], sp_names_c))

save(all_pre_r_c,
     file = 'results analysing prior/Plot_code_2025_01/all_pre_r_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
all_pre_ab_r = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 32
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_r_1 = all_pre_r_c[,1:8]
  sp_a = colnames(all_pre_r_c)[8+i]
  data_t = data.frame(cbind(r = all_pre_r_c[,sp_names_c[i]], survive = all_pre_ab_c[,sp_names_c[i]],
                            real_data = all_pre_r_real_pred[,sp_names_c[i]]))
  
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
     file = 'results analysing prior/Plot_code_2025_01/all_pre_r_rant_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
all_pre_ab_r_rant = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_r_rant_1 = all_pre_r_rant_c[,1:8]
  sp_a = colnames(all_pre_r_rant_c)[8+i]
  data_t = data.frame(cbind(r_rant = all_pre_r_rant_c[,sp_names_c[i]], survive = all_pre_ab_c[,sp_names_c[i]],
                            real_data = all_pre_r_rant_real_pred[,sp_names_c[i]]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_r_rant = rbind(all_pre_ab_2, all_pre_ab_r_rant)
  
}

all_pre_ab_r_rant$r_rant = as.numeric(all_pre_ab_r_rant$r_rant)
all_pre_ab_r_rant$survive = as.numeric(all_pre_ab_r_rant$survive)


library(lme4)
mod_r_rant_ab_sp = glmer(survive ~ r_rant + (1|species), data = all_pre_ab_r_rant,
                         family = binomial(link = 'logit'))
summary(mod_r_rant_ab_sp)

mod_r_rant_ab_sp_1 = glmer(survive ~ r_rant + (1|plot), data = all_pre_ab_r_rant,
                           family = binomial(link = 'logit'))
summary(mod_r_rant_ab_sp_1)

plot(all_pre_ab_r_rant$r_rant, jitter(all_pre_ab_r_rant$survive))
library(MuMIn)
??r.squaredGLMM # what is it doing?
r.squaredGLMM(mod_r_ab_sp)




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
     file = 'results analysing prior/Plot_code_2025_01/all_pre_nd_focal_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_nd_focal_1 = all_pre_nd_focal_c[,1:8]
  sp_a = colnames(all_pre_nd_focal_c)[8+i]
  data_t = data.frame(cbind(nd = all_pre_nd_focal_c[,sp_names_c[i]],
                            survive = all_pre_ab_c[,sp_names_c[i]],
                            real_data = all_pre_nd_focal_real_pred[,sp_names_c[i]]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_nd_focal = rbind(all_pre_ab_2, all_pre_ab_nd_focal)
  
}

all_pre_ab_nd_focal$nd = as.numeric(all_pre_ab_nd_focal$nd)
all_pre_ab_nd_focal$survive = as.numeric(all_pre_ab_nd_focal$survive)

mod_nd_focal_ab_sp = glmer(survive ~ nd + (1|species) + (1|plot),
                           data = all_pre_ab_nd_focal,
                           family = binomial(link = 'logit'))
summary(mod_nd_focal_ab_sp)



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
     file = 'results analysing prior/Plot_code_2025_01/all_pre_lgfd_focal_c.rdata')
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
all_pre_ab_lgfd_focal = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_lgfd_focal_1 = all_pre_lgfd_focal_c[,1:8]
  sp_a = colnames(all_pre_lgfd_focal_c)[8+i]
  data_t = data.frame(cbind(lgfd = all_pre_lgfd_focal_c[,sp_names_c[i]],
                            survive = all_pre_ab_c[,sp_names_c[i]],
                            real_data = all_pre_lgfd_focal_real_pred[,sp_names_c[i]]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_lgfd_focal = rbind(all_pre_ab_2, all_pre_ab_lgfd_focal)
  
}



all_pre_ra_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:8], sp_names_c))
all_pre_ra_lgfd_focal = data.frame()

for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ra_1 = all_pre_ra_c[,1:8]
  all_pre_lgfd_focal_1 = all_pre_lgfd_focal_c[,1:8]
  sp_a = colnames(all_pre_lgfd_focal_c)[8+i]
  data_t = data.frame(cbind(lgfd = all_pre_lgfd_focal_c[,sp_names_c[i]],
                            survive = all_pre_ra_c[,sp_names_c[i]]))
  
  all_pre_ra_2 = cbind(all_pre_ra_1, species = sp_a, data_t)
  
  all_pre_ra_lgfd_focal = rbind(all_pre_ra_2, all_pre_ra_lgfd_focal)
  
}

all_pre_ab_lgfd_focal$lgfd = as.numeric(all_pre_ab_lgfd_focal$lgfd)
all_pre_ab_lgfd_focal$survive = as.numeric(all_pre_ab_lgfd_focal$survive)

mod_lgfd_focal_ab_sp = glmer(survive ~ lgfd + (1|plot) + (1|species),
                             data = all_pre_ab_lgfd_focal,
                             family = binomial(link = 'logit'))
summary(mod_lgfd_focal_ab_sp)

plot(all_pre_ab_lgfd_focal$lgfd, jitter(all_pre_ab_lgfd_focal$survive))
library(MuMIn)
??r.squaredGLMM # what is it doing?
r.squaredGLMM(mod_nd_focal_ab_sp)
all_pre_ra_lgfd_focal$survive = as.numeric(all_pre_ra_lgfd_focal$survive)

plot(all_pre_ra_lgfd_focal$lgfd, jitter(log(all_pre_ra_lgfd_focal$survive+0.01)), xlim = c(-0.25, 0.2)) 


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
     file = 'results analysing prior/Plot_code_2025_01/all_pre_absfd_focal_c.rdata')
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:8], sp_names_c))
all_pre_ab_absfd_focal = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:8]
  all_pre_absfd_focal_1 = all_pre_absfd_focal_c[,1:8]
  sp_a = colnames(all_pre_absfd_focal_c)[8+i]
  data_t = data.frame(cbind(ablgfd = all_pre_absfd_focal_c[,sp_names_c[i]],
                            survive = all_pre_ab_c[,sp_names_c[i]],
                            real_data = all_pre_absfd_focal_real_pred[,sp_names_c[i]]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_absfd_focal = rbind(all_pre_ab_2, all_pre_ab_absfd_focal)
  
}

all_pre_ra_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:8], sp_names_c))
all_pre_ra_absfd_focal = data.frame()

for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ra_1 = all_pre_ra_c[,1:8]
  all_pre_absfd_focal_1 = all_pre_absfd_focal_c[,1:8]
  sp_a = colnames(all_pre_absfd_focal_c)[sp_names_c[i]]
  data_t = data.frame(cbind(ablgfd = all_pre_absfd_focal_c[,sp_names_c[i]],
                            survive = all_pre_ra_c[,sp_names_c[i]]))
  
  all_pre_ra_2 = cbind(all_pre_ra_1, species = sp_a, data_t)
  
  all_pre_ra_absfd_focal = rbind(all_pre_ra_2, all_pre_ra_absfd_focal)
  
}

all_pre_ab_absfd_focal$ablgfd = as.numeric(all_pre_ab_absfd_focal$ablgfd)
all_pre_ab_absfd_focal$survive = as.numeric(all_pre_ab_absfd_focal$survive)

mod_absfd_focal_ab_sp = glmer(survive ~ ablgfd + (1|plot) + (1|species),
                              data = all_pre_ab_absfd_focal,
                              family = binomial(link = 'logit'))
summary(mod_absfd_focal_ab_sp)

plot(all_pre_ab_absfd_focal$ablgfd, jitter(all_pre_ab_absfd_focal$survive))
library(MuMIn)
??r.squaredGLMM # what is it doing?
r.squaredGLMM(mod_nd_focal_ab_sp)
all_pre_ra_absfd_focal$survive = as.numeric(all_pre_ra_absfd_focal$survive)

plot(all_pre_ra_absfd_focal$ablgfd, jitter(log(all_pre_ra_absfd_focal$survive+0.01)), xlim = c(-0.25, 0.2)) 



##### merge all the metrics to analyze #####
all_pre_ab_merge_focal = cbind(all_pre_ab_lgfd_focal[,1:9], r = all_pre_ab_r$r,
                               r_rant = all_pre_ab_r_rant$r_rant,
                               nd_focal = all_pre_ab_nd_focal$nd,
                               lgfd_focal = all_pre_ab_lgfd_focal$lgfd,
                               ablgfd_focal = all_pre_ab_absfd_focal$ablgfd,
                               survive = all_pre_ab_lgfd_focal$survive,
                               real_data = all_pre_ab_lgfd_focal$real_data)
save(all_pre_ab_merge_focal,
     file = 'results analysing prior/Plot_code_2025_01/all_pre_ab_merge_focal_ricker_logn1.rdata')


#### Calculating the temporal trends ####
load("results analysing prior/Plot_code_2025_01/all_pre_ab_merge_focal_ricker_logn1.rdata")
all_ran_t = read.csv("model_comparison/species_level/r_modified_by_ran_t/all_ran_t_data.csv",
                     header = T) %>% filter(model == 'ricker_log') %>% select(c('variable',
                                                                                'mean',
                                                                                'plot',
                                                                                'sp_i',
                                                                                'model'))


years_recent_l = sapply(all_abcd_sp,
               function(x){
                 year1 = sort(unique(x$year))
               })
colnames(years_recent_l) = unlist(sapply(all_abcd_sp,
                               function(x){
                                 plot1 = unique(x$plot)
                               }))
years_recent = unique(as.numeric(years_recent_l))
years_longu_l = sapply(all_longu_sp,
                      function(x){
                        year1 = sort(unique(x$year))
                      })
names(years_longu_l) = unlist(sapply(all_longu_sp,
                                         function(x){
                                           plot1 = unique(x$fakeplot_u)
                                         }))
years_longu = unique(unlist(years_longu_l))
years_longl_l = sapply(all_longl_sp,
                     function(x){
                       year1 = sort(unique(x$year))
                     })
names(years_longl_l) = unlist(sapply(all_longl_sp,
                                     function(x){
                                       plot1 = unique(x$fakeplot_l)
                                     }))
years_longl = unique(unlist(years_longl_l))
years_merge = sort(unique(c(years_recent, years_longu, years_longl)))

years_recent_df = data.frame(plot = colnames(years_recent_l), 
                          years = paste(years_recent_l[,1], collapse = ','))
years_longu_df = data.frame(plot = names(years_longu_l), 
                          years = sapply(years_longu_l, function(x){
                            y = paste(x, collapse = ',')
                          }))
years_longl_df = data.frame(plot = names(years_longl_l), 
                            years = sapply(years_longl_l, function(x){
                              y = paste(x, collapse = ',')
                            }))
years_all_df = rbind(years_recent_df, years_longu_df, years_longl_df)

all_ran_t$time = unlist(sapply(all_ran_t$variable,
                               function(x){
                                 y = regmatches(x,
                                                regexec("[0-9]+",
                                                        x))}))

all_ran_t_2 = all_ran_t %>% left_join(years_all_df, by = 'plot')
all_ran_t_2$year = apply(all_ran_t_2, 1, function(x){
  #x = all_ran_t_2[2,]
  year1 = str_split(x['years'], ',')[[1]]
  if (sum(c("1991", "1992", "1993", "1994", "1995",
        "1996", "1997", "1998", "1999", "2000") %in% year1) > 1) {
    if (which(year1 == '1991') > 1 & 
        as.numeric(x['time']) >= (which(year1 == '1991')-1) ) {
      year = year1[as.numeric(x['time'])+1]
    } else {
      year = year1[as.numeric(x['time'])]
    }
    
  } else {
    year = year1[as.numeric(x['time'])]
  }
  
})

all_ran_t_2$plot_sp = paste(all_ran_t_2$plot,
                            all_ran_t_2$sp_i,
                            sep = '_')


years_pre_ab_merge_focal = lapply(years_merge, function(x){
  #x = years_merge[[1]]
  year1 = x
  posi_recent = grep(year1, years_recent_l)
  posi_longl = grep(year1, years_longl_l)
  posi_longu = grep(year1, years_longu_l)
  
  if (length(posi_recent) > 0){
    sps_recent = unique(unlist(sapply(all_abcd_sp[1:length(posi_recent)],
                       function(x){
                         dat1 = x[x$year == year1, ]
                         colnames(x)[6:ncol(x)]
                       })))
    survive_recent = data.table::rbindlist(lapply(all_abcd_sp,
                                                 function(x){
                                                   # x = all_abcd_sp[[28]]
                                                   dat1 = x[x$year == year1, ]
                                                   dd = ifelse(dat1[,6:ncol(dat1)]>0, 1, 0)
                                                   dat2 = data.frame(year = dat1$year,
                                                                     plot = dat1$plot,
                                                                     species = colnames(dd),
                                                                     survive = as.numeric(dd))
                                                 }))
    plots_recent = sapply(all_abcd_sp[1:length(posi_recent)],
                         function(x){
                           dat1 = unique(x[x$year == year1, 'plot'])
                           
                         })
  } else {sps_recent = NULL
  plots_recent = NULL }
  if (length(posi_longl) > 0){
    sps_longl = unique(unlist(sapply(all_longl_sp[posi_longl],
                       function(x){
                         # x = all_longl_sp[[1]]
                         dat1 = x[x$year == year1, ]
                         colnames(dat1)[6:ncol(dat1)]
                       })))
    survive_longl = data.table::rbindlist(lapply(all_longl_sp[posi_longl],
                                     function(x){
                                       # x = all_longl_sp[[1]]
                                       dat1 = x[x$year == year1, ]
                                       dd = ifelse(dat1[,6:ncol(dat1)]>0, 1, 0)
                                       dat2 = data.frame(year = dat1$year,
                                                         plot = dat1$fakeplot_l,
                                                         species = colnames(dd),
                                                         survive = as.numeric(dd))
                                     }))
    plots_longl = sapply(all_longl_sp[posi_longl],
                         function(x){
                           dat1 = unique(x[x$year == year1, 'fakeplot_l'])
                           
                         })
  } else {sps_longl = NULL
  plots_longl = NULL }
  if (length(posi_longu) > 0){
    sps_longu = unique(unlist(sapply(all_longu_sp[posi_longu],
                       function(x){
                         dat1 = x[x$year == year1, ]
                         colnames(dat1)[5:ncol(dat1)]
                       })))
    survive_longu = data.table::rbindlist(lapply(all_longu_sp[posi_longu],
                                                 function(x){
                                                   # x = all_longu_sp[[1]]
                                                   dat1 = x[x$year == year1, ]
                                                   dd = ifelse(dat1[,5:ncol(dat1)]>0, 1, 0)
                                                   dat2 = data.frame(year = dat1$year,
                                                                     plot = dat1$fakeplot_u,
                                                                     species = colnames(dd),
                                                                     survive = as.numeric(dd))
                                                 }))
    plots_longu = sapply(all_longu_sp[posi_longu],
                         function(x){
                           dat1 = unique(x[x$year == year1, 'fakeplot_u'])
                           
                         })
  } else {sps_longu = NULL
  plots_longu = NULL }
  
  sps_merge = sort(unique(c(sps_recent, sps_longl, sps_longu)))
  plots_merge = sort(unique(c(plots_recent, plots_longl, plots_longu)))
  survive_merge = rbind(survive_longl, survive_longu, survive_recent)
  survive_merge$year_plot_sp = paste(survive_merge$year, survive_merge$plot,
                                     survive_merge$species, sep = '_')
  
  inter_all_merge_justclear_s = inter_all_merge_justclear %>%
    filter(plot %in% plots_merge & 
             sp_bio_i %in% sps_merge & 
             sp_bio_j %in% sps_merge) %>% 
    group_by(plot,N_type, N_amount, P, fg_i, sp_bio_i) %>%
    summarise_at(vars('r_i', 'nd', 'fd',
                      'lgfd', 'ablgfd'),
                 mean, na.rm = T) %>% 
    mutate(plot_sp = paste(plot, sp_bio_i, sep = '_'))
  
  year1_pre_ab_merge_focal = all_pre_ab_merge_focal %>% filter(plot %in% plots_merge & 
                                                               species %in% sps_merge) %>% 
    mutate(year = year1, plot_sp = paste(plot, species, sep = '_')) %>% 
    left_join(inter_all_merge_justclear_s[,c('r_i', 'nd', 'fd',
                                          'lgfd', 'ablgfd', 'plot_sp')],
              by = 'plot_sp') 
  year1_ran_t_2 = all_ran_t_2 %>% filter(year == year1)
  year2_pre_ab_merge_focal = year1_pre_ab_merge_focal %>% 
    left_join(year1_ran_t_2[,c('mean','plot_sp')], by = 'plot_sp') %>%
    select(!(r:ablgfd_focal)) %>% 
    rename(rant = mean) %>% mutate(r_rant = r_i+rant)
  colnames(year2_pre_ab_merge_focal)[which(colnames(year2_pre_ab_merge_focal) %in%
                                           c("r_i", "nd", "fd", "lgfd", "ablgfd"))] = 
    c('r', 'nd_focal', 'fd_focal', 'lgfd_focal', 'ablgfd_focal')
  year2_pre_ab_merge_focal$year_plot_sp = paste(year2_pre_ab_merge_focal$year,
                                                year2_pre_ab_merge_focal$plot_sp,
                                                sep = '_')
  # merge the real absence and presence dynamics in the data
  year3_pre_ab_merge_focal = year2_pre_ab_merge_focal %>% 
    left_join(survive_merge[,c('year_plot_sp', 'survive')],
              by = 'year_plot_sp') %>% select(!contains("survive.x")) %>% 
    rename(survive = survive.y)
  
  return(year3_pre_ab_merge_focal)
})

save(years_pre_ab_merge_focal,
     file = 'results analysing prior/Plot_code_2025_01/years_pre_ab_merge_focal_ricker_logn1.rdata')
