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


#### load data derived from best model: ricker_log
setwd("D:/R projects/Park Grass")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_rant.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_rant.rdata")

# Excluding FYM treatment
inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% filter(!is.na(dim))


inter_all_merge_sp_clear$plot_sp_pair = paste(inter_all_merge_sp_clear$plot,
                                              inter_all_merge_sp_clear$sp_bio_pair,
                                              sep = '_')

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
inter_all_merge_sp_clear$log.aii = log10(inter_all_merge_sp_clear$aii)
inter_all_merge_sp_clear$log.aij = log10(inter_all_merge_sp_clear$aij)

#### get the abs value of lgfd
inter_all_merge_sp_clear$lgfd = log10(inter_all_merge_sp_clear$fd)
inter_all_merge_sp_clear$ablgfd = abs(inter_all_merge_sp_clear$lgfd)
inter_all_merge_sp_clear$diff_nf= inter_all_merge_sp_clear$nd-inter_all_merge_sp_clear$ablgfd 

nrow(inter_all_merge_sp_clear)
str(inter_all_merge_sp_clear)

colnames(longu_background)[which(colnames(longu_background) %in% 'sr_all')] = 'sr'
colnames(longl_background)[which(colnames(longl_background) %in% 'sr_all')] = 'sr'
longl_background_1 = longl_background %>% select(colnames(abcd_background))
longu_background_1 = longu_background %>% select(colnames(abcd_background))
background_data = rbind(abcd_background, longl_background_1, 
                        longu_background_1)
background_data[background_data$treat == 'nil',]$treat = 'Nil'

################# Species level #####################
### r
source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
library(lme4)
library(lmerTest)
library(MuMIn)
str(inter_all_merge_sp_clear)
colnames(inter_all_merge_sp_clear)

inter_all_merge_sp_clear_s = inter_all_merge_sp_clear %>%
  group_by(plot,N_type, N_amount, P, fg_i, sp_bio_i) %>%
  summarise_at(vars('r_i', 'r_i_withran', 'nd', 'fd',
                    'lgfd', 'ablgfd',
                    'a_sensitive_ratio',
                    'rij_ratio'),
               mean, na.rm = T) %>% left_join(background_data,
                                              by = 'plot')
colnames(inter_all_merge_sp_clear_s)[which(colnames(inter_all_merge_sp_clear_s) == 'ph')] = 'pH'

inter_all_merge_sp_clear_s$sqrt.r_i = sqrt(inter_all_merge_sp_clear_s$r_i)
inter_all_merge_sp_clear_s$fg_i = as.factor(inter_all_merge_sp_clear_s$fg_i)
plot(inter_all_merge_sp_clear_s$r_i)

#### Create a predict data frame ####
sp_names = unique(inter_all_merge_sp_clear_s$sp_bio_i)
all_pre = background_data

plot_name = unique(inter_all_merge_sp_clear_s$plot)
all_pre = all_pre %>% filter(plot %in% plot_name)
sp_o = as.data.frame(cbind(plot_name,
                           matrix(nrow = length(plot_name),
                                  ncol = length(sp_names)+3)))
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
all_pre_r_rant = cbind(all_pre, sp_oc)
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
      r_rant = NA
      nd = NA
      fd = NA
      lgfd = NA
      ablgfd = NA
      a_sens_ratio = NA
      rij_ratio =NA
    } else {
      r = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                       inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$r_i
      r_rant = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                            inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$r_i_withran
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
      r_rant = NA
      nd = NA
      fd = NA
      lgfd = NA
      a_sens_ratio = NA
      rij_ratio =NA
    } else {
      r = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                       inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$r_i
      r_rant = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                            inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$r_i_withran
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
      r_rant = NA
      nd = NA
      fd = NA
      lgfd = NA
      a_sens_ratio = NA
      rij_ratio =NA
    } else {
      r = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                       inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$r_i
      r_rant = inter_all_merge_sp_clear_s[inter_all_merge_sp_clear_s$plot == plot_1 &
                                            inter_all_merge_sp_clear_s$sp_bio_i == sp_c[j],]$r_i_withran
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
all_pre_ab[,10:ncol(all_pre_ab)][is.na(all_pre_ab[,10:ncol(all_pre_ab)])] = 0
all_pre_ab[,10:ncol(all_pre_ab)][all_pre_ab[,10:ncol(all_pre_ab)] != 0] = 1

save(all_pre_ra_m,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_ra_m.rdata')
save(all_pre_r,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_raw_r.rdata')
save(all_pre_r_rant,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_raw_r_rant.rdata')
save(all_pre_ablgfd,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_raw_ablgfd.rdata')
save(all_pre_lgfd,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_raw_lgfd.rdata')
save(all_pre_ND,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_raw_ND.rdata')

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
all_pre_r_real_pred = cbind(all_pre_r[,c(1:9)], 
                            ifelse(is.na(all_pre_r[,c(10:ncol(all_pre_r))]), 0, 1))

all_pre_r$N_amount = as.numeric(all_pre_r$N_amount)
all_pre_r_probability = all_pre_r
cofs_r_all = data.frame()
sp_names_c1 = c()

modfitting = function(x){
  #x = 26
  data_r_sp = inter_all_merge_sp_clear_s %>%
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
  data_r_sp = inter_all_merge_sp_clear_s %>%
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
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r) & x1$N_type %in% c(0, N_type_value),]$r = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'ph'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'ph')) %>%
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
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r) & x1$N_type %in% c(0, N_type_value),]$r = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r),]$r = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_r %>% select(c(species, 'N_amount', 'ph'))
      x = all_pre_r %>% select(c(species, 'N_amount', 'ph')) %>%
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

save(all_pre_r_c,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_r_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
all_pre_ab_r = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:9]
  all_pre_r_1 = all_pre_r_c[,1:9]
  sp_a = colnames(all_pre_r_c)[9+i]
  data_t = data.frame(cbind(r = all_pre_r_c[,9+i], survive = all_pre_ab_c[,9+i],
                            real_data = all_pre_r_real_pred[,9+i]))
  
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
all_pre_r_rant_real_pred = cbind(all_pre_r_rant[,c(1:9)], 
                                 ifelse(is.na(all_pre_r_rant[,c(10:ncol(all_pre_r_rant))]), 0, 1))

all_pre_r_rant$N_amount = as.numeric(all_pre_r_rant$N_amount)
all_pre_r_rant_probability = all_pre_r_rant
cofs_r_all = data.frame()
sp_names_c1 = c()

modfitting = function(x){
  #x = 25
  data_r_sp = inter_all_merge_sp_clear_s %>%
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
  data_r_sp = inter_all_merge_sp_clear_s %>%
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
      x1 = all_pre_r_rant %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_r_rant %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r_rant','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_rant_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r_rant),]$r_rant = r_rant_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_r_rant %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_r_rant %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('r_rant','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_rant_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r_rant) & x1$N_type %in% c(0, N_type_value),]$r_rant = r_rant_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_r_rant %>% select(c(species, 'N_amount', 'ph', 'P'))
      x = all_pre_r_rant %>% select(c(species, 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('r_rant','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_rant_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$r_rant),]$r_rant = r_rant_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_r_rant %>% select(c(species, 'N_amount', 'ph'))
      x = all_pre_r_rant %>% select(c(species, 'N_amount', 'ph')) %>%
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
all_pre_r_rant_c = all_pre_r_rant %>% select(c(colnames(all_pre_r_rant)[1:9], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
cofs_pre_r_sp = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  data_t = data.frame(cbind(r = all_pre_r_rant_c[,9+i], survive = all_pre_ab_c[,9+i]))
  data_t$r = as.numeric(data_t$r)
  data_t$survive = as.numeric(data_t$survive)
  
  mod_r_ab = glm(survive ~ r, data = data_t, family = binomial(link = 'logit'))
  cofs = data.frame(summary(mod_r_ab)$coefficients)
  p_r = cofs['r_rant',]$Pr...z..
  estimate = cofs['r_rant',]$Estimate
  
  cofs_1 = cbind(species = sp_names_c[i], cofs)
  cofs_pre_r_sp = rbind(cofs_pre_r_sp, cofs_1)
  if (p_r > 0.05) {print(i)}
  
}

### glmer for_rant predicted r_rant ~ survivor in the plot in different species
all_pre_r_rant_c = all_pre_r_rant %>% select(c(colnames(all_pre_r_rant)[1:9], sp_names_c))

save(all_pre_r_rant_c,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_r_rant_c.rdata')

all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
all_pre_ab_r_rant = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:9]
  all_pre_r_rant_1 = all_pre_r_rant_c[,1:9]
  sp_a = colnames(all_pre_r_rant_c)[9+i]
  data_t = data.frame(cbind(r_rant = all_pre_r_rant_c[,9+i], survive = all_pre_ab_c[,9+i],
                            real_data = all_pre_r_rant_real_pred[,9+i]))
  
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
all_pre_nd_focal_real_pred = cbind(all_pre_nd_focal[,c(1:9)], 
                                   ifelse(is.na(all_pre_nd_focal[,c(10:ncol(all_pre_nd_focal))]), 0, 1))

all_pre_nd_focal$N_amount = as.numeric(all_pre_nd_focal$N_amount)
all_pre_nd_focal_probability = all_pre_nd_focal
cofs_r_all = data.frame()
sp_names_c1 = c()

modfitting = function(x){
  #x = 26
  data_nd_sp_1 = inter_all_merge_sp_clear %>% filter(sp_bio_i == sp_names[x])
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
  data_nd_sp_1 = inter_all_merge_sp_clear %>% filter(sp_bio_i == sp_names[x])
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
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd),]$nd = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd) & x1$N_type %in% c(0, N_type_value),]$nd = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd),]$nd = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph')) %>%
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
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd),]$nd = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd) & x1$N_type %in% c(0, N_type_value),]$nd = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('nd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$nd),]$nd = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph'))
      x = all_pre_nd_focal %>% select(c(species, 'N_amount', 'ph')) %>%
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

save(all_pre_nd_focal_c,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_nd_focal_c.rdata')
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:9]
  all_pre_nd_focal_1 = all_pre_nd_focal_c[,1:9]
  sp_a = colnames(all_pre_nd_focal_c)[9+i]
  data_t = data.frame(cbind(nd = all_pre_nd_focal_c[,9+i], survive = all_pre_ab_c[,9+i],
                            real_data = all_pre_nd_focal_real_pred[,9+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_nd_focal = rbind(all_pre_ab_2, all_pre_ab_nd_focal)
  
}

all_pre_ab_nd_focal$nd = as.numeric(all_pre_ab_nd_focal$nd)
all_pre_ab_nd_focal$survive = as.numeric(all_pre_ab_nd_focal$survive)

mod_nd_focal_ab_sp = glmer(survive ~ nd + (1|species) + (1|plot),
                           data = all_pre_ab_nd_focal,
                           family = binomial(link = 'logit'))
summary(mod_nd_focal_ab_sp)


plot(all_pre_ab_nd_focal$nd, jitter(all_pre_ab_nd_focal$survive))
library(MuMIn)
??r.squaredGLMM # what is it doing?
r.squaredGLMM(mod_nd_focal_ab_sp)

##### FD prediction based on focal species mean in the plot #####
all_pre_lgfd_focal = all_pre_lgfd
all_pre_lgfd$N_amount = as.numeric(all_pre_lgfd_focal$N_amount)
sp_names_c1 = c()
all_pre_lgfd_focal_real_pred = cbind(all_pre_lgfd_focal[,c(1:9)], 
                                     ifelse(is.na(all_pre_lgfd_focal[,c(10:ncol(all_pre_lgfd_focal))]), 0, 1))

all_pre_lgfd_focal$N_amount = as.numeric(all_pre_lgfd_focal$N_amount)
all_pre_lgfd_focal_probability = all_pre_lgfd_focal
cofs_r_all = data.frame()
sp_names_c1 = c()

modfitting = function(x){
  #x = 1
  data_lgfd_sp_1 = inter_all_merge_sp_clear %>% filter(sp_bio_i == sp_names[x])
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
  data_lgfd_sp_1 = inter_all_merge_sp_clear %>% filter(sp_bio_i == sp_names[x])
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
      x1 = all_pre_lgfd %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_lgfd %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('lgfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$lgfd),]$lgfd = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_lgfd %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_lgfd %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('lgfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$lgfd) & x1$N_type %in% c(0, N_type_value),]$lgfd = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_lgfd %>% select(c(species, 'N_amount', 'ph', 'P'))
      x = all_pre_lgfd %>% select(c(species, 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('lgfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$lgfd),]$lgfd = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_lgfd %>% select(c(species, 'N_amount', 'ph'))
      x = all_pre_lgfd %>% select(c(species, 'N_amount', 'ph')) %>%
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
  select(c(colnames(all_pre_lgfd_focal)[1:9], sp_names_c))
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
cofs_pre_fd_sp = data.frame()

for (i in 1:length(sp_names_c)) {
  #i = 1
  data_t = data.frame(cbind(lgfd = all_pre_lgfd_focal_c[,9+i], survive = all_pre_ab_c[,9+i]))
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
all_pre_lgfd_focal_c = all_pre_lgfd_focal %>% 
  select(c(colnames(all_pre_lgfd_focal)[1:9], sp_names_c))
save(all_pre_lgfd_focal_c,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_lgfd_focal_c.rdata')
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
all_pre_ab_lgfd_focal = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:9]
  all_pre_lgfd_focal_1 = all_pre_lgfd_focal_c[,1:9]
  sp_a = colnames(all_pre_lgfd_focal_c)[9+i]
  data_t = data.frame(cbind(lgfd = all_pre_lgfd_focal_c[,9+i], survive = all_pre_ab_c[,9+i],
                            real_data = all_pre_lgfd_focal_real_pred[,9+i]))
  
  all_pre_ab_2 = cbind(all_pre_ab_1, species = sp_a, data_t)
  
  all_pre_ab_lgfd_focal = rbind(all_pre_ab_2, all_pre_ab_lgfd_focal)
  
}

all_pre_ra_c = all_pre_ra_m %>% select(c(colnames(all_pre_ra_m)[1:9], sp_names_c))
all_pre_ra_lgfd_focal = data.frame()

for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ra_1 = all_pre_ra_c[,1:9]
  all_pre_lgfd_focal_1 = all_pre_lgfd_focal_c[,1:9]
  sp_a = colnames(all_pre_lgfd_focal_c)[9+i]
  data_t = data.frame(cbind(lgfd = all_pre_lgfd_focal_c[,9+i], survive = all_pre_ra_c[,9+i]))
  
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
all_pre_absfd_focal_real_pred = cbind(all_pre_absfd_focal[,c(1:9)], 
                                      ifelse(is.na(all_pre_absfd_focal[,c(10:ncol(all_pre_absfd_focal))]),
                                             0, 1))

all_pre_absfd_focal$N_amount = as.numeric(all_pre_absfd_focal$N_amount)
all_pre_absfd_focal_probability = all_pre_absfd_focal
cofs_r_all = data.frame()
sp_names_c1 = c()

modfitting = function(x){
  #x = 1
  data_absfd_sp_1 = inter_all_merge_sp_clear %>% filter(sp_bio_i == sp_names[x])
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
  data_absfd_sp_1 = inter_all_merge_sp_clear %>% filter(sp_bio_i == sp_names[x])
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
      x1 = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('absfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$absfd),]$absfd = r_pre 
      
    } else if (length(cofs_all) == 5) {
      N_type_value = gsub('N_type', '', names(cofs_all[which(is.na(cofs_all))]))
      x1 = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type'))
      x = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'ph', 'P', 'N_type')) %>%
        filter(is.na(.data[[species]]) & N_type %in% c(0, N_type_value))
      colnames(x1)[c(1,3)] = c('absfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      x$N_type = as.factor(x$N_type)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$absfd) & x1$N_type %in% c(0, N_type_value),]$absfd = r_pre   
      
    } else if (length(cofs_all) == 4) {
      x1 = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'ph', 'P'))
      x = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'ph', 'P')) %>%
        filter(is.na(.data[[species]]))
      colnames(x1)[c(1,3)] = c('absfd','pH')
      colnames(x)[3] = 'pH'
      x$P = as.factor(x$P)
      r_pre = try(predict(mod_1, x), T)
      x1[is.na(x1$absfd),]$absfd = r_pre
      
    } else if (length(cofs_all) == 3) {
      x1 = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'ph'))
      x = all_pre_absfd_focal %>% select(c(species, 'N_amount', 'ph')) %>%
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
all_pre_absfd_focal_c = all_pre_absfd_focal %>% 
  select(c(colnames(all_pre_absfd_focal)[1:9], sp_names_c))
save(all_pre_absfd_focal_c,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_absfd_focal_c.rdata')
all_pre_ab_c = all_pre_ab %>% select(c(colnames(all_pre_ab)[1:9], sp_names_c))
all_pre_ab_absfd_focal = data.frame()
for (i in 1:length(sp_names_c)) {
  #i = 1
  all_pre_ab_1 = all_pre_ab_c[,1:9]
  all_pre_absfd_focal_1 = all_pre_absfd_focal_c[,1:9]
  sp_a = colnames(all_pre_absfd_focal_c)[9+i]
  data_t = data.frame(cbind(ablgfd = all_pre_absfd_focal_c[,9+i], survive = all_pre_ab_c[,9+i],
                            real_data = all_pre_absfd_focal_real_pred[,9+i]))
  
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
all_pre_ab_merge_focal = cbind(all_pre_ab_lgfd_focal[,1:10], r = all_pre_ab_r$r,
                               r_rant = all_pre_ab_r_rant$r_rant,
                               nd_focal = all_pre_ab_nd_focal$nd,
                               lgfd_focal = all_pre_ab_lgfd_focal$lgfd,
                               ablgfd_focal = all_pre_ab_absfd_focal$ablgfd,
                               survive = all_pre_ab_lgfd_focal$survive,
                               real_data = all_pre_ab_lgfd_focal$real_data)
save(all_pre_ab_merge_focal,
     file = 'results analysing prior/Plot_code_2024_12/all_pre_ab_merge_focal_ricker_logn1.rdata')


mod_all_ab_sp_focal = glmer(survive ~ r + nd_focal + lgfd_focal + (1|species),
                            data = all_pre_ab_merge_focal, family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal)
mod_all_ab_sp_focal = glmer(survive ~ r + nd_focal + lgfd_focal + (1|plot),
                            data = all_pre_ab_merge_focal, family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal)
mod_all_ab_sp_focal = glmer(survive ~ r + nd_focal + ablgfd_focal + (1|species)+ (1|plot),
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
