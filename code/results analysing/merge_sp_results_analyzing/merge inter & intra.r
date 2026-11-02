### import the data that not be cleaned for comparing
rm(list = ls())
source("D:/R projects/Park Grass/data preparation/data preparation for abcd_sp_rare_fg.R")
source("D:/R projects/Park Grass/data preparation/data preparation for longul_sp_rare_fg.R")

setwd("D:/R projects/Park Grass/results analysing prior")
inter_all_longul_sp_clear = read.csv('inter_all_longul_sp_clear.csv', header = T)
inter_all_abcd_sp_clear = read.csv('inter_all_abcd_sp_clear.csv', header = T)

inter_all_abcd_sp_clear[inter_all_abcd_sp_clear$tplot == '9_1',]$treat = '(N2)PKNaMg'
inter_all_abcd_sp_clear[inter_all_abcd_sp_clear$tplot == '14_1',]$treat = '(N*2)PKNaMg'
inter_all_abcd_sp_clear[inter_all_abcd_sp_clear$tplot == '9_1',]$N_type = 'NH4'
inter_all_abcd_sp_clear[inter_all_abcd_sp_clear$tplot == '14_1',]$N_type = 'NO3'

inter_all_abcd_sp_clear$transient = NA
inter_all_abcd_sp_clear[inter_all_abcd_sp_clear$tplot %in% c('9_1','14_1'),]$transient = 1
inter_all_abcd_sp_clear[inter_all_abcd_sp_clear$tplot %in% c('9_2','14_2'),]$transient = 0

colnames(inter_all_longul_sp_clear)[39] = 'fg_ij1'
colnames(inter_all_abcd_sp_clear)[41] = 'fg_ij1'
colnames(inter_all_abcd_sp_clear)[17] = 'yield_cut1'
inter_all_longul_sp_clear$fg_ij2 = inter_all_longul_sp_clear$fg_ij1
inter_all_abcd_sp_clear$fg_ij2 = inter_all_abcd_sp_clear$fg_ij1

inter_all_longul_sp_clear[inter_all_longul_sp_clear$fg_ij1 == 'Forb_Grass',]$fg_ij2 = 'Grass_Forb'
inter_all_longul_sp_clear[inter_all_longul_sp_clear$fg_ij1 == 'Legume_Forb',]$fg_ij2 = 'Forb_Legume'
inter_all_longul_sp_clear[inter_all_longul_sp_clear$fg_ij1 == 'Legume_Grass',]$fg_ij2 = 'Grass_Legume'
inter_all_abcd_sp_clear[inter_all_abcd_sp_clear$fg_ij1 == 'Forb_Grass',]$fg_ij2 = 'Grass_Forb'
inter_all_abcd_sp_clear[inter_all_abcd_sp_clear$fg_ij1 == 'Legume_Forb',]$fg_ij2 = 'Forb_Legume'
inter_all_abcd_sp_clear[inter_all_abcd_sp_clear$fg_ij1 == 'Legume_Grass',]$fg_ij2 = 'Grass_Legume'

setdiff(colnames(inter_all_abcd_sp_clear), colnames(inter_all_longul_sp_clear))
inter_all_abcd_sp_clear = inter_all_abcd_sp_clear[,-1]
setdiff(colnames(inter_all_abcd_sp_clear), colnames(inter_all_longul_sp_clear))
inter_all_longul_sp_clear$transient = NA
colnames(inter_all_abcd_sp_clear)
colnames(inter_all_longul_sp_clear)
setdiff(colnames(inter_all_abcd_sp_clear), colnames(inter_all_longul_sp_clear))

inter_all_longul_sp_clear$aji_aij = (inter_all_longul_sp_clear$ajjaji/inter_all_longul_sp_clear$ajj)/(inter_all_longul_sp_clear$aiiaij/inter_all_longul_sp_clear$aii)
inter_all_longul_sp_clear$ajj_aii = (inter_all_longul_sp_clear$ajj)/(inter_all_longul_sp_clear$aii)

inter_all_abcd_sp_clear$aji_aij = (inter_all_abcd_sp_clear$ajjaji/inter_all_abcd_sp_clear$ajj)/(inter_all_abcd_sp_clear$aiiaij/inter_all_abcd_sp_clear$aii)
inter_all_abcd_sp_clear$ajj_aii = (inter_all_abcd_sp_clear$ajj)/(inter_all_abcd_sp_clear$aii)

inter_all_longul_sp_clear = inter_all_longul_sp_clear %>% relocate(fg_ij2, .after = fg_ij1)
inter_all_abcd_sp_clear = inter_all_abcd_sp_clear %>% relocate(fg_ij2, .after = fg_ij1)
inter_all_longul_sp_clear = inter_all_longul_sp_clear %>% relocate(treat, .before = r_i)
inter_all_longul_sp_clear = inter_all_longul_sp_clear %>% relocate(transient, .after = lime)
#inter_all_longul_sp_clear = inter_all_longul_sp_clear %>% relocate(ajj_aii, .after = ajjaji)
#inter_all_longul_sp_clear = inter_all_longul_sp_clear %>% relocate(aji_aij, .after = ajj_aii)
colnames(inter_all_abcd_sp_clear)
colnames(inter_all_longul_sp_clear)

inter_all_abcd_sp_clear$data = 'recent'
inter_all_longul_sp_clear$data = 'longul'

inter_all_merge_justclear = rbind(inter_all_abcd_sp_clear, inter_all_longul_sp_clear)
unique(inter_all_merge_justclear$treat)

inter_all_merge_justclear[inter_all_merge_justclear$treat == 'nil',]$treat = 'Nil'

### Add the separation of FD: r ratio & competition coefficients ratio
inter_all_merge_justclear$rij_ratio = inter_all_merge_justclear$r_i/
                                      inter_all_merge_justclear$r_j

inter_all_merge_justclear$a_sensitive_ratio = inter_all_merge_justclear$fd/
                                              inter_all_merge_justclear$rij_ratio
colnames(inter_all_merge_justclear)
inter_all_merge_justclear = inter_all_merge_justclear %>% relocate(rij_ratio,
                                                                   .after = 'fd')
inter_all_merge_justclear = inter_all_merge_justclear %>% relocate(a_sensitive_ratio,
                                                                   .after = 'rij_ratio')


setwd("D:/R projects/Park Grass/results analysing prior/merge_sp_results_analyzing")
write.csv(inter_all_merge_justclear, 'inter_all_merge_justclear.csv')


### filter the sp pairs for showing more than one treats
#Recent for no transient 
inter_all_abcd_notrans_clear_1 = inter_all_merge_justclear %>%
                                 filter(data == 'recent' & transient != 1)
inter_all_abcd_notrans_clear_2 = inter_all_merge_justclear %>%
                                 filter(data == 'recent' & is.na(transient))
inter_all_abcd_notrans_clear = rbind(inter_all_abcd_notrans_clear_1, inter_all_abcd_notrans_clear_2)

#Longul for no transient
inter_all_longul_sp_clear = inter_all_merge_justclear %>% filter(data == 'longul')

inter_all_merge_sp_clear = rbind(inter_all_longul_sp_clear,
                                 inter_all_abcd_notrans_clear)


inter_all_merge_sp_clear$aii = as.numeric(inter_all_merge_sp_clear$aii)
inter_all_merge_sp_clear$ajj = as.numeric(inter_all_merge_sp_clear$ajj)
inter_all_merge_sp_clear$a_mean= as.numeric(inter_all_merge_sp_clear$a_mean)
inter_all_merge_sp_clear$aij = as.numeric(inter_all_merge_sp_clear$aij)
inter_all_merge_sp_clear$aji = as.numeric(inter_all_merge_sp_clear$aijaji)/as.numeric(inter_all_merge_sp_clear$aij)
inter_all_merge_sp_clear$fd = as.numeric(inter_all_merge_sp_clear$fd)
inter_all_merge_sp_clear$nd = as.numeric(inter_all_merge_sp_clear$nd)
inter_all_merge_sp_clear$dim = as.numeric(inter_all_merge_sp_clear$dim)
inter_all_merge_sp_clear$N_amount = as.numeric(inter_all_merge_sp_clear$N_amount)

inter_all_merge_sp_clear$fg_ji1 = inter_all_merge_sp_clear$fg_ij1
inter_all_merge_sp_clear[inter_all_merge_sp_clear$fg_ij1 == 'Forb_Grass',]$fg_ji1 = 'Grass_Forb'
inter_all_merge_sp_clear[inter_all_merge_sp_clear$fg_ij1 == 'Legume_Forb',]$fg_ji1 = 'Forb_Legume'
inter_all_merge_sp_clear[inter_all_merge_sp_clear$fg_ij1 == 'Legume_Grass',]$fg_ji1 = 'Grass_Legume'
inter_all_merge_sp_clear[inter_all_merge_sp_clear$fg_ij1 == 'Grass_Forb',]$fg_ji1 = 'Forb_Grass'
inter_all_merge_sp_clear[inter_all_merge_sp_clear$fg_ij1 == 'Forb_Legume',]$fg_ji1 = 'Legume_Forb'
inter_all_merge_sp_clear[inter_all_merge_sp_clear$fg_ij1 == 'Grass_Legume',]$fg_ji1 = 'Legume_Grass'
inter_all_merge_sp_clear$fdim = factor(inter_all_merge_sp_clear$dim)
inter_all_merge_sp_clear$P = factor(inter_all_merge_sp_clear$P)
inter_all_merge_sp_clear$K = factor(inter_all_merge_sp_clear$K)
inter_all_merge_sp_clear$NaMg = factor(inter_all_merge_sp_clear$NaMg)
inter_all_merge_sp_clear$Si = factor(inter_all_merge_sp_clear$Si)
inter_all_merge_sp_clear$lime = factor(inter_all_merge_sp_clear$lime)
inter_all_merge_sp_clear$N_type = factor(inter_all_merge_sp_clear$N_type)
inter_all_merge_sp_clear$fph = factor(inter_all_merge_sp_clear$subplot)

inter_all_merge_sp_clear$lgfd = log10(inter_all_merge_sp_clear$fd)

library('dplyr')
library('stringr')
inter_all_merge_sp_clear = arrange(inter_all_merge_sp_clear,
                                           inter_all_merge_sp_clear$sp_bio_pair,
                                           inter_all_merge_sp_clear$dim,
                                           inter_all_merge_sp_clear$pH)

inter_all_merge_sp_clear$fg_ij1 = str_replace(inter_all_merge_sp_clear$fg_ij1,"_","-")
inter_all_merge_sp_clear$fg_ji1 = str_replace(inter_all_merge_sp_clear$fg_ji1,"_","-")
inter_all_merge_sp_clear$fg_ij2 = str_replace(inter_all_merge_sp_clear$fg_ij2,"_","-")

#### add the species abundance, biomass and rank_status information
inter_all_merge_sp_clear$m_ra_i = NA
inter_all_merge_sp_clear$m_ra_j = NA
inter_all_merge_sp_clear$e_ra_i = NA
inter_all_merge_sp_clear$e_ra_j = NA

inter_all_merge_sp_clear$m_ab_i = NA
inter_all_merge_sp_clear$m_ab_j = NA
inter_all_merge_sp_clear$e_ab_i = NA
inter_all_merge_sp_clear$e_ab_j = NA

inter_all_merge_sp_clear$rank_status_i = NA
inter_all_merge_sp_clear$rank_status_j = NA

#str(inter_all_merge_sp_clear)
source('D:/R projects/Park Grass/data preparation/data_preparation for incidence_abcd.R')
source('D:/R projects/Park Grass/data preparation/data_preparation for incidence_longul.R')

#### recent
for (i in 1:length(plot_d)) {
  #i = 23
  ra_mean = ra_abcd_meany[[i]]
  ra_end = ra_abcd_endy[[i]]
  ab_mean = ab_abcd_meany[[i]]
  ab_end = ab_abcd_endy[[i]]
  
  for (j in 1:(ncol(ra_mean)-1)) {
    #j = 10
    plot = unique(ra_mean$plot)
    if (plot == '18_2') {
      plot = '18_2_r'
    }
    sp = colnames(ra_mean)[2:ncol(ra_mean)][j]
    ra_m = as.numeric(unlist(ra_mean[1,j+1]))
    ra_e = as.numeric(unlist(ra_end[1,j+2]))
    ab_m = as.numeric(unlist(ab_mean[1,j+1]))
    ab_e = as.numeric(unlist(ab_end[1,j+2]))
    rank_sp = abundance_recent_dat[abundance_recent_dat$species == sp,]$rank_status
      
    dis_i = inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,]
    dis_j = inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,]
    
    if (nrow(dis_i) == 0) {print('sp is deleted')} else {
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
                                       ]$m_ra_i = ra_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
                                       ]$e_ra_i = ra_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
                                       ]$m_ab_i = ab_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
                                       ]$e_ab_i = ab_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
                                       ]$rank_status_i = rank_sp
      
      }
    if (nrow(dis_j) == 0) {print('sp is deleted')} else {
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
                                       ]$e_ra_j = ra_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
                                       ]$m_ra_j = ra_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
                                       ]$e_ab_j = ab_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
                                       ]$m_ab_j = ab_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
                                       ]$rank_status_j = rank_sp
      }
    
  }
}

#### longu
for (i in c(1:18)) {
  #i = 11
  ra_mean = ra_longu_meany[[i]]
  ra_end = ra_longu_endy[[i]]
  ab_mean = ab_longu_meany[[i]]
  ab_end = ab_longu_endy[[i]]
  
  for (j in 1:(ncol(ra_mean)-1)) {
    #j = 4
    plot = unique(ra_mean$fakeplot_u)
    if (plot == '18_2') {
      plot = '18_2_ul'
    }
    sp = colnames(ra_mean)[2:ncol(ra_mean)][j]
    ra_m = as.numeric(unlist(ra_mean[1,j+1]))
    ra_e = as.numeric(unlist(ra_end[1,j+2]))
    ab_m = as.numeric(unlist(ab_mean[1,j+1]))
    ab_e = as.numeric(unlist(ab_end[1,j+2]))
    rank_sp = abundance_longul_dat[abundance_longul_dat$species == sp,]$rank_status
    
    dis_i = inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,]
    dis_j = inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,]
    
    if (nrow(dis_i) == 0) {print('sp is deleted')} else {
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
      ]$m_ra_i = ra_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
      ]$e_ra_i = ra_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
      ]$m_ab_i = ab_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
      ]$e_ab_i = ab_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
      ]$rank_status_i = rank_sp
      
    }
    if (nrow(dis_j) == 0) {print('sp is deleted')} else {
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
      ]$e_ra_j = ra_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
      ]$m_ra_j = ra_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
      ]$e_ab_j = ab_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
      ]$m_ab_j = ab_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
      ]$rank_status_j = rank_sp
    }
    
  }
}


#### longl
for (i in c(1:17)) {
  ra_mean = ra_longl_meany[[i]]
  ra_end = ra_longl_endy[[i]]
  ab_mean = ab_longl_meany[[i]]
  ab_end = ab_longl_endy[[i]]
  
  for (j in 1:(ncol(ra_mean)-1)) {
    plot = unique(ra_mean$fakeplot_l)
    sp = colnames(ra_mean)[2:ncol(ra_mean)][j]
    ra_m = as.numeric(unlist(ra_mean[1,j+1]))
    ra_e = as.numeric(unlist(ra_end[1,j+2]))
    ab_m = as.numeric(unlist(ab_mean[1,j+1]))
    ab_e = as.numeric(unlist(ab_end[1,j+2]))
    rank_sp = abundance_longul_dat[abundance_longul_dat$species == sp,]$rank_status
    
    dis_i = inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,]
    dis_j = inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,]
    
    if (nrow(dis_i) == 0) {print('sp is deleted')} else {
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
      ]$m_ra_i = ra_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
      ]$e_ra_i = ra_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
      ]$m_ab_i = ab_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
      ]$e_ab_i = ab_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_i == sp,
      ]$rank_status_i = rank_sp
      
    }
    if (nrow(dis_j) == 0) {print('sp is deleted')} else {
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
      ]$e_ra_j = ra_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
      ]$m_ra_j = ra_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
      ]$e_ab_j = ab_e
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
      ]$m_ab_j = ab_m
      inter_all_merge_sp_clear[inter_all_merge_sp_clear$plot == plot & inter_all_merge_sp_clear$sp_bio_j == sp,
      ]$rank_status_j = rank_sp
    }
    
  }
}

### Add the rank_status information
inter_all_merge_sp_clear[inter_all_merge_sp_clear$sp_bio_i %in% c('Grass.rare',
                                                                      'Forb.rare',
                                                                      'Legume.rare'),]$rank_status_i = 'rare'
inter_all_merge_sp_clear[inter_all_merge_sp_clear$sp_bio_j %in% c('Grass.rare',
                                                                  'Forb.rare',
                                                                  'Legume.rare'),]$rank_status_j = 'rare'

inter_all_merge_sp_clear$rank_status_ij = paste(inter_all_merge_sp_clear$rank_status_i,
                                                inter_all_merge_sp_clear$rank_status_j,
                                                sep = '-')
inter_all_merge_sp_clear$rank_status_ij1 = inter_all_merge_sp_clear$rank_status_ij 
unique(inter_all_merge_sp_clear$rank_status_ij)
inter_all_merge_sp_clear[inter_all_merge_sp_clear$rank_status_ij == 'rare-dominant',]$rank_status_ij1 = 'dominant-rare'
inter_all_merge_sp_clear[inter_all_merge_sp_clear$rank_status_ij == 'common-dominant',]$rank_status_ij1 = 'dominant-common'
inter_all_merge_sp_clear[inter_all_merge_sp_clear$rank_status_ij == 'rare-common',]$rank_status_ij1 = 'common-rare'
unique(inter_all_merge_sp_clear$rank_status_ij1)

setwd("D:/R projects/Park Grass/results analysing prior/merge_sp_results_analyzing")

write.csv(inter_all_merge_sp_clear,
          'inter_all_merge_sp_clear.csv')



###### Recent for transient 
inter_all_abcd_trans_clear = inter_all_merge_justclear %>% filter(data == 'recent' & transient %in% c(0,1))

inter_all_abcd_trans_clear$aii = as.numeric(inter_all_abcd_trans_clear$aii)
inter_all_abcd_trans_clear$ajj = as.numeric(inter_all_abcd_trans_clear$ajj)
inter_all_abcd_trans_clear$a_mean= as.numeric(inter_all_abcd_trans_clear$a_mean)
inter_all_abcd_trans_clear$aij = as.numeric(inter_all_abcd_trans_clear$aij)
inter_all_abcd_trans_clear$aji = as.numeric(inter_all_abcd_trans_clear$aijaji)/as.numeric(inter_all_abcd_trans_clear$aij)
inter_all_abcd_trans_clear$fd = as.numeric(inter_all_abcd_trans_clear$fd)
inter_all_abcd_trans_clear$nd = as.numeric(inter_all_abcd_trans_clear$nd)
inter_all_abcd_trans_clear$dim = as.numeric(inter_all_abcd_trans_clear$dim)
inter_all_abcd_trans_clear$N_amount = as.numeric(inter_all_abcd_trans_clear$N_amount)

inter_all_abcd_trans_clear$fg_ji1 = inter_all_abcd_trans_clear$fg_ij1
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$fg_ij1 == 'Forb_Grass',]$fg_ji1 = 'Grass_Forb'
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$fg_ij1 == 'Legume_Forb',]$fg_ji1 = 'Forb_Legume'
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$fg_ij1 == 'Legume_Grass',]$fg_ji1 = 'Grass_Legume'
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$fg_ij1 == 'Grass_Forb',]$fg_ji1 = 'Forb_Grass'
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$fg_ij1 == 'Forb_Legume',]$fg_ji1 = 'Legume_Forb'
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$fg_ij1 == 'Grass_Legume',]$fg_ji1 = 'Legume_Grass'
inter_all_abcd_trans_clear$fdim = factor(inter_all_abcd_trans_clear$dim)
inter_all_abcd_trans_clear$P = factor(inter_all_abcd_trans_clear$P)
inter_all_abcd_trans_clear$K = factor(inter_all_abcd_trans_clear$K)
inter_all_abcd_trans_clear$NaMg = factor(inter_all_abcd_trans_clear$NaMg)
inter_all_abcd_trans_clear$Si = factor(inter_all_abcd_trans_clear$Si)
inter_all_abcd_trans_clear$lime = factor(inter_all_abcd_trans_clear$lime)
inter_all_abcd_trans_clear$N_type = factor(inter_all_abcd_trans_clear$N_type)
inter_all_abcd_trans_clear$fph = factor(inter_all_abcd_trans_clear$subplot)

inter_all_abcd_trans_clear$lgfd = log10(inter_all_abcd_trans_clear$fd)

inter_all_abcd_trans_clear = arrange(inter_all_abcd_trans_clear,
                                           inter_all_abcd_trans_clear$sp_bio_pair,
                                           inter_all_abcd_trans_clear$dim,
                                           inter_all_abcd_trans_clear$pH)

inter_all_abcd_trans_clear$fg_ij1 = str_replace(inter_all_abcd_trans_clear$fg_ij1,"_","-")
inter_all_abcd_trans_clear$fg_ji1 = str_replace(inter_all_abcd_trans_clear$fg_ji1,"_","-")
inter_all_abcd_trans_clear$fg_ij2 = str_replace(inter_all_abcd_trans_clear$fg_ij2,"_","-")

#### add the species abundance, biomass and rank_status information for transient
inter_all_abcd_trans_clear$m_ra_i = NA
inter_all_abcd_trans_clear$m_ra_j = NA
inter_all_abcd_trans_clear$e_ra_i = NA
inter_all_abcd_trans_clear$e_ra_j = NA

inter_all_abcd_trans_clear$m_ab_i = NA
inter_all_abcd_trans_clear$m_ab_j = NA
inter_all_abcd_trans_clear$e_ab_i = NA
inter_all_abcd_trans_clear$e_ab_j = NA

inter_all_abcd_trans_clear$rank_status_i = NA
inter_all_abcd_trans_clear$rank_status_j = NA

for (i in c(17:24, 72:79)) {
  ra_mean = ra_abcd_meany[[i]]
  ra_end = ra_abcd_endy[[i]]
  ab_mean = ab_abcd_meany[[i]]
  ab_end = ab_abcd_endy[[i]]
  
  for (j in 1:(ncol(ra_mean)-1)) {
    plot = unique(ra_mean$plot)
    sp = colnames(ra_mean)[2:ncol(ra_mean)][j]
    ra_m = as.numeric(unlist(ra_mean[1,j+1]))
    ra_e = as.numeric(unlist(ra_end[1,j+2]))
    ab_m = as.numeric(unlist(ab_mean[1,j+1]))
    ab_e = as.numeric(unlist(ab_end[1,j+2]))
    rank_sp = abundance_transient_dat[abundance_transient_dat$species == sp,]$rank_status
    
    dis_i = inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_i == sp,]
    dis_j = inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_j == sp,]
    
    if (nrow(dis_i) == 0) {print('sp is deleted')} else {
      inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_i == sp,
      ]$m_ra_i = ra_m
      inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_i == sp,
      ]$e_ra_i = ra_e
      inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_i == sp,
      ]$m_ab_i = ab_m
      inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_i == sp,
      ]$e_ab_i = ab_e
      inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_i == sp,
      ]$rank_status_i = rank_sp
      
    }
    if (nrow(dis_j) == 0) {print('sp is deleted')} else {
      inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_j == sp,
      ]$e_ra_j = ra_e
      inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_j == sp,
      ]$m_ra_j = ra_m
      inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_j == sp,
      ]$e_ab_j = ab_e
      inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_j == sp,
      ]$m_ab_j = ab_m
      inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$plot == plot & inter_all_abcd_trans_clear$sp_bio_j == sp,
      ]$rank_status_j = rank_sp
    }
    
  }
}

### Add the rank_status information
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$sp_bio_i %in% c('Grass.rare',
                                                                  'Forb.rare',
                                                                  'Legume.rare'),]$rank_status_i = 'rare'
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$sp_bio_j %in% c('Grass.rare',
                                                                  'Forb.rare',
                                                                  'Legume.rare'),]$rank_status_j = 'rare'

inter_all_abcd_trans_clear$rank_status_ij = paste(inter_all_abcd_trans_clear$rank_status_i,
                                                inter_all_abcd_trans_clear$rank_status_j,
                                                sep = '-')
inter_all_abcd_trans_clear$rank_status_ij1 = inter_all_abcd_trans_clear$rank_status_ij 
unique(inter_all_abcd_trans_clear$rank_status_ij)
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$rank_status_ij == 'rare-dominant',]$rank_status_ij1 = 'dominant-rare'
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$rank_status_ij == 'common-dominant',]$rank_status_ij1 = 'dominant-common'
inter_all_abcd_trans_clear[inter_all_abcd_trans_clear$rank_status_ij == 'rare-common',]$rank_status_ij1 = 'common-rare'
unique(inter_all_abcd_trans_clear$rank_status_ij1)

setwd("D:/R projects/Park Grass/results analysing prior/merge_sp_results_analyzing")

write.csv(inter_all_abcd_trans_clear,
          'inter_all_abcd_trans_clear.csv')


