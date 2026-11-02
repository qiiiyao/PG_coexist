### import the data that not be cleaned for comparing
rm(list = ls())
source("D:/R projects/Park Grass/data preparation/data preparation for abcd_sp_rare_fg.R")
source("D:/R projects/Park Grass/data preparation/data preparation for longul_sp_rare_fg.R")

setwd("D:/R projects/Park Grass/model_comparison/species_level")
require(dplyr)
require(stringr)
require(readr)

all_longul_sp = c(all_longl_sp, all_longu_sp)
names(all_longul_sp) = sapply(all_longul_sp, function(x){
  if (length(unique(x$fakeplot_u)) == 1 & !(NA %in% unique(x$fakeplot_u))) {
    plot = unique(x$fakeplot_u)} else {
      plot = unique(x$fakeplot_l)
    }
  return(plot)
})

inter_all_merge_sp_clear_l = list()
inter_all_merge_justclear_l = list()
inter_all_recent_trans_clear_l = list()

mods = c(1:8)
mod_names = c('BH', 'BH_b', 'BH_log', 'ricker', 'ricker_log')

#### recent ####
for (z in c(1:5)) {
  #z = 6
  i = mods[z]
  inter_all_recent_clear = read_csv(paste0('fit_results/results_2024.8.20/recent_clear/inter_all_recent_sp_clear_',
                                       mod_names[i], '.csv'))
  inter_all_longul_clear = read_csv(paste0('fit_results/results_2024.8.20/ul_clear/inter_all_longul_sp_clear_',
                                        mod_names[i],'.csv'))
  inter_all_recent_clear$transient = NA
  inter_all_longul_clear$transient = NA
  inter_all_longul_clear = inter_all_longul_clear %>% filter(lime == 1)
  inter_all_recent_clear$mod = mod_names[i]
  inter_all_longul_clear$mod = mod_names[i]
  
  inter_all_recent_clear = inter_all_recent_clear %>% left_join(abcd_background[,c('plot', 'ph')],
                                                                join_by('plot'))
  colnames(inter_all_recent_clear)[ncol(inter_all_recent_clear)] = 'pH'
  
  posi_inicol_recent = which(colnames(inter_all_recent_clear) == "sp_bio_pair")
  posi_inicol_longul = which(colnames(inter_all_longul_clear) == "sp_bio_pair")
  
  inter_all_recent_clear = inter_all_recent_clear[,
                                                  colnames(inter_all_recent_clear)[posi_inicol_recent:ncol(inter_all_recent_clear)]]
  inter_all_longul_clear = inter_all_longul_clear[,
                                                  colnames(inter_all_longul_clear)[posi_inicol_longul:ncol(inter_all_longul_clear)]]
  
  inter_all_recent_clear = inter_all_recent_clear %>%
    select(colnames(inter_all_longul_clear))

  compare1 = setdiff(colnames(inter_all_longul_clear), colnames(inter_all_recent_clear))
  compare2 = setdiff(colnames(inter_all_recent_clear), colnames(inter_all_longul_clear))
  
  if (length(compare1) + length(compare1) == 0) {
    print('all columns are equal!')
  }
  
  inter_all_recent_clear[inter_all_recent_clear$tplot == '9_1',]$treat = '(N2)PKNaMg'
  inter_all_recent_clear[inter_all_recent_clear$tplot == '14_1',]$treat = '(N*2)PKNaMg'
  inter_all_recent_clear[inter_all_recent_clear$tplot == '9_1',]$N_type = 'NH4'
  inter_all_recent_clear[inter_all_recent_clear$tplot == '14_1',]$N_type = 'NO3'
  

  inter_all_recent_clear[inter_all_recent_clear$tplot %in% c('9_1','14_1'),]$transient = 1
  inter_all_recent_clear[inter_all_recent_clear$tplot %in% c('9_2','14_2'),]$transient = 0
  
  
  inter_all_recent_clear$data = 'recent'
  inter_all_longul_clear$data = 'longul'
  
  inter_all_merge_justclear = rbind(inter_all_recent_clear, inter_all_longul_clear)
  unique(inter_all_merge_justclear$treat)
  
  inter_all_merge_justclear[inter_all_merge_justclear$treat == 'nil',]$treat = 'Nil'
  
  ### Add Forb.rare\Grass.rare\Legume.rare to Functional group 
  inter_all_merge_justclear = inter_all_merge_justclear %>% 
    mutate(fg_i = case_when(
      sp_bio_i %in% Grass ~ "Grass",
      sp_bio_i %in% Legume ~ "Legume",
      sp_bio_i %in% Forb ~ "Forb",
      #TRUE ~ "rare"
    ))
  
  inter_all_merge_justclear = inter_all_merge_justclear %>% 
    mutate(fg_j = case_when(
      sp_bio_j %in% Grass ~ "Grass",
      sp_bio_j %in% Legume ~ "Legume",
      sp_bio_j %in% Forb ~ "Forb",
      #TRUE ~ "rare"
    ))
  
  inter_all_merge_justclear$fg_ij = paste(inter_all_merge_justclear$fg_i,
                                          inter_all_merge_justclear$fg_j,
                                          sep = '_')
  
  
  posi_col_fgil = which(colnames(inter_all_merge_justclear) == "fg_ij")
  colnames(inter_all_merge_justclear)[posi_col_fgil] = 'fg_ij1'
  
  inter_all_merge_justclear$fg_ij2 = inter_all_merge_justclear$fg_ij1
  
  inter_all_merge_justclear[inter_all_merge_justclear$fg_ij1 == 'Forb_Grass',]$fg_ij2 = 'Grass_Forb'
  inter_all_merge_justclear[inter_all_merge_justclear$fg_ij1 == 'Legume_Forb',]$fg_ij2 = 'Forb_Legume'
  inter_all_merge_justclear[inter_all_merge_justclear$fg_ij1 == 'Legume_Grass',]$fg_ij2 = 'Grass_Legume'
  
  inter_all_merge_justclear$aji_aij = (inter_all_merge_justclear$ajjaji/inter_all_merge_justclear$ajj)/(inter_all_merge_justclear$aiiaij/inter_all_merge_justclear$aii)
  inter_all_merge_justclear$ajj_aii = (inter_all_merge_justclear$ajj)/(inter_all_merge_justclear$aii)
  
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
  
  inter_all_merge_justclear$model_name = paste0('model_', i)
  
  inter_all_merge_justclear$FYM = 0
  inter_all_merge_justclear[inter_all_merge_justclear$treat %in% c("FYM/PM","FYM","FYMN*PK"),]$FYM = 1
  
  inter_all_merge_justclear_l[[z]] = inter_all_merge_justclear
  
  ### filter the sp pairs for showing more than one treats
  #Recent for no transient 
  inter_all_recent_notrans_clear_1 = inter_all_merge_justclear %>%
    filter(data == 'recent' & transient != 1)
  inter_all_recent_notrans_clear_2 = inter_all_merge_justclear %>%
    filter(data == 'recent' & is.na(transient))
  inter_all_recent_notrans_clear = rbind(inter_all_recent_notrans_clear_1,
                                       inter_all_recent_notrans_clear_2)
  
  #Longul for no transient
  inter_all_longul_clear = inter_all_merge_justclear %>% filter(data == 'longul')
  
  inter_all_merge_sp_clear = rbind(inter_all_longul_clear,
                                   inter_all_recent_notrans_clear)
  
  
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
  
  inter_all_merge_sp_clear = arrange(inter_all_merge_sp_clear,
                                     inter_all_merge_sp_clear$sp_bio_pair,
                                     inter_all_merge_sp_clear$dim,
                                     inter_all_merge_sp_clear$pH)
  
  inter_all_merge_sp_clear$fg_ij1 = str_replace(inter_all_merge_sp_clear$fg_ij1,"_","-")
  inter_all_merge_sp_clear$fg_ji1 = str_replace(inter_all_merge_sp_clear$fg_ji1,"_","-")
  inter_all_merge_sp_clear$fg_ij2 = str_replace(inter_all_merge_sp_clear$fg_ij2,"_","-")
  
  inter_all_merge_sp_clear$model_name = paste0('model_', i)
  inter_all_merge_sp_clear_l[[z]] = inter_all_merge_sp_clear
  
  ###### Recent for transient 
  inter_all_recent_trans_clear = inter_all_merge_justclear %>% filter(data == 'recent' & transient %in% c(0,1))
  
  inter_all_recent_trans_clear$aii = as.numeric(inter_all_recent_trans_clear$aii)
  inter_all_recent_trans_clear$ajj = as.numeric(inter_all_recent_trans_clear$ajj)
  inter_all_recent_trans_clear$a_mean= as.numeric(inter_all_recent_trans_clear$a_mean)
  inter_all_recent_trans_clear$aij = as.numeric(inter_all_recent_trans_clear$aij)
  inter_all_recent_trans_clear$aji = as.numeric(inter_all_recent_trans_clear$aijaji)/as.numeric(inter_all_recent_trans_clear$aij)
  inter_all_recent_trans_clear$fd = as.numeric(inter_all_recent_trans_clear$fd)
  inter_all_recent_trans_clear$nd = as.numeric(inter_all_recent_trans_clear$nd)
  inter_all_recent_trans_clear$dim = as.numeric(inter_all_recent_trans_clear$dim)
  inter_all_recent_trans_clear$N_amount = as.numeric(inter_all_recent_trans_clear$N_amount)
  
  inter_all_recent_trans_clear$fg_ji1 = inter_all_recent_trans_clear$fg_ij1
  inter_all_recent_trans_clear[inter_all_recent_trans_clear$fg_ij1 == 'Forb_Grass',]$fg_ji1 = 'Grass_Forb'
  inter_all_recent_trans_clear[inter_all_recent_trans_clear$fg_ij1 == 'Legume_Forb',]$fg_ji1 = 'Forb_Legume'
  inter_all_recent_trans_clear[inter_all_recent_trans_clear$fg_ij1 == 'Legume_Grass',]$fg_ji1 = 'Grass_Legume'
  inter_all_recent_trans_clear[inter_all_recent_trans_clear$fg_ij1 == 'Grass_Forb',]$fg_ji1 = 'Forb_Grass'
  inter_all_recent_trans_clear[inter_all_recent_trans_clear$fg_ij1 == 'Forb_Legume',]$fg_ji1 = 'Legume_Forb'
  inter_all_recent_trans_clear[inter_all_recent_trans_clear$fg_ij1 == 'Grass_Legume',]$fg_ji1 = 'Legume_Grass'
  inter_all_recent_trans_clear$fdim = factor(inter_all_recent_trans_clear$dim)
  inter_all_recent_trans_clear$P = factor(inter_all_recent_trans_clear$P)
  inter_all_recent_trans_clear$K = factor(inter_all_recent_trans_clear$K)
  inter_all_recent_trans_clear$NaMg = factor(inter_all_recent_trans_clear$NaMg)
  inter_all_recent_trans_clear$Si = factor(inter_all_recent_trans_clear$Si)
  inter_all_recent_trans_clear$lime = factor(inter_all_recent_trans_clear$lime)
  inter_all_recent_trans_clear$N_type = factor(inter_all_recent_trans_clear$N_type)
  inter_all_recent_trans_clear$fph = factor(inter_all_recent_trans_clear$subplot)
  
  inter_all_recent_trans_clear$lgfd = log10(inter_all_recent_trans_clear$fd)
  
  inter_all_recent_trans_clear = arrange(inter_all_recent_trans_clear,
                                       inter_all_recent_trans_clear$sp_bio_pair,
                                       inter_all_recent_trans_clear$dim,
                                       inter_all_recent_trans_clear$pH)
  
  inter_all_recent_trans_clear$fg_ij1 = str_replace(inter_all_recent_trans_clear$fg_ij1,"_","-")
  inter_all_recent_trans_clear$fg_ji1 = str_replace(inter_all_recent_trans_clear$fg_ji1,"_","-")
  inter_all_recent_trans_clear$fg_ij2 = str_replace(inter_all_recent_trans_clear$fg_ij2,"_","-")
  
  inter_all_recent_trans_clear$model_name = paste0('model_', i)
  inter_all_recent_trans_clear_l[[z]] = inter_all_recent_trans_clear
  
}

names(inter_all_merge_justclear_l) = mod_names[1:5]
names(inter_all_merge_sp_clear_l) = mod_names[1:5]
names(inter_all_recent_trans_clear_l) = mod_names[1:5]
save(inter_all_merge_sp_clear_l,
     file = 'code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata')
save(inter_all_merge_justclear_l,
     file = 'code/merge_inter_intra/inter_all_merge_justclear_l.rdata')
save(inter_all_recent_trans_clear_l,
     file = 'code/merge_inter_intra/inter_all_recent_trans_clear_l.rdata')


