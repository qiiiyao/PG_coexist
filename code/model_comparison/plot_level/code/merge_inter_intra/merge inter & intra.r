### import the data that not be cleaned for comparing
rm(list = ls())
source("D:/R projects/Park Grass/data preparation/data preparation for abcd_sp_rare_fg.R")
source("D:/R projects/Park Grass/data preparation/data preparation for longul_sp_rare_fg.R")

setwd("D:/R projects/Park Grass/model_comparison")
require(dplyr)
require(stringr)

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
inter_all_abcd_trans_clear_l = list()

mods = c(2:3, 5:7, '7.t')

for (z in c(1:6)) {
  #z = 4
  i = mods[z]
inter_all_recent_sp = read_csv(paste0('plot_level/recent_ran_rarefg_plotlevel/inter_all_abcd_sp_clear_mod',
                                              i, '.csv'))
inter_all_longul_sp = read_csv(paste0('plot_level/longul_ran_rarefg_plotlevel/inter_all_longul_sp_clear_mod',
                                       i,'.csv'))

#### Check the rhat for Recent


summary_l1_recent = list.files('plot_level/rds_recent_rarefg',
                        pattern = paste0('.mod', i, '\\.csv'),
                        full.names = T)
bad_fit_a_recent = data.frame(plot = NA, species_i = NA, species_j = NA)
bad_fit_r_recent = data.frame(plot = NA, species = NA)
for (j in 1:length(summary_l1_recent)) {
  #j = 2
  trans_summary = read_csv(summary_l1_recent[[j]])
  plot_parsed = regexpr('[0-9]+[a-z]', summary_l1_recent[[j]])
  plot = regmatches(summary_l1_recent[[j]], plot_parsed)
  
  dat = all_abcd_sp[[j]]
  sp = colnames(dat)[6:ncol(dat)]
    trans_summary_c_a = trans_summary %>% filter(grepl("^a\\[", variable)) %>%
      filter(rhat < 0.99 | rhat > 1.01)
    trans_summary_c_r = trans_summary %>% filter(grepl('^r\\[', variable)) %>%
      filter(rhat < 0.99 | rhat > 1.01)
    
    if (nrow(trans_summary_c_a) > 0 & nrow(trans_summary_c_r) > 0) {
      species_i_posi = as.numeric(gsub("[^0-9]", "", str_split_i(trans_summary_c_a$variable,
                                                               ',', 1)))
      species_j_posi = as.numeric(gsub("[^0-9]", "", str_split_i(trans_summary_c_a$variable,
                                                          ',', 2)))
      species_i = sp[species_i_posi]
      species_j = sp[species_j_posi]
      bad_fit_1 = data.frame(plot = plot, species_i = species_i, species_j = species_j)
      bad_fit_a_recent = rbind(bad_fit_1, bad_fit_a_recent)
      
      r_posi = as.numeric(gsub("[^0-9]", "", trans_summary_c_r$variable))
      species_r = sp[r_posi]
      bad_fit_2 = data.frame(plot = plot, species = species_r)
      bad_fit_r_recent = rbind(bad_fit_2, bad_fit_r_recent)
      
    } else if (nrow(trans_summary_c_a) > 0) {
      species_i_posi = as.numeric(gsub("[^0-9]", "", str_split_i(trans_summary_c_a$variable,
                                                                 ',', 1)))
      species_j_posi = as.numeric(gsub("[^0-9]", "", str_split_i(trans_summary_c_a$variable,
                                                                 ',', 2)))
      species_i = sp[species_i_posi]
      species_j = sp[species_j_posi]
      bad_fit_1 = data.frame(plot = plot, species_i = species_i, species_j = species_j)
      bad_fit_a_recent = rbind(bad_fit_1, bad_fit_a_recent)
      
    } else if (nrow(trans_summary_c_r) > 0) {
      r_posi = as.numeric(gsub("[^0-9]", "", trans_summary_c_r$variable))
      species_r = sp[r_posi]
      bad_fit_2 = data.frame(plot = plot, species = species_r)
      bad_fit_r_recent = rbind(bad_fit_2, bad_fit_r_recent)
    }  else {print('no bad fit!')}

}

# Clean the bad fit
inter_all_recent_sp_l = split(inter_all_recent_sp, inter_all_recent_sp$plot)
inter_all_recent_sp_l_c = list()
for (j in 1:length(inter_all_recent_sp_l)) {
  #i = 3
  trans = inter_all_recent_sp_l[[j]]
  f_plot = unique(trans$plot)
  sp_c1_a = bad_fit_a_recent %>% filter(plot == f_plot & species_i != species_j)
  if (nrow(sp_c1_a) > 0) {sp_pair_c = c(paste(sp_c1_a$species_i, sp_c1_a$species_j, sep = '_'),
                                        paste(sp_c1_a$species_j, sp_c1_a$species_i, sep = '_'))} else {sp_pair_c = NULL}
  
  sp_c1_a_intra = bad_fit_a_recent %>% filter(plot == f_plot & species_i == species_j)
  sp_c1_r = bad_fit_r_recent %>% filter(plot == f_plot)
  if(nrow(sp_c1_a_intra) > 0 | nrow(sp_c1_r) > 0) {sp_intra = unique(c(unique(sp_c1_a_intra$species_i),
                                                                       unique(sp_c1_r$species)))} else {sp_intra = NULL}
  
  trans_c1 = trans %>% filter(!(sp_bio_pair %in% sp_pair_c))
  trans_c2 = trans_c1 %>% filter(!(sp_bio_i %in% sp_intra) | !(sp_bio_j %in% sp_intra) )
  inter_all_recent_sp_l_c[[j]] = trans_c2
  
}

inter_all_recent_clear = rbindlist(inter_all_recent_sp_l_c)

#### Check the rhat for longul
summary_l1_longul = list.files('plot_level/rds_longlu_rarefg',
                               pattern = paste0('.mod', i, '.'),
                               full.names = T)
bad_fit_a_longul = data.frame(plot = NA, species_i = NA, species_j = NA)
bad_fit_r_longul = data.frame(plot = NA, species = NA)
for (k in 1:length(summary_l1_longul)) {
  #i = 2
  trans_summary = read_csv(summary_l1_longul[[k]])
  plot_parsed = regexpr('[0-9]+\\_[0-9]+\\_[a-z]+ed|[0-9]+\\_[a-z]+|[0-9]+\\_[0-9]+',
                        summary_l1_longul[[k]])
  plot = regmatches(summary_l1_longul[[k]], plot_parsed)
  
  dat = all_longul_sp[[which(names(all_longul_sp) == plot)]]
  sp = colnames(dat)[6:ncol(dat)]
  trans_summary_c_a = trans_summary %>% filter(grepl("^a\\[", variable)) %>%
    filter(rhat < 0.99 | rhat > 1.01)
  trans_summary_c_r = trans_summary %>% filter(grepl('^r\\[', variable)) %>%
    filter(rhat < 0.99 | rhat > 1.01)
  
  if (nrow(trans_summary_c_a) > 0 & nrow(trans_summary_c_r) > 0) {
    species_i_posi = as.numeric(gsub("[^0-9]", "", str_split_i(trans_summary_c_a$variable,
                                                               ',', 1)))
    species_j_posi = as.numeric(gsub("[^0-9]", "", str_split_i(trans_summary_c_a$variable,
                                                               ',', 2)))
    species_i = sp[species_i_posi]
    species_j = sp[species_j_posi]
    bad_fit_1 = data.frame(plot = plot, species_i = species_i, species_j = species_j)
    bad_fit_a_longul = rbind(bad_fit_1, bad_fit_a_longul)
    
    r_posi = as.numeric(gsub("[^0-9]", "", trans_summary_c_r$variable))
    species_r = sp[r_posi]
    bad_fit_2 = data.frame(plot = plot, species = species_r)
    bad_fit_r_longul = rbind(bad_fit_2, bad_fit_r_longul)
    
  } else if (nrow(trans_summary_c_a) > 0) {
    species_i_posi = as.numeric(gsub("[^0-9]", "", str_split_i(trans_summary_c_a$variable,
                                                               ',', 1)))
    species_j_posi = as.numeric(gsub("[^0-9]", "", str_split_i(trans_summary_c_a$variable,
                                                               ',', 2)))
    species_i = sp[species_i_posi]
    species_j = sp[species_j_posi]
    bad_fit_1 = data.frame(plot = plot, species_i = species_i, species_j = species_j)
    bad_fit_a_longul = rbind(bad_fit_1, bad_fit_a_longul)
    
  } else if (nrow(trans_summary_c_r) > 0) {
    r_posi = as.numeric(gsub("[^0-9]", "", trans_summary_c_r$variable))
    species_r = sp[r_posi]
    bad_fit_2 = data.frame(plot = plot, species = species_r)
    bad_fit_r_longul = rbind(bad_fit_2, bad_fit_r_longul)
  }  else {print('no bad fit!')}
  
}

# Clean the bad fit
inter_all_longul_sp_l = split(inter_all_longul_sp, inter_all_longul_sp$plot)
inter_all_longul_sp_l_c = list()
for (k in 1:length(inter_all_longul_sp_l)) {
  #k = 3
  trans = inter_all_longul_sp_l[[k]]
  f_plot = unique(trans$plot)
  sp_c1_a = bad_fit_a_longul %>% filter(plot == f_plot & species_i != species_j)
  if (nrow(sp_c1_a) > 0) {sp_pair_c = c(paste(sp_c1_a$species_i, sp_c1_a$species_j, sep = '_'),
                                        paste(sp_c1_a$species_j, sp_c1_a$species_i, sep = '_'))} else {sp_pair_c = NULL}
  
  sp_c1_a_intra = bad_fit_a_longul %>% filter(plot == f_plot & species_i == species_j)
  sp_c1_r = bad_fit_r_longul %>% filter(plot == f_plot)
  if(nrow(sp_c1_a_intra) > 0 | nrow(sp_c1_r) > 0) {sp_intra = unique(c(unique(sp_c1_a_intra$species_i),
                                                                       unique(sp_c1_r$species)))} else {sp_intra = NULL}
  
  trans_c1 = trans %>% filter(!(sp_bio_pair %in% sp_pair_c))
  trans_c2 = trans_c1 %>% filter(!(sp_bio_i %in% sp_intra) | !(sp_bio_j %in% sp_intra) )
  inter_all_longul_sp_l_c[[k]] = trans_c2
  
}

inter_all_longul_clear = rbindlist(inter_all_longul_sp_l_c)


inter_all_recent_clear[inter_all_recent_clear$tplot == '9_1',]$treat = '(N2)PKNaMg'
inter_all_recent_clear[inter_all_recent_clear$tplot == '14_1',]$treat = '(N*2)PKNaMg'
inter_all_recent_clear[inter_all_recent_clear$tplot == '9_1',]$N_type = 'NH4'
inter_all_recent_clear[inter_all_recent_clear$tplot == '14_1',]$N_type = 'NO3'

inter_all_recent_clear$transient = NA
inter_all_longul_clear$transient = NA
inter_all_recent_clear[inter_all_recent_clear$tplot %in% c('9_1','14_1'),]$transient = 1
inter_all_recent_clear[inter_all_recent_clear$tplot %in% c('9_2','14_2'),]$transient = 0

if ('b_i' %in% colnames(inter_all_recent_sp)) {
  colnames(inter_all_longul_clear)[42] = 'fg_ij1'
  colnames(inter_all_recent_clear)[43] = 'fg_ij1'
} else {
  colnames(inter_all_longul_clear)[40] = 'fg_ij1'
  colnames(inter_all_recent_clear)[41] = 'fg_ij1'
}

inter_all_longul_clear$fg_ij2 = inter_all_longul_clear$fg_ij1
inter_all_recent_clear$fg_ij2 = inter_all_recent_clear$fg_ij1

inter_all_longul_clear[inter_all_longul_clear$fg_ij1 == 'Forb_Grass',]$fg_ij2 = 'Grass_Forb'
inter_all_longul_clear[inter_all_longul_clear$fg_ij1 == 'Legume_Forb',]$fg_ij2 = 'Forb_Legume'
inter_all_longul_clear[inter_all_longul_clear$fg_ij1 == 'Legume_Grass',]$fg_ij2 = 'Grass_Legume'
inter_all_recent_clear[inter_all_recent_clear$fg_ij1 == 'Forb_Grass',]$fg_ij2 = 'Grass_Forb'
inter_all_recent_clear[inter_all_recent_clear$fg_ij1 == 'Legume_Forb',]$fg_ij2 = 'Forb_Legume'
inter_all_recent_clear[inter_all_recent_clear$fg_ij1 == 'Legume_Grass',]$fg_ij2 = 'Grass_Legume'

setdiff(colnames(inter_all_longul_clear), colnames(inter_all_recent_clear))
setdiff(colnames(inter_all_recent_clear), colnames(inter_all_longul_clear))

inter_all_longul_clear$aji_aij = (inter_all_longul_clear$ajjaji/inter_all_longul_clear$ajj)/(inter_all_longul_clear$aiiaij/inter_all_longul_clear$aii)
inter_all_longul_clear$ajj_aii = (inter_all_longul_clear$ajj)/(inter_all_longul_clear$aii)

inter_all_recent_clear$aji_aij = (inter_all_recent_clear$ajjaji/inter_all_recent_clear$ajj)/(inter_all_recent_clear$aiiaij/inter_all_recent_clear$aii)
inter_all_recent_clear$ajj_aii = (inter_all_recent_clear$ajj)/(inter_all_recent_clear$aii)

inter_all_recent_clear = inter_all_recent_clear %>%
                              select(colnames(inter_all_longul_clear))

inter_all_recent_clear$data = 'recent'
inter_all_longul_clear$data = 'longul'

inter_all_merge_justclear = rbind(inter_all_recent_clear, inter_all_longul_clear)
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

inter_all_merge_justclear$model_name = paste0('model_', i)
inter_all_merge_justclear_l[[z]] = inter_all_merge_justclear

### filter the sp pairs for showing more than one treats
#Recent for no transient 
inter_all_abcd_notrans_clear_1 = inter_all_merge_justclear %>%
                                 filter(data == 'recent' & transient != 1)
inter_all_abcd_notrans_clear_2 = inter_all_merge_justclear %>%
                                 filter(data == 'recent' & is.na(transient))
inter_all_abcd_notrans_clear = rbind(inter_all_abcd_notrans_clear_1,
                                     inter_all_abcd_notrans_clear_2)

#Longul for no transient
inter_all_longul_clear = inter_all_merge_justclear %>% filter(data == 'longul')

inter_all_merge_sp_clear = rbind(inter_all_longul_clear,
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

inter_all_merge_sp_clear$model_name = paste0('model_', i)
inter_all_merge_sp_clear_l[[z]] = inter_all_merge_sp_clear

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

inter_all_abcd_trans_clear$model_name = paste0('model_', i)
inter_all_abcd_trans_clear_l[[z]] = inter_all_abcd_trans_clear

}

names(inter_all_merge_justclear_l) = c('mod2', 'mod3', 'mod5', 'mod6', 'mod7', 'mod7.t')
names(inter_all_merge_sp_clear_l) = c('mod2', 'mod3',  'mod5', 'mod6', 'mod7', 'mod7.t' )
names(inter_all_abcd_trans_clear_l) = c('mod2', 'mod3', 'mod5', 'mod6', 'mod7', 'mod7.t' )
save(inter_all_merge_sp_clear_l,
     file = 'D:/R projects/Park Grass/model_comparison/plot_level/code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata')
save(inter_all_merge_justclear_l,
     file = 'D:/R projects/Park Grass/model_comparison/plot_level/code/merge_inter_intra/inter_all_merge_justclear_l.rdata')
save(inter_all_abcd_trans_clear_l,
     file = 'D:/R projects/Park Grass/model_comparison/plot_level/code/merge_inter_intra/inter_all_abcd_trans_clear_l.rdata')


