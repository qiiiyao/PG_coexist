### load packages
rm(list = ls())
library(dplyr)
library(stringr)
library(data.table)

### import the data
inter_all_recent_sp = read.csv('D:/R projects/Park Grass/fit species/cmd_fit_sp_rare_fg_recent_prior/mean parameters/inter_all_recent_sp.csv',
                             header = T) ### print n_eff < 400, no plot
intra_all_recent_sp = read.csv('D:/R projects/Park Grass/fit species/cmd_fit_sp_rare_fg_recent_prior/mean parameters/intra_all_recent_sp.csv',
                         header = T)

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
  
  dat = all_recent_sp[[j]]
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

### add r_i r_j
sound_plo = unique(inter_all_recent_sp$plot)
inter_all_recent_sp$r_i = 100
inter_all_recent_sp$r_j = 100
unique(intra_all_recent_sp$plot)
intra_all_recent_sp_plo = split(intra_all_recent_sp, 
                                intra_all_recent_sp$plot)
inter_all_recent_sp_plo = split(inter_all_recent_sp, 
                                inter_all_recent_sp$plot)

inter_all_recent_sp_1 = data.frame()
for (i in 1:length(sound_plo)) {
  #i = 70
  trans_inter = inter_all_recent_sp_plo[[i]]
  trans_intra = intra_all_recent_sp_plo[[i]]
  
  for (j in 1:length(trans_intra$sp)) {
    #j = 1
    trans_inter[trans_inter$sp_bio_i == trans_intra$sp[[j]],]$r_i = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    trans_inter[trans_inter$sp_bio_j == trans_intra$sp[[j]],]$r_j = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    
  }
  inter_all_recent_sp_1 = rbind(inter_all_recent_sp_1,
                                trans_inter)
}

inter_all_recent_sp = inter_all_recent_sp_1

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
inter_all_recent_c = rbindlist(inter_all_recent_sp_l_c)

## get the real competitive coefficients
#inter_all_recent_sp_c$aii = inter_all_recent_sp_c$aii/inter_all_recent_sp_c$r_i
#inter_all_recent_sp_c$ajj = inter_all_recent_sp_c$ajj/inter_all_recent_sp_c$r_j
#inter_all_recent_sp_c$aij = inter_all_recent_sp_c$aij/inter_all_recent_sp_c$r_i

inter_all_recent_sp_c$aiiajj = (inter_all_recent_sp_c$aii) * (inter_all_recent_sp_c$ajj)
inter_all_recent_sp_c$aijaji = 100
inter_all_recent_sp_c$aiiaij = 100
inter_all_recent_sp_c$ajjaji = 100
a_mean_num = sort(unique(inter_all_recent_sp_c$a_mean))

for (i in 1:length(a_mean_num)) {
  #i = 4
  pf = inter_all_recent_sp_c[inter_all_recent_sp_c$a_mean == a_mean_num[i],]
  inter_all_recent_sp_c[inter_all_recent_sp_c$a_mean == a_mean_num[i],]$aijaji = pf$aij[1]*pf$aij[2]
  inter_all_recent_sp_c[inter_all_recent_sp_c$a_mean == a_mean_num[i],]$aiiaij = pf$aii[1]*pf$aij[1]
  inter_all_recent_sp_c[inter_all_recent_sp_c$a_mean == a_mean_num[i],]$ajjaji = pf$aii[2]*pf$aij[2]
}



### combine fertilizer types and other index to data
library('stringr')

inter_all_recent_sp_c$subplot = (str_extract(inter_all_recent_sp_c$plot, "[a-d]+"))
inter_all_recent_sp_c$tplot = gsub("[a-d]+","", as.character(inter_all_recent_sp_c$plot))
tplot_all = sort(unique(inter_all_recent_sp_c$tplot))

## fertilizer and unfertilized
inter_all_recent_sp_c$fertilizer = 1
inter_all_recent_sp_c[inter_all_recent_sp_c$dim == 0,]$fertilizer = 0

## n types
inter_all_recent_sp_c$N_type = 0
inter_all_recent_sp_c$N_type = as.character(inter_all_recent_sp_c$N_type)
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot == '14_2',]$N_type = 'NO3'
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot == '16',]$N_type = 'NO3'
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot == 17,]$N_type = 'NO3'

inter_all_recent_sp_c[inter_all_recent_sp_c$tplot %in% tplot_all[c(1,2,3,4,
                                                       11,12,16,
                                                       17,21)],]$N_type = 'NH4'

## the amounts of n 
inter_all_recent_sp_c$N_amount = 0
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot %in% tplot_all[c(1,9,10,17)],]$N_amount = 48
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot %in% tplot_all[c(2,7,11,
                                                       12,16,21)],]$N_amount = 96
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot %in% tplot_all[c(3,4)],]$N_amount = 148

## P 
inter_all_recent_sp_c$P = 0
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot %in% tplot_all[c(2, 3, 4,
                                                               6, 7,
                                                               8, 9,
                                                               15, 16,
                                                               17, 18,  
                                                               19, 20, 21)],]$P = 1
## K
inter_all_recent_sp_c$K = 1
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot %in% tplot_all[c(1, 2, 5,10,
                                                       13, 14, 15, 16,
                                                       19)],]$K = 0
## NaMg
inter_all_recent_sp_c$NaMg = 1
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot %in% tplot_all[c(1,5,10,
                                                               13, 14,
                                                       15, 16)],]$NaMg = 0

##Si
inter_all_recent_sp_c$Si = 0
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot %in% tplot_all[c(4)],]$Si = 1

inter_all_recent_sp_c[is.na(inter_all_recent_sp_c$subplot),]$subplot = 'a'

## lime
inter_all_recent_sp_c$lime = 1
inter_all_recent_sp_c[inter_all_recent_sp_c$subplot == 'd',]$lime = 0

## transient 9_1 14_1
inter_all_recent_sp_c$transient = NA
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot %in% tplot_all[c(6,20)],]$transient = 1
inter_all_recent_sp_c[inter_all_recent_sp_c$tplot %in% tplot_all[c(7,21)],]$transient = 0

### Add fam and function groups
source('D:/R projects/Park Grass/data preparation/PG background data.R')
inter_all_recent_sp_c = inter_all_recent_sp_c %>% 
  mutate(fam_i = case_when(
    sp_bio_i %in% Api ~ "Api",
    sp_bio_i %in% Primul ~ "Primul",
    sp_bio_i %in% Lili ~ "Lili",
    sp_bio_i %in% Plantagin ~ "Plantagin",
    sp_bio_i %in% Lami ~ "Lami",
    sp_bio_i %in% Junc ~ "Junc",
    sp_bio_i %in% Hyperic ~ "Hyperic",
    sp_bio_i %in% Viol ~ "Viol",
    sp_bio_i %in% Fab ~ "Fab",
    sp_bio_i %in% Poa ~ "Poa",
    sp_bio_i %in% Ophiogloss ~ "Ophiogloss",
    sp_bio_i %in% Aster ~ "Aster",
    sp_bio_i %in% Polygon ~ "Polygon",
    sp_bio_i %in% Ranuncul ~ "Ranuncul",
    sp_bio_i %in% Rubi ~ "Rubi",
    sp_bio_i %in% Caprifoli ~ "Caprifoli",
    sp_bio_i %in% Cyper ~ "Cyper",
    sp_bio_i %in% Caryophyll ~ "Caryophyll",
    sp_bio_i %in% Lin ~ "Lin",
    sp_bio_i %in% Asparag ~ "Asparag",
    sp_bio_i %in% Urtic ~ "Urtic",
    sp_bio_i %in% Onagr ~ "Onagr",
    sp_bio_i %in% Brassic ~ "Brassic",
    sp_bio_i %in% Ros ~ "Ros",
    #TRUE ~ "rare"
  ))

inter_all_recent_sp_c = inter_all_recent_sp_c %>% 
  mutate(fam_j = case_when(
    sp_bio_j %in% Api ~ "Api",
    sp_bio_j %in% Primul ~ "Primul",
    sp_bio_j %in% Lili ~ "Lili",
    sp_bio_j %in% Plantagin ~ "Plantagin",
    sp_bio_j %in% Lami ~ "Lami",
    sp_bio_j %in% Junc ~ "Junc",
    sp_bio_j %in% Hyperic ~ "Hyperic",
    sp_bio_j %in% Viol ~ "Viol",
    sp_bio_j %in% Fab ~ "Fab",
    sp_bio_j %in% Poa ~ "Poa",
    sp_bio_j %in% Ophiogloss ~ "Ophiogloss",
    sp_bio_j %in% Aster ~ "Aster",
    sp_bio_j %in% Polygon ~ "Polygon",
    sp_bio_j %in% Ranuncul ~ "Ranuncul",
    sp_bio_j %in% Rubi ~ "Rubi",
    sp_bio_j %in% Caprifoli ~ "Caprifoli",
    sp_bio_j %in% Cyper ~ "Cyper",
    sp_bio_j %in% Caryophyll ~ "Caryophyll",
    sp_bio_j %in% Lin ~ "Lin",
    sp_bio_j %in% Asparag ~ "Asparag",
    sp_bio_j %in% Urtic ~ "Urtic",
    sp_bio_j %in% Onagr ~ "Onagr",
    sp_bio_j %in% Brassic ~ "Brassic",
    sp_bio_i %in% Ros ~ "Ros",
    #TRUE ~ "rare"
  ))

inter_all_recent_sp_c$fam_ij = paste(inter_all_recent_sp_c$fam_i,
                                 inter_all_recent_sp_c$fam_j,
                                 sep = '_')

inter_all_recent_sp_c = inter_all_recent_sp_c %>% 
  mutate(fg_i = case_when(
    sp_bio_i %in% Grass ~ "Grass",
    sp_bio_i %in% Legume ~ "Legume",
    sp_bio_i %in% Forb ~ "Forb",
    #TRUE ~ "rare"
  ))

inter_all_recent_sp_c = inter_all_recent_sp_c %>% 
  mutate(fg_j = case_when(
    sp_bio_j %in% Grass ~ "Grass",
    sp_bio_j %in% Legume ~ "Legume",
    sp_bio_j %in% Forb ~ "Forb",
    #TRUE ~ "rare"
  ))

inter_all_recent_sp_c$fg_ij = paste(inter_all_recent_sp_c$fg_i,
                                inter_all_recent_sp_c$fg_j,
                                sep = '_')

## clear the fake rare species 
#inter_all_recent_sp_clear = subset(inter_all_recent_sp,
#                                 !sp_bio_i == 'rare'&
 #                                  !sp_bio_j == 'rare'&
  #                                 !tplot == '2_1' &
   #                                !tplot == 'nil')

## delete the messy data
#for (i in 1:length(unique(delete_sp_r$plot))) {
#  trans = delete_sp_r[delete_sp_r$plot == unique(delete_sp_r$plot)[i],]
#  for (j in 1:length(unique(trans$species))) {
#    inter_all_recent_sp_clear = inter_all_recent_sp_clear[!(inter_all_recent_sp_clear$plot == unique(delete_sp_r$plot)[i]&
#                                                          inter_all_recent_sp_clear$sp_bio_i == unique(trans$species)[j]),]
#    inter_all_recent_sp_clear = inter_all_recent_sp_clear[!(inter_all_recent_sp_clear$plot == unique(delete_sp_r$plot)[i]&
#                                                          inter_all_recent_sp_clear$sp_bio_j == unique(trans$species)[j]),]
#  }
#}

unique(inter_all_recent_sp_c$plot)

setwd("D:/R projects/Park Grass/results analysing prior")

write.csv(inter_all_recent_sp_c, 'inter_all_recent_sp_clear.csv')

