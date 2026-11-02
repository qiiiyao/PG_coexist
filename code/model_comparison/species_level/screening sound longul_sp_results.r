### load package
rm(list = ls())
library(dplyr)
library(stringr)
library(data.table)

setwd("D:/R projects/Park Grass/results analysing prior")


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


### add the aij dat
# sp
### add r_i r_j
sound_plo = unique(inter_all_longul_sp$plot)
inter_all_longul_sp$r_i = 100
inter_all_longul_sp$r_j = 100

intra_all_longul_sp_plo = split(intra_all_longul_sp, 
                                  intra_all_longul_sp$plot)
inter_all_longul_sp_plo = split(inter_all_longul_sp, 
                                  inter_all_longul_sp$plot)


inter_all_longul_sp_1 = data.frame()
for (i in 1:length(sound_plo)) {
  
  trans_inter = inter_all_longul_sp_plo[[i]]
  trans_intra = intra_all_longul_sp_plo [[i]]
  
  for (j in 1:length(trans_intra$sp)) {
    
    trans_inter[trans_inter$sp_bio_i == trans_intra$sp[[j]],]$r_i = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    trans_inter[trans_inter$sp_bio_j == trans_intra$sp[[j]],]$r_j = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    
  }
  inter_all_longul_sp_1 = rbind(inter_all_longul_sp_1,
                                  trans_inter)
}

inter_all_longul_sp = inter_all_longul_sp_1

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
inter_all_longul_sp_c = rbindlist(inter_all_longul_sp_l_c)
## 17/(333+166) = 0.03406814 bad fit



##### Get the real competition coefficients
#inter_all_longul_sp_c$aii = inter_all_longul_sp_c$aii/inter_all_longul_sp_c$r_i
#inter_all_longul_sp_c$ajj = inter_all_longul_sp_c$ajj/inter_all_longul_sp_c$r_j
#inter_all_longul_sp_c$aij = inter_all_longul_sp_c$aij/inter_all_longul_sp_c$r_i

inter_all_longul_sp_c$aiiajj = (inter_all_longul_sp_c$aii) * (inter_all_longul_sp_c$ajj)
inter_all_longul_sp_c$aijaji = 100
inter_all_longul_sp_c$aiiaij = 100
inter_all_longul_sp_c$ajjaji = 100
a_mean_num = unique(inter_all_longul_sp_c$a_mean)

for (i in 1:length(a_mean_num)) {
  pf = inter_all_longul_sp_c[inter_all_longul_sp_c$a_mean == a_mean_num[i],]
  inter_all_longul_sp_c[inter_all_longul_sp_c$a_mean == a_mean_num[i],]$aijaji = pf$aij[1]*pf$aij[2]
  inter_all_longul_sp_c[inter_all_longul_sp_c$a_mean == a_mean_num[i],]$aiiaij = pf$aii[1]*pf$aij[1]
  inter_all_longul_sp_c[inter_all_longul_sp_c$a_mean == a_mean_num[i],]$ajjaji = pf$aii[2]*pf$aij[2]
}


### combine fertilizer types and other index to data
library('stringr')
inter_all_longul_sp_c$subplot = (str_extract(inter_all_longul_sp_c$plot, "[a-z]+"))
inter_all_longul_sp_c$tplot = gsub("_[a-z]+","", as.character(inter_all_longul_sp_c$plot))
tplot_all = sort(unique(inter_all_longul_sp_c$tplot))

# delete the 12 limed (because it have no real limed subplot data)
inter_all_longul_sp_c = inter_all_longul_sp_c[!inter_all_longul_sp_c$plot == '12_limed',]

## fertilizer and unfertilized
inter_all_longul_sp_c$fertilizer = 1
inter_all_longul_sp_c[inter_all_longul_sp_c$dim == 0,]$fertilizer = 0

## n types
inter_all_longul_sp_c$N_type = 0
inter_all_longul_sp_c$N_type = as.character(inter_all_longul_sp_c$N_type)
inter_all_longul_sp_c[inter_all_longul_sp_c$tplot == '14',]$N_type = 'NO3'
inter_all_longul_sp_c[inter_all_longul_sp_c$tplot == 16,]$N_type = 'NO3'
inter_all_longul_sp_c[inter_all_longul_sp_c$tplot == 17,]$N_type = 'NO3'

inter_all_longul_sp_c[tplot %in% tplot_all[c(1,2,3,4,10,
                                                       11,15,
                                                       18)],]$N_type = 'NH4'

## the amounts of n 
inter_all_longul_sp_c$N_amount = 0

inter_all_longul_sp_c[inter_all_longul_sp_c$tplot %in% tplot_all[c(3,4)],]$N_amount = 148
inter_all_longul_sp_c[inter_all_longul_sp_c$tplot %in% tplot_all[c(2,6,10,11,15,18)],]$N_amount = 96
inter_all_longul_sp_c[inter_all_longul_sp_c$tplot %in% tplot_all[c(1,8,9)],]$N_amount = 48

## P 
inter_all_longul_sp_c$P = 1
inter_all_longul_sp_c[inter_all_longul_sp_c$tplot %in% tplot_all[c(1,5,9,10,
                                                       11,12,13)],]$P = 0

## K
inter_all_longul_sp_c$K = 1
inter_all_longul_sp_c[inter_all_longul_sp_c$tplot %in% tplot_all[c(1,2,5,9,
                                                           12,13,14,
                                                           15,17)],]$K = 0
## NaMg
inter_all_longul_sp_c$NaMg = 1
inter_all_longul_sp_c[inter_all_longul_sp_c$tplot %in% tplot_all[c(1,5,
                                                           9,12,13,
                                                           14,15
                                                           )],]$NaMg = 0
##Si
inter_all_longul_sp_c$Si = 0
inter_all_longul_sp_c[inter_all_longul_sp_c$tplot %in% tplot_all[c(4)],]$Si = 1

inter_all_longul_sp_c[is.na(inter_all_longul_sp_c$subplot),]$subplot = 'limed'

## lime
inter_all_longul_sp_c$lime = 0
inter_all_longul_sp_c[inter_all_longul_sp_c$subplot == 'limed',]$lime = 1

### Add family and functional groups information
source('D:/R projects/Park Grass/data preparation/PG background data.R')

inter_all_longul_sp_c = inter_all_longul_sp_c %>% 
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

inter_all_longul_sp_c = inter_all_longul_sp_c %>% 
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

inter_all_longul_sp_c$fam_ij = paste(inter_all_longul_sp_c$fam_i,
                                 inter_all_longul_sp_c$fam_j,
                                 sep = '_')

inter_all_longul_sp_c = inter_all_longul_sp_c %>% 
  mutate(fg_i = case_when(
    sp_bio_i %in% Grass ~ "Grass",
    sp_bio_i %in% Legume ~ "Legume",
    sp_bio_i %in% Forb ~ "Forb",
    #TRUE ~ "rare"
  ))

inter_all_longul_sp_c = inter_all_longul_sp_c %>% 
  mutate(fg_j = case_when(
    sp_bio_j %in% Grass ~ "Grass",
    sp_bio_j %in% Legume ~ "Legume",
    sp_bio_j %in% Forb ~ "Forb",
    #TRUE ~ "rare"
  ))

inter_all_longul_sp_c$fg_ij = paste(inter_all_longul_sp_c$fg_i,
                                inter_all_longul_sp_c$fg_j,
                                sep = '_')

## clear the fake rare species 
#inter_all_longul_sp_c_clear = subset(inter_all_longul_sp_c,
#                                 !sp_bio_i == 'rare'&
#                                   !sp_bio_j == 'rare')

## delete the messy data
#for (i in 1:length(unique(delete_sp_ul$plot))) {
  #i = 1
#  trans = delete_sp_ul[delete_sp_ul$plot == unique(delete_sp_ul$plot)[i],]
#  for (j in 1:length(unique(trans$species))) {
#  inter_all_longul_sp_c_clear = inter_all_longul_sp_c_clear[!(inter_all_longul_sp_c_clear$plot == unique(delete_sp_ul$plot)[i]&
#                                                            inter_all_longul_sp_c_clear$sp_bio_i == unique(trans$species)[j]),]
#  inter_all_longul_sp_c_clear = inter_all_longul_sp_c_clear[!(inter_all_longul_sp_c_clear$plot == unique(delete_sp_ul$plot)[i]&
#                                                            inter_all_longul_sp_c_clear$sp_bio_j == unique(trans$species)[j]),]
#  }
#}
setwd("D:/R projects/Park Grass/results analysing prior")
write.csv(inter_all_longul_sp_c, 'inter_all_longul_sp_clear.csv')

### filter the sp pairs for showing more than one treats
#sp_pair = unique(inter_all_longul_sp_c_clear$sp_bio_pair)
#inter_all_longul_sp_c_clear_compare = data.frame()
#for (i in 1:length(sp_pair)){
  
#  pf = inter_all_longul_sp_c_clear[inter_all_longul_sp_c_clear$sp_bio_pair == sp_pair[i],]
#  num_treat = unique(pf$treat)
#  if(length(num_treat) < 2)
 # {print(sp_pair[i])
#  } else {
 #   inter_all_longul_sp_clear_compare = rbind(inter_all_longul_sp_clear_compare,
 #                                           pf)  
 # } 
#} 

#write.csv(inter_all_longul_sp_clear_compare, 'inter_all_longul_sp_clear_compare.csv')

