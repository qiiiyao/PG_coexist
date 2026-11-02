## load packages
library('dplyr')
library('tidyr')

## set the work place
setwd("D:/Work place for R/Appendix/Table for r & aii")

## Processing
d1 <- read.csv('inter_all_merge_sp_clear_compare_half1.csv',header = T)
d2 <- rbind(d1,d1)
d2$sp_i_j <- c(d1$sp_bio_i,d1$sp_bio_j)
d2$aii_i_j <- c(d1$aii,d1$ajj)
d2$r_i_j <- c(d1$r_i,d1$r_j)
d2$fg_i_j <- c(d1$fg_i,d1$fg_j)
d3 <- filter(d2, sp_i_j %in% c('Agr.cap','Alo.pra','Ant.odo','Arr.ela','Dac.glo',
                               'Fes.rub','Hol.lan','Poa.pra','Her.sph','Ach.mil',
                               'Cen.nig','Leo.his','Tar.off','Pla.lan','Rum.ace',
                               'Ran.acr','San.min','Lat.pra','Lot.cor','Tri.pra'))

d3$t_sub = paste(d3$treat, d3$subplot, sep = '_')

# Covert data
d4_r = d3 %>% group_by(sp_i_j, treat, subplot) %>% summarise(r = mean(r_i_j))
d4_aii = d3 %>% group_by(sp_i_j, treat, subplot) %>% summarise(aii = mean(aii_i_j))
d4_r$t_sub = paste(d4_r$treat, d4_r$subplot, sep = '_')
d4_aii$t_sub = paste(d4_aii$treat, d4_aii$subplot, sep = '_')

t_sub = d3 %>% group_by(treat, subplot) %>% summarise(pH = mean(pH),
                                                      sr = mean(sr))
t_sub$t_sub = paste(t_sub$treat, t_sub$subplot, sep = '_')
t_sub = arrange(t_sub, t_sub)
t_sub_all = sort(unique(d3$t_sub))

d5_r = d4_r %>% group_by(sp_i_j) %>% 
                complete(t_sub = t_sub_all, fill = list(pH = 0,
                                                        sr = 0,
                                                        r = NA))%>% 
                as.data.frame()
d5_aii = d4_aii %>% group_by(sp_i_j) %>% 
  complete(t_sub = t_sub_all, fill = list(pH = 0,
                                          sr = 0,
                                          aii = NA))%>% 
  as.data.frame()

## r
d5_r_sp = split(d5_r, d5_r$sp_i_j)
d6_r_s = d5_r_sp[[1]]
d6_r_s$pH = 0
d6_r_s$sr = 0
d6_r_s = arrange(d6_r_s, d6_r_s$t_sub)
for (i in 1:nrow(d6_r_s)) {
  
  d6_r_s[i,3] = t_sub[i,1]
  d6_r_s[i,4] = t_sub[i,2]
  d6_r_s[i,6] = t_sub[i,3]
  d6_r_s[i,7] = t_sub[i,4]
  
}
d6_r_s = d6_r_s %>% relocate(r, .after = sr)
colnames(d6_r_s)[7] = unique(d6_r_s$sp_i_j)
d6_r = d6_r_s[,3:7]

sp = vector()
for (i in 2:length(d5_r_sp)) {
  d6_r_1 = d6_r_1 = d5_r_sp[[i]]
  d6_r_1$pH = 0
  d6_r_1$sr = 0
  d6_r_1 = arrange(d6_r_1, d6_r_1$t_sub)
  for (j in 1:nrow(d6_r_1)) {
    
    d6_r_1[i,3] = t_sub[i,1]
    d6_r_1[i,4] = t_sub[i,2]
    d6_r_1[i,6] = t_sub[i,3]
    d6_r_1[i,7] = t_sub[i,4]
    
  }
  d6_r_1 = d6_r_1 %>% relocate(r, .after = sr)
  colnames(d6_r_1)[7] = unique(d6_r_1$sp_i_j)
  sp = c(sp,unique(d6_r_1$sp_i_j))
  d6_r = cbind(d6_r, d6_r_1[,7])
}
colnames(d6_r)[6:ncol(d6_r)] = sp

## aii
d5_aii_sp = split(d5_aii, d5_aii$sp_i_j)
d6_aii_s = d5_aii_sp[[1]]
d6_aii_s$pH = 0
d6_aii_s$sr = 0
d6_aii_s = arrange(d6_aii_s, d6_aii_s$t_sub)
for (i in 1:nrow(d6_aii_s)) {
  
  d6_aii_s[i,3] = t_sub[i,1]
  d6_aii_s[i,4] = t_sub[i,2]
  d6_aii_s[i,6] = t_sub[i,3]
  d6_aii_s[i,7] = t_sub[i,4]
  
}
d6_aii_s = d6_aii_s %>% relocate(aii, .after = sr)
colnames(d6_aii_s)[7] = unique(d6_aii_s$sp_i_j)
d6_aii = d6_aii_s[,3:7]

sp = vector()
for (i in 2:length(d5_aii_sp)) {
  d6_aii_1 = d6_aii_1 = d5_aii_sp[[i]]
  d6_aii_1$pH = 0
  d6_aii_1$sr = 0
  d6_aii_1 = arrange(d6_aii_1, d6_aii_1$t_sub)
  for (j in 1:nrow(d6_aii_1)) {
    
    d6_aii_1[i,3] = t_sub[i,1]
    d6_aii_1[i,4] = t_sub[i,2]
    d6_aii_1[i,6] = t_sub[i,3]
    d6_aii_1[i,7] = t_sub[i,4]
    
  }
  d6_aii_1 = d6_aii_1 %>% relocate(aii, .after = sr)
  colnames(d6_aii_1)[7] = unique(d6_aii_1$sp_i_j)
  sp = c(sp,unique(d6_aii_1$sp_i_j))
  d6_aii = cbind(d6_aii, d6_aii_1[,7])
}
colnames(d6_aii)[6:ncol(d6_aii)] = sp

## export the csv
write.csv(d6_r, 'l_r_compar.csv')
write.csv(d6_aii, 'l_aii_compar.csv')
