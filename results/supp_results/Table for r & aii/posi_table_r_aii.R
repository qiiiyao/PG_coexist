## load packages
library('dplyr')
library('tidyr')

## set the work place
setwd("D:/Work place for R/Appendix/Table for r & aii")

## Processing
p1 <- read.csv('inter_posi_all_abcd_sp.csv',header = T)
p2 <- rbind(p1,p1)
p2$sp_i_j <- c(p1$sp_bio_i,p1$sp_bio_j)
p2$aii_i_j <- c(p1$aii,p1$ajj)
p2$r_i_j <- c(p1$r_i,p1$r_j)
p2$fg_i_j <- c(p1$fg_i,p1$fg_j)
p3 <- filter(p2, sp_i_j %in% c('Agr.cap','Alo.pra','Ant.odo','Arr.ela','Dac.glo',
                               'Fes.rub','Hol.lan','Poa.pra','Her.sph','Ach.mil',
                               'Cen.nig','Leo.his','Tar.off','Pla.lan','Rum.ace',
                               'Ran.acr','San.min','Lat.pra','Lot.cor','Tri.pra'))

p3$t_sub = paste(p3$treat, p3$subplot, sep = '_')

# Covert data
p4_r = p3 %>% group_by(sp_i_j, treat, subplot) %>% summarise(r = mean(r_i_j))
p4_aii = p3 %>% group_by(sp_i_j, treat, subplot) %>% summarise(aii = mean(aii_i_j))
p4_r$t_sub = paste(p4_r$treat, p4_r$subplot, sep = '_')
p4_aii$t_sub = paste(p4_aii$treat, p4_aii$subplot, sep = '_')

t_sub = p3 %>% group_by(treat, subplot) %>% summarise(pH = mean(pH),
                                                      sr = mean(sr))
t_sub$t_sub = paste(t_sub$treat, t_sub$subplot, sep = '_')
t_sub = arrange(t_sub, t_sub)
t_sub_all = sort(unique(p3$t_sub))

p5_r = p4_r %>% group_by(sp_i_j) %>% 
  complete(t_sub = t_sub_all, fill = list(pH = 0,
                                          sr = 0,
                                          r = NA))%>% 
  as.data.frame()
p5_aii = p4_aii %>% group_by(sp_i_j) %>% 
  complete(t_sub = t_sub_all, fill = list(pH = 0,
                                          sr = 0,
                                          aii = NA))%>% 
  as.data.frame()

## r
p5_r_sp = split(p5_r, p5_r$sp_i_j)
p6_r_s = p5_r_sp[[1]]
p6_r_s$pH = 0
p6_r_s$sr = 0
p6_r_s = arrange(p6_r_s, p6_r_s$t_sub)
for (i in 1:nrow(p6_r_s)) {
  
  p6_r_s[i,3] = t_sub[i,1]
  p6_r_s[i,4] = t_sub[i,2]
  p6_r_s[i,6] = t_sub[i,3]
  p6_r_s[i,7] = t_sub[i,4]
  
}
p6_r_s = p6_r_s %>% relocate(r, .after = sr)
colnames(p6_r_s)[7] = unique(p6_r_s$sp_i_j)
p6_r = p6_r_s[,3:7]

sp = vector()
for (i in 2:length(p5_r_sp)) {
  p6_r_1 = p6_r_1 = p5_r_sp[[i]]
  p6_r_1$pH = 0
  p6_r_1$sr = 0
  p6_r_1 = arrange(p6_r_1, p6_r_1$t_sub)
  for (j in 1:nrow(p6_r_1)) {
    
    p6_r_1[i,3] = t_sub[i,1]
    p6_r_1[i,4] = t_sub[i,2]
    p6_r_1[i,6] = t_sub[i,3]
    p6_r_1[i,7] = t_sub[i,4]
    
  }
  p6_r_1 = p6_r_1 %>% relocate(r, .after = sr)
  colnames(p6_r_1)[7] = unique(p6_r_1$sp_i_j)
  sp = c(sp,unique(p6_r_1$sp_i_j))
  p6_r = cbind(p6_r, p6_r_1[,7])
}
colnames(p6_r)[6:ncol(p6_r)] = sp

## aii
p5_aii_sp = split(p5_aii, p5_aii$sp_i_j)
p6_aii_s = p5_aii_sp[[1]]
p6_aii_s$pH = 0
p6_aii_s$sr = 0
p6_aii_s = arrange(p6_aii_s, p6_aii_s$t_sub)
for (i in 1:nrow(p6_aii_s)) {
  
  p6_aii_s[i,3] = t_sub[i,1]
  p6_aii_s[i,4] = t_sub[i,2]
  p6_aii_s[i,6] = t_sub[i,3]
  p6_aii_s[i,7] = t_sub[i,4]
  
}
p6_aii_s = p6_aii_s %>% relocate(aii, .after = sr)
colnames(p6_aii_s)[7] = unique(p6_aii_s$sp_i_j)
p6_aii = p6_aii_s[,3:7]

sp = vector()
for (i in 2:length(p5_aii_sp)) {
  p6_aii_1 = p6_aii_1 = p5_aii_sp[[i]]
  p6_aii_1$pH = 0
  p6_aii_1$sr = 0
  p6_aii_1 = arrange(p6_aii_1, p6_aii_1$t_sub)
  for (j in 1:nrow(p6_aii_1)) {
    
    p6_aii_1[i,3] = t_sub[i,1]
    p6_aii_1[i,4] = t_sub[i,2]
    p6_aii_1[i,6] = t_sub[i,3]
    p6_aii_1[i,7] = t_sub[i,4]
    
  }
  p6_aii_1 = p6_aii_1 %>% relocate(aii, .after = sr)
  colnames(p6_aii_1)[7] = unique(p6_aii_1$sp_i_j)
  sp = c(sp,unique(p6_aii_1$sp_i_j))
  p6_aii = cbind(p6_aii, p6_aii_1[,7])
}
colnames(p6_aii)[6:ncol(p6_aii)] = sp

## export the csv
write.csv(p6_r, 'posi_r_compar.csv')
write.csv(p6_aii, 'posi_aii_compar.csv')