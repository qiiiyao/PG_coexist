#### competition matrix based on fitness differences ####
rm(list = ls())
library(dplyr)
library(lme4)
library(effects)
library(plotrix)
library(igraph)

setwd("D:/R projects/Park Grass")

### import the data
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_l.rdata")
inter_all_merge_justclear = inter_all_merge_justclear_l$ricker_log
rm(inter_all_merge_justclear_l)

inter_all_merge_justclear = arrange(inter_all_merge_justclear,
                                    inter_all_merge_justclear$plot,
                                    inter_all_merge_justclear$sp_bio_pair)

## intransitivity calculation
r_all = list()
fd_all = list()

for (i in 1:length(unique(inter_all_merge_justclear$plot))) {
  #i = 29
  plot = unique(inter_all_merge_justclear$plot)[i]
  trans = inter_all_merge_justclear[inter_all_merge_justclear$plot == plot,]
  sp = sort(unique(trans$sp_bio_i))
  r_i = data.frame(plot = plot, sp = sp, r = NA, trans[1,13:ncol(trans)])
  fd_i = matrix(data = NA, nrow = length(sp), ncol = length(sp))
  for (j in 1:length(sp)) {
    r_i[j,3] = unique(round(trans[trans$sp_bio_i == sp[j],]$r_i, 6))
    for (k in 1:length(sp)) {
      if (j != k){
        fd_i[j,k] = trans[trans$sp_bio_i == sp[j] & 
                           trans$sp_bio_j == sp[k],]$fd
      } else {
        fd_i[j,k] = NA
      }
    }
  }
  r_i
  colnames(fd_i) = sp
  row.names(fd_i) = sp
  r_all[[i]] = r_i
  fd_all[[i]] = fd_i
}

#3# Calculate intransitivity for different plot
intri_all = data.frame()
for (z in 1:length(fd_all)) {
  #z = 1
  fitness.diff_ij = fd_all[[z]]
  r_i_all = r_all[[z]]
  
  sp_pa = colnames(fitness.diff_ij)
  

  for (i in 1:length(sp_pa)) {
  
  cm_fd_f = matrix(nrow=nrow(fitness.diff_ij), ncol=nrow(fitness.diff_ij))
  
  for (i in 1:length(sp_pa)) {
    for (j in i+1:length(sp_pa)){
      if(j > length(sp_pa)) break()
      
      if(fitness.diff_ij[i,j]>1) {
        cm_fd_f[i, j] = 1; cm_fd_f[j, i] = 0
      } else {
        cm_fd_f[i, j] = 0; cm_fd_f[j, i] = 1
      }
      
    }
  }
  }
  colnames(cm_fd_f) = sp_pa
  rownames(cm_fd_f) = sp_pa
  cm_fd_f = data.frame(cm_fd_f)
  
  cm_fd_f$rowsum = rowSums(cm_fd_f, na.rm=T)
  cm_fd_f["colsum", ] = colSums(cm_fd_f, na.rm=T)
  cm_fd_f_o = with(cm_fd_f, cm_fd_f[order(-rowsum),])# in negative rowsum order
  cm_fd_f_o = t(cm_fd_f_o)
  cm_fd_f_o = as.data.frame(cm_fd_f_o)
  cm_fd_f_o = with(cm_fd_f_o, cm_fd_f_o[order(colsum),])# in positive colsum order
  cm_fd_f_o = t(cm_fd_f_o)
  cm_fd_f_o = as.data.frame(cm_fd_f_o)
  cm_fd_f_o = cm_fd_f_o[-1, -ncol(cm_fd_f_o)] 
  cm_fd_f_o["match", ] = match(colnames(cm_fd_f_o), rownames(cm_fd_f_o))
  cm_fd_f_o = t(cm_fd_f_o)
  cm_fd_f_o = as.data.frame(cm_fd_f_o)
  cm_fd_f_o = with(cm_fd_f_o, cm_fd_f_o[order(match),])
  cm_fd_f_o = t(cm_fd_f_o)
  cm_fd_f_o = as.data.frame(cm_fd_f_o)
  cm_fd_f_o = cm_fd_f_o[-nrow(cm_fd_f_o),]
  cm_fd_f_o
  
  rowsum_i = rowSums(cm_fd_f_o, na.rm=T)
  sr_i = ncol(cm_fd_f_o) # species number
  
  if (sr_i < 3){
    print(unique(r_i_all$plot)) # must have more than two species
    } else {
    
  #@ Monsuur and Storcken??s v
  rowsum_i_s = sort(rowsum_i)
  hierO = 0:(sr_i-1)
  MSv_i = sum(abs(rowsum_i_s-hierO))/2
  
  #@ Petraitis's I
  
  if(sr_i %in% seq(2, 50, 2)) { # according to Petraitis 1979 (but Laird et al. 2018 pointed out the mistakes therein), for an odd number of species, M = (n2 - 1)/8; If n is even, M=(n2 - 2n)/8
    Pi_i = MSv_i/((sr_i^2 - 2*sr_i)/8)
  } else {
    Pi_i = MSv_i/((sr_i^2 - 1)/8)
  }
  
  #@ Ulrich's I
  cm_fd_f_o = cm_fd_f_o
  cm_fd_f_o[upper.tri(cm_fd_f_o)] = NA
  sum_i_u = unlist(cm_fd_f_o)
  Ui_i = sum(sum_i_u, na.rm=T)/((sr_i^2 - sr_i)/2)
  
  #@ Kendall and Babington Smith??s d
  if(sr_i %in% seq(2, 50, 2)) { # dmax=(n3 - n)/24 for odd values of n and dmax=(n3 - 4n)/24 for even values of n.
    KBd_i = (ncol(combn(sr_i, 3)) - sum(rowsum_i*(rowsum_i-1)/2))/((sr_i^3 - 4*sr_i)/24)
  } else {
    KBd_i = (ncol(combn(sr_i, 3)) - sum(rowsum_i*(rowsum_i-1)/2))/((sr_i^3 - sr_i)/24)
  }
  
  #@ Unbeatability (u) and always-beatability (a)
  if(sum(cm_fd_f_o[1,], na.rm=T)==sr_i-1){UBu_i = 1} else{UBu_i = 0}
  if(sum(cm_fd_f_o[sr_i,], na.rm=T)==0){ABa_i = 1} else{ABa_i = 0}
  
  # combine the data frame
  inf = r_i_all %>% select(subplot, tplot, fertilizer, N_type,
                           N_amount, P, K, NaMg, Si, lime)
  trans_1 = data.frame(KBd = KBd_i, Ui = Ui_i, Pi = Pi_i, MSv = MSv_i,
                       UBu = UBu_i, ABa = ABa_i,
                       plot = unique(r_i_all$plot),
                       sr = unique(r_i_all$sr),
                       sr_clear = sr_i,
                       inf[1,])
  
  intri_all = rbind(trans_1, intri_all)
  }
  
}

hist(intri_all$Pi)
hist(intri_all$KBd) # most plot's d values is around 0.4, which means low intransitivity.

intri_all = intri_all %>% arrange(tplot,
                                  subplot)
save(intri_all, file = 'results analysing prior/compet_order_202411/intri_all.rdata')


plot_kbd = ggplot()+
           geom_histogram(data = intri_all, aes(x = KBd)) + 
           theme_test()

plot_Pi = ggplot()+
  geom_histogram(data = intri_all, aes(x = Pi)) + 
  theme_test()

plot_Ui = ggplot()+
  geom_histogram(data = intri_all, aes(x = Ui)) + 
  theme_test()

#### merge plots ####
Fig_S2 = ggarrange(plot_kbd,
                   plot_Pi,
                   plot_Ui,
                  labels = c('a)', 'b)', 'c)'),
                  common.legend = T)

ggsave('results analysing prior/Main_plot_202410/Fig_S2_ricker_log.svg',
       plot = Fig_S2, 
       width = 20, height = 20, dpi = 600, units = 'cm',
       limitsize = F)



## @Bezembinder's delta calculating ##
for (z in 1:length(a_all)) {
  z = 1
  a_i_all = a_all[[z]]
  r_i_all = r_all[[z]]
  
  sp_pa = colnames(a_i_all)
  
  fitness.diff_ij = matrix(nrow=length(sp_pa), ncol=length(sp_pa))
  
  for (i in 1:length(sp_pa)) {
    
    # alphas
    for (j in i+1:(length(sp_pa))){
      if(j > (length(sp_pa))) break()
      
      aii = a_i_all[sp_pa[i], sp_pa[i]]
      aij = a_i_all[sp_pa[i], sp_pa[j]] ###
      aji = a_i_all[sp_pa[j], sp_pa[i]] ###
      ajj = a_i_all[sp_pa[j], sp_pa[j]]
      
      fitness.diff.ij = sqrt( ((ajj)*(aji))/((aii)*(aij)) )
      
      fitness.diff_ij[i, j] = fitness.diff.ij
    }
  }
  colnames(fitness.diff_ij) = sp_pa
  rownames(fitness.diff_ij) = sp_pa
  
  cm_fd_f = matrix(nrow=nrow(fitness.diff_ij), ncol=nrow(fitness.diff_ij))
  
  for (i in 1:length(sp_pa)) {
    for (j in i+1:length(sp_pa)){
      if(j > length(sp_pa)) break()
      
      if(fitness.diff_ij[i,j]>1) {
        cm_fd_f[i, j] = 1; cm_fd_f[j, i] = 0
      } else {
        cm_fd_f[i, j] = 0; cm_fd_f[j, i] = 1
      }
      
    }
  }
  
  colnames(cm_fd_f) = sp_pa
  rownames(cm_fd_f) = sp_pa
  cm_fd_f = data.frame(cm_fd_f)
  
  cm_fd_f$rowsum = rowSums(cm_fd_f, na.rm=T)
  cm_fd_f["colsum", ] = colSums(cm_fd_f, na.rm=T)
  cm_fd_f_o = with(cm_fd_f, cm_fd_f[order(-rowsum),])# in negative rowsum order
  cm_fd_f_o = t(cm_fd_f_o)
  cm_fd_f_o = as.data.frame(cm_fd_f_o)
  cm_fd_f_o = with(cm_fd_f_o, cm_fd_f_o[order(colsum),])# in positive colsum order
  cm_fd_f_o = t(cm_fd_f_o)
  cm_fd_f_o = as.data.frame(cm_fd_f_o)
  cm_fd_f_o = cm_fd_f_o[-1, -ncol(cm_fd_f_o)] 
  cm_fd_f_o["match", ] = match(colnames(cm_fd_f_o), rownames(cm_fd_f_o))
  cm_fd_f_o = t(cm_fd_f_o)
  cm_fd_f_o = as.data.frame(cm_fd_f_o)
  cm_fd_f_o = with(cm_fd_f_o, cm_fd_f_o[order(match),])
  cm_fd_f_o = t(cm_fd_f_o)
  cm_fd_f_o = as.data.frame(cm_fd_f_o)
  cm_fd_f_o = cm_fd_f_o[-nrow(cm_fd_f_o),]
  cm_fd_f_o
  
  rowsum_i = rowSums(cm_fd_f_o, na.rm=T)
  sr_i = ncol(cm_fd_f_o) # species number
  
  #@ Bezembinder's delta
  loop_lth = seq(3, sr_i, 1)
  pair = data.frame() # to save intransitive pairs for calculating Bezembinder's delta
  sp_i = colnames(cm_fd_f_o)
  
  for (j in 1:length(loop_lth)) {
    
    lth_j <- loop_lth[j]
    
    if(sr_i < lth_j){
      break()
    } else {
      
      cb <- combn(sp_i, lth_j)
      
      for (k in 1:ncol(cb)){
        
        sp_k <- cb[,k]
        sp_k_cb <- combn(sp_k, 2)
        num <- ncol(sp_k_cb)
        sp_match <- match(sp_k, sp_i)
        intr_cb <- cm_fd_f_o[sort(sp_match), sort(sp_match)]
        
        ## code to detect intransitive loop
        intr_cb <- as.matrix(intr_cb)
        g <- graph_from_adjacency_matrix(intr_cb)
        
        ifelse(is.connected(g, mode="strong")==TRUE, intr_k <- 1, intr_k <- 0) ## in the case of pure intransitivity, is.connected(g, mode="strong")==TRUE
        
        lth_j_k <- rep(lth_j, num) # loop length
        k_k <- rep(k, num) # loop id
        intr_k_rep <- rep(intr_k, num) # whether the loop is intransitive
        sp_pair <- t(sp_k_cb)
        sp_paste <- paste(sp_pair[,1], "_", sp_pair[,2], sep="")
        pair_k <- cbind(lth_j_k, k_k,
                        intr_k_rep,
                        sp_pair, sp_paste)
        
        pair <- rbind(pair, pair_k)
        
        
      }
    }
  }
  
  pair_intr1 <- subset(pair, intr01==1)
  num_pair <- length(unique(pair_intr1$sp_paste)) # number of intransitive pairs
  Bd <- num_pair/((sr_i^2 - sr_i)/2) # Bezembinder's delta
}


