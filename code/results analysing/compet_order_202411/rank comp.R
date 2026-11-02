#### competition matrix based on fitness differences ####
library('dplyr')

### import the data
inter_all_merge_justclear = read.csv('D:/Work place for R/results analysing lme/merge_sp_results_analyzing/inter_all_merge_justclear.csv')
inter_all_merge_justclear = arrange(inter_all_merge_justclear,
                                    inter_all_merge_justclear$plot,
                                    inter_all_merge_justclear$sp_bio_pair)
r_all = list()
a_all = list()
for (i in 1:length(unique(inter_all_merge_justclear$plot))) {
  #i = 29
  plot = unique(inter_all_merge_justclear$plot)[i]
  trans = inter_all_merge_justclear[inter_all_merge_justclear$plot == plot,]
  sp = sort(unique(trans$sp_bio_i))
  r_i = data.frame(plot = plot, sp = sp, r = NA, trans[1,13:ncol(trans)])
  a_i = matrix(data = NA, nrow = length(sp), ncol = length(sp))
  for (j in 1:length(sp)) {
    r_i[j,3] = unique(trans[trans$sp_bio_i == sp[j],]$r_i)
    for (k in 1:length(sp)) {
      if (j != k){
        a_i[j,k] = trans[trans$sp_bio_i == sp[j] & 
                           trans$sp_bio_j == sp[k],]$aij
      } else {
        a_i[j,k] = unique(trans[trans$sp_bio_i == sp[j], ]$aii)
      }
    }
  }
  r_i
  colnames(a_i) = sp
  row.names(a_i) = sp
  r_all[[i]] = r_i
  a_all[[i]] = a_i
}

#3# calculate the order the species different plot
comp_order_all = data.frame()
for (z in 1:length(a_all)) {
  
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
cm_fd_f$count = rowSums(cm_fd_f != 1, na.rm = T)
cm_fd_f = arrange(cm_fd_f,
                  cm_fd_f$count)
com_order_1 = row.names(cm_fd_f)
# delete the rare species components
com_order_1 = com_order_1[!com_order_1 %in% c('rare')]
com_order = paste(com_order_1, collapse = '>')
# combine the data frame
inf = r_i_all %>% select(dim, pH, yield_cut1, treat,
                         subplot, tplot, fertilizer,
                         N_type, N_amount, P, K,
                         NaMg, Si, lime, transient,
                         data)
length(com_order_1)
trans_1 = data.frame(comp_order = com_order,
                     plot = unique(r_i_all$plot),
                     sr = unique(r_i_all$sr),
                     sr_clear = length(com_order_1),
                     inf[1,])

comp_order_all = rbind(trans_1, comp_order_all)

}

write.csv(comp_order_all, "comp_order_all_newer.csv")

comp_order_all = read.csv('comp_order_all_newer.csv')

comp_order_all_newer = comp_order_all %>% arrange(dim,
                                                  tplot,
                                                  subplot)
write.csv(comp_order_all_newer, "comp_order_all_newer.csv")
