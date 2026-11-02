#R-code of "A structural approach for understanding multispecies coexistence" by:
#Serguei Saavedra, Rudolf P. Rohr, Jordi Bascompte, Oscar Godoy, Nathan J.B. Kraft,
#and Jonathan M. Levine
#published in: Ecological Monographs
rm(list = ls()) 
library('dplyr')
source('D:/EDGE/doi_10.5061_dryad.v9f5s__v1/R-code/toolbox_coexistence.R')
source('D:/EDGE/doi_10.5061_dryad.v9f5s__v1/R-code/toolbox_figure.R')
source('D:/R projects/Park Grass/data preparation/data preparation for abcd_sp.R')

setwd("D:/R projects/Park Grass")
### import the data
inter_all_merge_justclear = read.csv('results analysing prior/merge_sp_results_analyzing/inter_all_merge_justclear.csv')
inter_all_merge_justclear = arrange(inter_all_merge_justclear,
                                    inter_all_merge_justclear$plot,
                                    inter_all_merge_justclear$sp_bio_pair)

setwd("D:/R projects/Park Grass/Appendix prior/structural approach")

r_all = list()
a_all = list()

## Calculating competition matrix
for (i in 1:length(unique(inter_all_merge_justclear$plot))) {
  #i = 29
  plot = unique(inter_all_merge_justclear$plot)[i]
  trans = inter_all_merge_justclear[inter_all_merge_justclear$plot == plot,]
  sp = sort(unique(trans$sp_bio_i))
  r_i = cbind(plot = plot, sp = sp, r = NA, trans[1,13:ncol(trans)])
  a_i = matrix(data = NA, nrow = length(sp), ncol = length(sp))
  for (j in 1:length(sp)) {
    r = unique(trans[trans$sp_bio_i == sp[j],]$r_i)
    r_i[j,3] = r 
    for (k in 1:length(sp)) {
      if (j != k){
    a_i[j,k] = unique(trans[trans$sp_bio_i == sp[j] & 
                       trans$sp_bio_j == sp[k],]$aij)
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


### calculate snd, sfd
struapproa_all = data.frame()

for (i in 1:length(a_all)) {
  #i = 29
  a_i = a_all[[i]]
  r_i_all = r_all[[i]]
  
  r_i = r_i_all$r
  
  #structural niche difference (Omega)(output on a log scale)
  
  n = nrow(a_i)
  Sigma = solve(t(a_i) %*% a_i)
  d = pmvnorm(lower = rep(0,n),
               upper = rep(Inf,n),
               mean = rep(0,n),
               sigma = Sigma)
  out = log10(d[1]) + n * log10(2)
  snd = Omega(a_i)
  
  #centroid of the feasibility domain
  r_c = r_centroid(a_i)
  
  #structural fitness difference (theta), for a given vecotr of intrinsic growth rates (r = (1,1,1)), 
  sfd = theta(a_i,r_i)
  
  #test if the system (alpah,r) is feasible
  fes = test_feasibility(a_i,r_i)
  
  #test the feasibility of all the pairs in the system (alpah,r)
  #test_feasibility_pairs(a_i,r_i)
  
  #compute the overlap between the feasibility domain and the domain of coexistence of all the pairs (with 10000 randomizations)
  overlap = compute_overlap(a_i, 10000)
  inf = r_i_all %>% select(dim, pH, yield_cut1, treat,
                     subplot, tplot, fertilizer,
                     N_type, N_amount, P, K,
                     NaMg, Si, lime, transient,
                     data)
  sr = unique(r_i_all$sr)
  stru_approa_1 = data.frame(plot = unique(r_i_all$plot),
                             sr = sr,
                    sfd = sfd,
                    snd = snd,
                    fes = fes,
                    overlap = overlap, inf[1,], r_mean = mean(r_i_all$r))
  
  struapproa_all = rbind(stru_approa_1,
                         struapproa_all)
}

write.csv(struapproa_all, 'struapproa_all_end_newer.csv')

plot(struapproa_all$dim, struapproa_all$snd)
plot(struapproa_all$dim, struapproa_all$sfd)


