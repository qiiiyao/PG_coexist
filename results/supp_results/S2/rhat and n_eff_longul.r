setwd("D:/Work place for R/data preparation")
all_year_ul = read.csv("all_year_ul.csv", header = T)
all_year_ul = all_year_ul[,-1]
#sort(unique(all_year_ul$year))

### species filter
## long unlimed
library('dplyr')

thirtyperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp_sum)-nrow(plo_sp_sum)*0.3
}
halfperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp_sum)-nrow(plo_sp_sum)*0.5
}
seventyperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp_sum)-nrow(plo_sp_sum)*0.7
}

allZeroes = function(col) {
  sum(col == 0) != nrow(plo_sp)
}
longu_p = na.omit(unique(all_year_ul$fakeplot_u))
sr_longu = data.frame()
longu_p[c(5:9, 11:14, 16:17)]
for (i in c(5:9, 11:14, 16:17)) {
  #i = 1
  plo_sp_all = all_year_ul %>%
    filter(fakeplot_u == longu_p[i])
  
  plo_sp_all_sum = plo_sp_all %>%  
    group_by(plot, year) %>%
    summarise_at(colnames(plo_sp_all)[6:ncol(plo_sp_all)], sum)
  plo_sp = plo_sp_all[,c(6:ncol(plo_sp_all))]
  plo_sp_sum = plo_sp_all_sum[,c(3:ncol(plo_sp_all_sum))]
  #plo_sp = data.frame(rep(NA,nrow(plo_sp)))
  
  plo_sp_end = data.frame(plo_sp)
  plo_sp_sum_end = data.frame(plo_sp_sum)
  
  plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end, 2, halfperZeroes)])
  plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
  
  plo_sp_0count = data.frame(plo_sp[,apply(plo_sp, 2, allZeroes)])
  
  sr_all = ncol(plo_sp_0count)
  fit_all = paste(colnames(plo_sp_0count), collapse = ',')
  
  sr_fit = ncol(plo_sp_end_count)
  fit_sp = paste(colnames(plo_sp_end_count), collapse = ',')
  bio_fit = sum(plo_sp_end_count)
  
  sr_rare = sr_all-sr_fit
  fit_rare = paste(colnames(plo_sp_0count)[!(colnames(plo_sp_0count) %in% colnames(plo_sp_end_count))],
                   collapse = ',')
  bio_rare = sum(plo_sp_0count)-bio_fit
  rare_propotion = (bio_rare/(bio_fit+bio_rare))
  filter = 0.5
  if (sr_fit < 10) {
    plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end,
                                                          2,
                                                          thirtyperZeroes)]) # 30% 
    plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
    filter = 0.3
  } else if (sr_fit > 20 & rare_propotion < 0.05) {
    plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end,
                                                          2,
                                                          seventyperZeroes)]) # 70% 
    plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
    filter = 0.7
  }
  
  sp_bio = colnames(plo_sp_end_count)
  if(longu_p[i] == '14_ulimed'){
    sp_bio = sp_bio[-8]
  }
  rhat = matrix(data = 100, nrow = length(sp_bio), ncol = 1+length(sp_bio))
  n_eff = matrix(data = 100, nrow = length(sp_bio), ncol = 1+length(sp_bio))
  
  for (j in 1:length(sp_bio)) {
    
    r_neff = read.csv(paste("D:/Work place for R/fit species/fit_sp_longu/rds (2)/r_n_eff_longu_",
                            plot = longu_p[i],
                            sp_bio[j],
                            ".csv",
                            sep=""), header = T)
    
    rhat[j,] = r_neff[,3][c(1:1+length(sp_bio))] 
    n_eff[j,] = r_neff[,2][c(1:1+length(sp_bio))]
    
  }
  
  rhat_mean = mean(rhat)
  n_eff_mean = mean(n_eff)
  rhat_sd = sd(rhat)
  n_eff_sd = sd(n_eff)
  
  sr_fit = ncol(plo_sp_end_count)
  fit_sp = paste(colnames(plo_sp_end_count), collapse = ',')
  bio_fit = sum(plo_sp_end_count)
  
  sr_rare = sr_all-sr_fit
  fit_rare = paste(colnames(plo_sp_0count)[!(colnames(plo_sp_0count) %in% colnames(plo_sp_end_count))],
                   collapse = ',')
  bio_rare = sum(plo_sp_0count)-bio_fit
  rare_propotion = (bio_rare/(bio_fit+bio_rare))
  sr_1 = data.frame(plot = longu_p[i], sr_all = sr_all,
                    fit_sp = fit_sp, fit_rare = fit_rare,
                    sr_fit = sr_fit, sr_rare = sr_rare,
                    bio_fit = bio_fit, bio_rare = bio_rare,
                    rare_propotion = rare_propotion,
                    filter = filter,
                    rhat_mean = rhat_mean,
                    rhat_sd = rhat_sd,
                    n_eff_mean = n_eff_mean,
                    n_eff_sd = n_eff_sd)
  
  sr_longu = rbind(sr_longu, sr_1)
  
  if (ncol(plo_sp_end_count) < 2) {
    plo_sp_end_rare = apply(select(plo_sp_end, setdiff(colnames(plo_sp_end),
                                                       'Hol.lan')),
                            1,sum,na.rm=T)
    colnames(plo_sp_end_count) = 'Hol.lan'
    all_longu_sp[[i]] = cbind(plo_sp_all[,c(1:4)],
                              plo_sp_end_count,
                              rare = plo_sp_end_rare)
    
  } else if (sum(apply(select(plo_sp_end,
                              setdiff(colnames(plo_sp_end),
                                      colnames(plo_sp_end_count))),
                       1,sum,na.rm=T)) == 0)  { 
    all_longu_sp[[i]] = cbind(plo_sp_all[,c(1:4)],
                              plo_sp_end_count)} 
  else {
    plo_sp_end_rare = apply(select(plo_sp_end, setdiff(colnames(plo_sp_end),
                                                       colnames(plo_sp_end_count))),
                            1,sum,na.rm=T)
    all_longu_sp[[i]] = cbind(plo_sp_all[,c(1:4)],
                              plo_sp_end_count,
                              rare = plo_sp_end_rare)
  }
}

### long limed
library('dplyr')
longl_p = na.omit(unique(all_year_ul$fakeplot_l))
sr_longl = data.frame()
for (i in 1:length(longl_p)) {
  #i = 1
  plo_sp_all = all_year_ul %>%
    filter(fakeplot_l == longl_p[i])
  
  plo_sp_all_sum = plo_sp_all %>%  
    group_by(plot, year) %>%
    summarise_at(colnames(plo_sp_all)[6:ncol(plo_sp_all)], sum)
  plo_sp = plo_sp_all[,c(6:ncol(plo_sp_all))]
  plo_sp_sum = plo_sp_all_sum[,c(3:ncol(plo_sp_all_sum))]
  #plo_sp = data.frame(rep(NA,nrow(plo_sp)))
  
  thirtyperZeroes = function(col) {
    sum(col == 0) <=  nrow(plo_sp_sum)-nrow(plo_sp_sum)*0.3
  }
  halfperZeroes = function(col) {
    sum(col == 0) <=  nrow(plo_sp_sum)-nrow(plo_sp_sum)*0.5
  }
  seventyperZeroes = function(col) {
    sum(col == 0) <=  nrow(plo_sp_sum)-nrow(plo_sp_sum)*0.7
  }
  plo_sp = plo_sp_all[,c(6:ncol(plo_sp_all))]
  
  allZeroes = function(col) {
    sum(col == 0) != nrow(plo_sp)
  }
  
  plo_sp_end = data.frame(plo_sp)
  plo_sp_sum_end = data.frame(plo_sp_sum)
  
  plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end, 2, halfperZeroes)])
  plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
  
  plo_sp_0count = data.frame(plo_sp[,apply(plo_sp, 2, allZeroes)])
  
  sr_all = ncol(plo_sp_0count)
  fit_all = paste(colnames(plo_sp_0count), collapse = ',')
  
  sr_fit = ncol(plo_sp_end_count)
  fit_sp = paste(colnames(plo_sp_end_count), collapse = ',')
  bio_fit = sum(plo_sp_end_count)
  
  sr_rare = sr_all-sr_fit
  fit_rare = paste(colnames(plo_sp_0count)[!(colnames(plo_sp_0count) %in% colnames(plo_sp_end_count))],
                   collapse = ',')
  bio_rare = sum(plo_sp_0count)-bio_fit
  rare_propotion = (bio_rare/(bio_fit+bio_rare))
  filter = 0.5
  if (sr_fit < 10 & longl_p[i] != '4_2_limed') {
    plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end,
                                                          2,
                                                          thirtyperZeroes)]) # 30% 
    plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
    filter = 0.3
  } else if (sr_fit > 20 & rare_propotion < 0.05) {
    plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end,
                                                          2,
                                                          seventyperZeroes)]) # 70% 
    plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
    filter = 0.7
  }
  
  sp_bio = colnames(plo_sp_end_count)
  
  rhat = matrix(data = 100, nrow = length(sp_bio), ncol = 1+length(sp_bio))
  n_eff = matrix(data = 100, nrow = length(sp_bio), ncol = 1+length(sp_bio))
  
  for (j in 1:length(sp_bio)) {
    
    r_neff = read.csv(paste("D:/Work place for R/fit species/fit_sp_longl/rds (2)/r_n_eff_longl_",
                            plot = longl_p[i],
                            sp_bio[j],
                            ".csv",
                            sep=""), header = T)
    
    rhat[j,] = r_neff[,3][c(1:1+length(sp_bio))] 
    n_eff[j,] = r_neff[,2][c(1:1+length(sp_bio))]
    
  }
  
  rhat_mean = mean(rhat)
  n_eff_mean = mean(n_eff)
  rhat_sd = sd(rhat)
  n_eff_sd = sd(n_eff)
  
  sr_fit = ncol(plo_sp_end_count)
  fit_sp = paste(colnames(plo_sp_end_count), collapse = ',')
  bio_fit = sum(plo_sp_end_count)
  
  sr_rare = sr_all-sr_fit
  fit_rare = paste(colnames(plo_sp_0count)[!(colnames(plo_sp_0count) %in% colnames(plo_sp_end_count))],
                   collapse = ',')
  bio_rare = sum(plo_sp_0count)-bio_fit
  rare_propotion = (bio_rare/(bio_fit+bio_rare))
  sr_1 = data.frame(plot = longl_p[i], sr_all = sr_all,
                    fit_sp = fit_sp, fit_rare = fit_rare,
                    sr_fit = sr_fit, sr_rare = sr_rare,
                    bio_fit = bio_fit, bio_rare = bio_rare,
                    rare_propotion = rare_propotion,
                    filter = filter,
                    rhat_mean = rhat_mean,
                    rhat_sd = rhat_sd,
                    n_eff_mean = n_eff_mean,
                    n_eff_sd = n_eff_sd)
  
  sr_longl = rbind(sr_longl, sr_1)
  
}

write.csv(sr_longu, 'D:/Work place for R/Appendix/sr_longu.csv')
write.csv(sr_longl, 'D:/Work place for R/Appendix/sr_longl.csv')
