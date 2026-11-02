### Appendix S2
## 1. get the fit species name as 30% standard
library("ggplot2")
library("nloptr")
library("minqa")
library("statmod")
library("Matrix")
library("lme4")
library("rstan")
library("coda")
library("deSolve")
library("BayesianTools")
library("parallel")
library('ggmcmc')
library('dplyr')

setwd("D:/Work place for R/data preparation")
source('D:/Work place for R/data preparation/data preparation for abcd_sp.R') # get all abcd sp obsevration data

thirtyperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp)-nrow(plo_sp)*0.3
}

halfperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp)-nrow(plo_sp)*0.5
}

sixtyperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp)-nrow(plo_sp)*0.6
}

allZeroes = function(col) {
  sum(col == 0) != nrow(plo_sp)
}

fit_sp_r = data.frame()
fit_sp_c = data.frame()
fit_sp_cr = data.frame()
for (i in c(1:83)) {

  plo_sp_all = all_year_since %>%
    filter(plot == plot_d[i])
  trans = all_abcd_sp[[i]]
  sp_bio = colnames(trans[,6:ncol(trans)])
  
  rhat = matrix(data = 100, nrow = length(sp_bio), ncol = 1+length(sp_bio))
  n_eff = matrix(data = 100, nrow = length(sp_bio), ncol = 1+length(sp_bio))
  
  for (j in 1:length(sp_bio)) {
    
  r_neff = read.csv(paste("D:/Work place for R/fit species/fit_species_abcd/rds/r_n_eff_noranr_",
                          plot = plot_d[i],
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
  
  plo_sp_all = arrange(plo_sp_all, 
                       plo_sp_all$rep,
                       plo_sp_all$year)
  
  if(nrow(plo_sp_all) == 61) {
    plo_sp_all = plo_sp_all[-1,]
  } 
  
  plo_sp = plo_sp_all[,c(6:ncol(plo_sp_all))]
  
  plo_sp_end = data.frame(plo_sp[,apply(plo_sp,2,allZeroes)])
  
  plo_sp_end_count = data.frame(plo_sp_end[,
                                           apply(plo_sp_end,
                                                 2, thirtyperZeroes)])
  
  if (ncol(plo_sp_end_count) < 2) {## start looping
    plo_sp_end_rare = apply(select(plo_sp_end, setdiff(colnames(plo_sp_end),
                                                       'Hol.lan')),
                            1,sum,na.rm=T)
    rare = setdiff(colnames(plo_sp_end),'Hol.lan')
    sr_fit = 1
    sr_rare = length(rare)
    bio_fit = sum(plo_sp_end$Hol.lan)
    bio_rare = sum(plo_sp_end_rare)
    colnames(plo_sp_end_count) = 'Hol.lan'
    fit_sp_1 = data.frame(plot = plot_d[i],
                          fit_species = paste(colnames(plo_sp_end_count),
                                              collapse = ','),
                          rare_species = paste(rare,
                                               collapse = ','),
                          sr_fit = sr_fit,
                          sr_rare = sr_rare,
                          bio_fit = bio_fit,
                          bio_rare = bio_rare,
                          rhat_mean = rhat_mean,
                          n_eff_mean = n_eff_mean,
                          rhat_sd = rhat_sd,
                          n_eff_sd = n_eff_sd)
    fit_sp_r = rbind(fit_sp_1, fit_sp_r)
    
  } else if (sum(apply(select(plo_sp_end,
                              setdiff(colnames(plo_sp_end),
                                      colnames(plo_sp_end_count))),
                       1,sum,na.rm=T)) == 0)  { 
    sr_fit = ncol(plo_sp_end_count)
    bio_fit = sum(plo_sp_end_count)

    fit_sp_2 = data.frame(plot = plot_d[i],
                          fit_species = paste(colnames(plo_sp_end_count),
                                              collapse = ','),
                          rare_species = 0,
                          sr_fit = sr_fit,
                          sr_rare = 0,
                          bio_fit = bio_fit,
                          bio_rare = 0,
                          rhat_mean = rhat_mean,
                          n_eff_mean = n_eff_mean,
                          rhat_sd = rhat_sd,
                          n_eff_sd = n_eff_sd)
    fit_sp_c = rbind(fit_sp_2, fit_sp_c)
    
    } else {
      plo_sp_end_rare = apply(select(plo_sp_end, setdiff(colnames(plo_sp_end),
                                                         colnames(plo_sp_end_count))),
                              1,sum,na.rm=T)

      rare = setdiff(colnames(plo_sp_end),
                     colnames(plo_sp_end_count))
      sr_fit = ncol(plo_sp_end_count)
      sr_rare = length(rare)
      bio_fit = sum(plo_sp_end_count)
      bio_rare = sum(plo_sp_end_rare)
      fit_sp_3 = data.frame(plot = plot_d[i],
                            fit_species = paste(colnames(plo_sp_end_count),
                                                collapse = ','),
                            rare_species = paste(rare,
                                                 collapse = ','),
                            sr_fit = sr_fit,
                            sr_rare = sr_rare,
                            bio_fit = bio_fit,
                            bio_rare = bio_rare,
                            rhat_mean = rhat_mean,
                            n_eff_mean = n_eff_mean,
                            rhat_sd = rhat_sd,
                            n_eff_sd = n_eff_sd)
      fit_sp_cr = rbind(fit_sp_3, fit_sp_cr)

                             }
  
  
}

fit_sp_all_0.3 = rbind(fit_sp_r, fit_sp_c, fit_sp_cr)

write.csv(fit_sp_all_0.3, 'D:/Work place for R/Appendix/fit_sp_all_0.3.csv')

## read this data
fit_sp_all_0.3 = read.csv('D:/Work place for R/Appendix/S2/fit_sp_all_0.3.csv', header = T)
fit_sp_all_0.5 = read.csv('D:/Work place for R/Appendix/S2/fit_sp_all_0.5.csv', header = T)
fit_sp_all_0.3 = arrange(fit_sp_all_0.3,
                         fit_sp_all_0.3$plot)


fit_sp_all_0.5 = fit_sp_all_0.5 %>% filter(!(plot %in% c('2_1a',
                                                        '2_1b',
                                                        '2_1c',
                                                        '2_1d')))

fit_sp_all_0.5 = arrange(fit_sp_all_0.5,
                         fit_sp_all_0.5$plot)
diff_all = data.frame()
for (i in 1:79) {
  sp_0.3 = unlist(str_split(fit_sp_all_0.3[i,3],','))
  sp_0.5 = unlist(str_split(fit_sp_all_0.5[i,3],','))
  diff = sp_0.3[!(sp_0.3 %in% sp_0.5)]
  diff = paste(diff, collapse = ',')
  if(length(diff) > 0) {
    diff_1 = data.frame(plot = fit_sp_all_0.3[i,2],
                        diff_sp = diff)
    diff_all = rbind(diff_1, diff_all)
  } else {
    print(fit_sp_all_0.3[i,2])
  }
    
  
}

write.csv(diff_all, 'D:/Work place for R/Appendix/S2/diff_all_0.3_0.5.csv')



