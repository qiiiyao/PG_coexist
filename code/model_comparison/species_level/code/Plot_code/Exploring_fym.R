### Clear work place ###
rm(list = ls())
require(readr)
require(dplyr)
require(lme4)
require(lmerTest)
require(ggeffects)
require(MuMIn)
require(ggplot2)
require(sjPlot)
require(cowplot)
require(ggpubr)

setwd("D:/R projects/Park Grass/model_comparison/species_level")
load("code/merge_inter_intra/inter_all_merge_sp_clear_l.rdata")
load("code/merge_inter_intra/inter_all_merge_justclear_l.rdata")
load("code/merge_inter_intra/inter_all_recent_trans_clear_l.rdata")

source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

mod_names = c('BH', 'BH_b1', 'BH_b2', 'BH_log', 'ricker', 'ricker_log')

#### Community level #####

##### r for normal treatment #####
  i = 6 ### optimal model: ricker_log
  inter_all_merge_sp_clear = inter_all_merge_sp_clear_l[[i]]

  inter_all_merge_sp_clear_s = inter_all_merge_sp_clear %>%
    group_by(N_type, N_amount, dim, P,
             K, NaMg, pH, FYM,
             fg_i,
             plot, sp_bio_i) %>%
    summarise_at(vars('r_i'),
                 mean, na.rm = T)
  
  inter_all_merge_sp_clear_s$sqrt.r_i = sqrt(inter_all_merge_sp_clear_s$r_i)
  inter_all_merge_sp_clear_s$fg_i = factor(inter_all_merge_sp_clear_s$fg_i,
                                           levels = c('Grass',
                                                      'Forb',
                                                      'Legume'))
  
  N_amount_resd = residuals(lm(N_amount~N_type,
                               data = inter_all_merge_sp_clear_s))
  inter_all_merge_sp_clear_s$P = as.factor(inter_all_merge_sp_clear_s$P)
  
  ## modelling
  mod_r_i_single_lme_reml = lmer(r_i ~ FYM
                                 + (1|sp_bio_i),
                                 data = inter_all_merge_sp_clear_s, REML = T)
  summary(mod_r_i_single_lme_reml)
  plot_model(mod_r_i_single_lme_reml, type = 'pred', show.data = T)
  mod_r_i_multi_lme_reml = lmer(r_i ~ N_amount_resd+N_type + FYM + P + pH
                                 + (1|sp_bio_i),
                                 data = inter_all_merge_sp_clear_s, REML = T)
  summary(mod_r_i_multi_lme_reml)
  plot_model(mod_r_i_multi_lme_reml, type = 'est')
  
  lrt_test_r_single = drop1_me(mod_r_i_single_lme_reml, test = 'Chisq')
  lrt_r_Namount = lrt_test_r_single[which(rownames(lrt_test_r_single) == 'N_amount_resd'), ]
  lrt_r_Ntype = lrt_test_r_single[which(rownames(lrt_test_r_single) == 'N_type'), ]
  lrt_r_P = lrt_test_r_single[which(rownames(lrt_test_r_single) == 'P'), ]
  lrt_r_pH = lrt_test_r_single[which(rownames(lrt_test_r_single) == 'pH'), ]
  
  
  ### Fertilize * functional group
  mrg.forfg_reml = lmer(r_i ~ N_amount_resd + N_type + P + FYM + pH + fg_i+
                          N_amount_resd:fg_i+
                          N_type:fg_i + P:fg_i + pH:fg_i + FYM:fg_i
                        +(1|sp_bio_i),
                        data = inter_all_merge_sp_clear_s,
                        REML = T)
  
  summary(mrg.forfg_reml)
  lrt_r_fg = drop1_me(mrg.forfg_reml, test = 'Chisq')
  lrt_r_fg_pH = lrt_r_fg[which(rownames(lrt_r_fg) == 'pH:fg_i'), ]

  
  
##### nd fd for normal treatment #######
  
  ####### ND ####### 
  inter_all_merge_sp_clear = inter_all_merge_sp_clear %>% 
    filter(!is.na(fd) & 
             !is.na(lgfd) &
             !is.na(nd) &
             !is.infinite(fd)&
             !is.infinite(lgfd) &
             !is.infinite(nd))
  inter_all_merge_sp_clear$ffg_ij2 = as.factor(inter_all_merge_sp_clear$fg_ij2)
  inter_all_merge_sp_clear$ffg_ij1 = as.factor(inter_all_merge_sp_clear$fg_ij1)
  
  mod_nd_forfg_single_reml = lmer(nd ~ FYM +
                                   (1|sp_bio_pair),
                                 data = inter_all_merge_sp_clear, REML = T,
                                 na.action=na.fail)
  summary(mod_nd_forfg_single_reml)
  plot_model(mod_nd_forfg_single_reml, type = 'pred', show.data = T)
  
  mod_nd_forfg_multi_reml = lmer(nd ~ N_type + FYM +
                             P + pH + N_type:pH+ ffg_ij2 +
                             N_type:ffg_ij2 +
                             P:ffg_ij2 + pH:ffg_ij2 + FYM:ffg_ij2 +
                             (1|sp_bio_pair),
                           data = inter_all_merge_sp_clear, REML = T,
                           na.action=na.fail)
  
  summary(mod_nd_forfg_multi_reml)
  plot_model(mod_nd_forfg_multi_reml, type = 'pred', terms = 'FYM:ffg_ij2', show.data = T)
  
  lrt_test_nd_fg = drop1_me(mod_nd_forfg_multi_reml, test = 'Chisq')
  lrt_test_nd_fg_N = lrt_test_nd_fg[rownames(lrt_test_nd_fg) == 'N_type:ffg_ij2',]
  lrt_test_nd_fg_P = lrt_test_nd_fg[rownames(lrt_test_nd_fg) == 'P:ffg_ij2',]
  lrt_test_nd_fg_pH = lrt_test_nd_fg[rownames(lrt_test_nd_fg) == 'pH:ffg_ij2',]
  lrt_test_nd_fg_pH = lrt_test_nd_fg[rownames(lrt_test_nd_fg) == 'FYM:ffg_ij2',]
  
 ####### FD ####### 
  inter_all_merge_sp_clear$ablgfd = inter_all_merge_sp_clear$lgfd
  inter_all_merge_sp_clear[inter_all_merge_sp_clear$ablgfd < 0,]$ablgfd = inter_all_merge_sp_clear[inter_all_merge_sp_clear$ablgfd < 0,]$ablgfd * (-1)
  inter_all_merge_sp_clear_intra_fg = inter_all_merge_sp_clear %>% 
    filter(fg_ij2 %in% c('Grass-Grass',
                         'Forb-Forb',
                         'Legume-Legume'))
  
  inter_all_merge_sp_clear_intra_fg = arrange(inter_all_merge_sp_clear_intra_fg,
                                              inter_all_merge_sp_clear_intra_fg$sp_bio_pair,
                                              inter_all_merge_sp_clear_intra_fg$dim,
                                              inter_all_merge_sp_clear_intra_fg$subplot)
  
  inter_all_merge_sp_clear_intra_fg_1 = inter_all_merge_sp_clear_intra_fg %>%
    group_by(sp_bio_pair) %>%
    filter(fd[1] > 1)
  
  inter_all_merge_sp_clear_inter_fg_1 = inter_all_merge_sp_clear %>% 
    filter(fg_ij1 %in% c('Grass-Forb',
                         'Grass-Legume',
                         'Forb-Legume')) %>% 
    arrange(ablgfd)
  
  
  inter_all_merge_sp_clear_forfg = rbind(inter_all_merge_sp_clear_intra_fg_1,
                                         inter_all_merge_sp_clear_inter_fg_1)
  
  
  ##### Get the model effects
  ## FD
  mod_fd_forfg_single_reml = lmer(lgfd ~ FYM +
                                    (1|sp_bio_pair),
                                  data = inter_all_merge_sp_clear_forfg, REML = T,
                                  na.action=na.fail)
  summary(mod_fd_forfg_single_reml)
  plot_model(mod_fd_forfg_single_reml, type = 'pred', show.data = T)
  
  mod_fd_forfg_reml = lmer(lgfd ~ N_type + P + pH + ffg_ij1 + FYM +
                             N_type:pH+
                             N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1 + 
                             FYM:ffg_ij1 +(1|sp_bio_pair),
                           data = inter_all_merge_sp_clear_forfg, REML = T)
  summary(mod_fd_forfg_reml)
  lrt_test_fd_fg = drop1_me(mod_fd_forfg_reml, test = 'Chisq')
  lrt_test_fd_fg_N = lrt_test_fd_fg[rownames(lrt_test_fd_fg) == 'N_type:ffg_ij1',]
  lrt_test_fd_fg_P = lrt_test_fd_fg[rownames(lrt_test_fd_fg) == 'P:ffg_ij1',]
  lrt_test_fd_fg_pH = lrt_test_fd_fg[rownames(lrt_test_fd_fg) == 'pH:ffg_ij1',]
  