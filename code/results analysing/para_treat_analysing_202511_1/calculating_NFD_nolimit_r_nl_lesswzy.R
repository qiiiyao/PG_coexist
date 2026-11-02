# This code is taken from:

#R-code of "A structural approach for understanding multispecies coexistence" by:
#Serguei Saavedra, Rudolf P. Rohr, Jordi Bascompte, Oscar Godoy, Nathan J.B. Kraft,
#and Jonathan M. Levine. Published in: Ecological Monographs

# Important! Serguei Saavedra and Rudolf Rohr confirmed that the framework only works with intraspecific positive values meaning all species experience some sort of intraspecific competition.
# So after sorting species alpha matrices needs to be multiply by -1

rm(list=ls())
library(reshape2)
library(nlme)
library(car)
#library(SciViews)
library(tidyr)
library(dplyr)
library(stringr)
library(anisoFun)
library(ggeffects)
library(ggplot2)


setwd("D:/R Projects/Park_grass_new_clear")
source('code/results analysing/para_treat_analysing_202511_1/toolbox_coexistence.R')
source('code/results analysing/NFD_functions/numerical_NFD_upgrade_adjust.R')
#source('code/results analysing/para_treat_analysing_202511_1/toolbox_figure.R')
load("code/results analysing/Plot_code_2025_05/all_pre_ab.rdata")
phdata = read.csv('data/para_treat_fit/01data2.csv')
phdata$plot[phdata$plot == '18_2_r'] = '18_2'

colors_5d = c('#91989f', "#6E3B12","#D3B28E","#CFE2E2","#1FA79B","#17634E")
colors_3d = c('#91989f', "#D3B28E","#1FA79B")
colors_10d = c('#91989f',
               colorRampPalette(c('#FFF9B0', '#FFE066', '#FFC300', '#FF9E00', '#FF7A00', '#E85C00'))(6),
               colorRampPalette(c('#9BD4E4', '#398FB7', '#004A78'))(3))

#1.Obtaining combinations to calculate niche and fitness diff.----
#loading average values

all0_abcd_sp_withfym = readRDS("data/para_treat_fit/all0_abcd_sp_withfym.RDS")
Simulate_trt = readRDS("results/primary_results/para_treat_fit/Simulate_trt.RDS")
mean_biomass = read.csv('results/primary_results/para_treat_fit/mean_biomass.csv',
                        header = T)
alpha_modify = readRDS("results/primary_results/para_treat_fit/alpha_nolimit_r_nl/alpha_matrix_pH_N_amount_P_pHnl_unlimite_lesswzy_back.RDS")
intrinsic_modify =readRDS("results/primary_results/para_treat_fit/alpha_nolimit_r_nl/intrinsic_pH_N_amount_P_pHnl_unlimite_lesswzy_back.RDS")
intrinsic_modify$trt = paste(intrinsic_modify$pH, 
                             intrinsic_modify$N_amount,
                             intrinsic_modify$P, 
                             sep = '_')

phdata$trt = paste(phdata$pH, 
                   phdata$N_amount,
                   phdata$P, 
                   sep = '_')
phdata$treat_sub = paste(phdata$treat, 
                   phdata$subplot,
                   sep = '_')
intrinsic_modify = intrinsic_modify %>% left_join(phdata[,c('trt', 'treat_sub', 'treat',
                                                            'lime', 'dim', 'plot')]%>% distinct(), 
                                                  by = 'trt')

intrinsic_modify$trt_sp = paste(intrinsic_modify$trt, 
                                intrinsic_modify$sp, 
                                sep = '_')
mean_biomass$trt_sp = paste(mean_biomass$pH, 
                            mean_biomass$N_amount,
                            mean_biomass$P, 
                            mean_biomass$sp,
                            sep = '_')
names(alpha_modify) = unique(intrinsic_modify$trt)
colnames(intrinsic_modify)
intrinsic_modify2 = intrinsic_modify %>% left_join(mean_biomass[,c('trt_sp', 'bio_sum')],
                                                   by = 'trt_sp')

intrinsic_modify2_positive = intrinsic_modify2 %>% filter(intrinsic > 0)
nrow(intrinsic_modify2_positive)/nrow(intrinsic_modify2)
#0.8751804 species have positive intrinsic growth rates

#to obtain interaction matrices at different x values
alpha_modify_r_posi = list()
alpha_modify_r_aii_posi = list()
hh = list()

for(i in 1:(length(Simulate_trt))){
  #i = 1
  trt_vector = as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  
  exsit_sps = intrinsic_modify2_positive %>% filter(pH == trt_vector[1] &
                                                      N_amount == trt_vector[2] &
                                                      P == trt_vector[3]) %>% 
    pull(sp)
  
  alpha_modify_r_posi[[i]] = alpha_modify[[i]][which(rownames(alpha_modify[[i]]) %in% exsit_sps),
                                               which(colnames(alpha_modify[[i]]) %in% exsit_sps)]
  hh[[i]] = row.names(subset(alpha_modify_r_posi[[i]], diag(alpha_modify_r_posi[[i]])<0)) #we hold those with negative intra
  alpha_modify_r_aii_posi[[i]] = alpha_modify_r_posi[[i]][which(rownames(alpha_modify_r_posi[[i]]) %in% hh[[i]]),
                                                          which(colnames(alpha_modify_r_posi[[i]]) %in% hh[[i]])]
  
}

names(alpha_modify) = Simulate_trt
names(alpha_modify_r_posi) = Simulate_trt
names(alpha_modify_r_aii_posi) = Simulate_trt
names(hh) = Simulate_trt

#get back to the intrinsic and reduce the species list to those with negative intras
#also multiply by 100%
intrinsic_modify2_positive_l = split(intrinsic_modify2_positive, 
                                     intrinsic_modify2_positive$trt)
end_comm_paras = list()

for(i in 1:(length(intrinsic_modify2_positive_l))){
  #i = 1
  trt = names(intrinsic_modify2_positive_l[i])
  sps = colnames(alpha_modify_r_aii_posi[[trt]])
  intrinsic_modify2_positive_l[[trt]] = intrinsic_modify2_positive_l[[trt]] %>% 
    as_tibble() %>% 
    dplyr::filter(sp %in% sps)
  end_comm_paras[[i]] = list(trt = trt,
                             intrinsic = intrinsic_modify2_positive_l[[trt]],
                             alpha = alpha_modify_r_aii_posi[[trt]])
}

intrinsic_modify2_positive_2 = data.table::rbindlist(intrinsic_modify2_positive_l)
names(end_comm_paras) = Simulate_trt


#2. Compute Spaak's niche and fitness diff for entire community----
# note: this code would cost nearly half day.
log_ricker_mod = function(N, mu, A) {
  log(exp(mu - (A %*% log(N+1))))
}

nfd_all = lapply(end_comm_paras, function(x){
  
  #x = end_comm_paras[[2]]
  A  = -1 * x$alpha               
  mu = x$intrinsic$intrinsic
  sp_all = rownames(A)
  n_full = length(mu)
  
  ## -------------------------------
  ## 1. FIRST: try full community
  ## -------------------------------
  full_try = tryCatch({
    pars_up = NFD_model_upgrade(
      f = log_ricker_mod,
      n_spec = n_full,
      args = list(mu, A),
      dN_dt = 1e-6,
      equi_time = seq(100000),
      plot = FALSE
    )
    
    data.frame(
      trt = x$trt,
      sp  = sp_all,
      ND  = pars_up$ND,
      FD  = pars_up$FD,
      persist = ifelse(pars_up$ND > pars_up$FD, 1, 0),
      n_spec_used = n_full,
      full_community = TRUE
    )
    
    
  }, error = function(e) NULL)
  
  if (!is.null(full_try)){
    return(full_try)
  }
  
  ## -------------------------------
  ## 2. IF FAILED: try subsets
  ## -------------------------------
  for (k in (n_full - 1):2){
    
    combs = combn(sp_all, k, simplify = FALSE)
    
    # random extract some combinations of species
    if (length(combs) > 50){
      combs = sample(combs, 50)
    }
    
    for (sp_sel in combs){
      idx = match(sp_sel, sp_all)
      
      A_sub  = A[idx, idx, drop = FALSE]
      mu_sub = mu[idx]
      
      sub_try = tryCatch({
        pars_up = NFD_model_upgrade(
          f = log_ricker_mod,
          n_spec = length(mu_sub),
          args = list(mu_sub, A_sub),
          dN_dt = 1e-6,
          equi_time = seq(100000),
          plot = FALSE
        )
        
        data.frame(
          trt = x$trt,
          sp  = sp_sel,
          ND  = pars_up$ND,
          FD  = pars_up$FD,
          persist = ifelse(pars_up$ND > pars_up$FD, 1, 0),
          n_spec_used = k,
          full_community = FALSE
        )
        
      }, error = function(e) NULL)
      
      if (!is.null(sub_try)){
        return(sub_try)
      }
    }
  }
  
  ## -------------------------------
  ## 3. If nothing works
  ## -------------------------------
  NULL
})

nfd_all_dat = data.table::rbindlist(nfd_all)

save(nfd_all,
     file = 'results/primary_results/para_treat_fit/alpha_nolimit_r_nl/nfd_all_lesswzy.rdata')


# 3. statistical analysin: presence ~ r + Ni + Fi ----
load('results/primary_results/para_treat_fit/alpha_nolimit_r_nl/nfd_all_lesswzy.rdata')
nfd_all_dat = data.table::rbindlist(nfd_all)

intrinsic_modify2$presence = ifelse(intrinsic_modify2$bio_sum > 0, 1, 0)
plot(intrinsic_modify2$intrinsic, jitter(intrinsic_modify2$presence, factor = 1.2))

intrinsic_modify2$trt_sp = paste(intrinsic_modify2$trt, intrinsic_modify2$sp, sep = '_')
intrinsic_modify3 = intrinsic_modify2 %>% left_join(nfd_all_dat, by = join_by(trt, sp)) %>% 
  mutate(nd_fd_diff = ND-FD)

nrow(intrinsic_modify3 %>% filter(is.na(intrinsic)))
nrow(intrinsic_modify3 %>% filter(is.na(ND)))/nrow(intrinsic_modify3)
intrinsic_modify3 %>% filter(is.na(ND)) %>% pull(presence)
nrow(intrinsic_modify3 %>% filter(intrinsic < 0))
nrow(intrinsic_modify3 %>% filter(is.na(ND) & intrinsic > 0))


(nrow(intrinsic_modify3 %>% filter(nd_fd_diff < 0 & presence == 0)) + 
    nrow(intrinsic_modify3 %>% filter(intrinsic < 0 & presence == 0))) /
  nrow(intrinsic_modify3 %>% filter(presence == 0))

intrinsic_modify3$presence = ifelse(intrinsic_modify3$bio_sum > 0, 1, 0)

unique(intrinsic_modify3$sp)

plot(intrinsic_modify3$intrinsic, jitter(intrinsic_modify3$presence, factor = 1.2))
plot(intrinsic_modify3$ND, jitter(intrinsic_modify3$presence, factor = 1.2))
plot(intrinsic_modify3$FD, jitter(intrinsic_modify3$presence, factor = 1.2))
plot(intrinsic_modify3$nd_fd_diff, jitter(intrinsic_modify3$presence, factor = 1.2))

cor.test(intrinsic_modify3$intrinsic, intrinsic_modify3$ND)
# correlation: -0.7693467 

cor.test(intrinsic_modify3$intrinsic, intrinsic_modify3$FD)
# correlation: -0.9071733 

cor.test(intrinsic_modify3$intrinsic, intrinsic_modify3$nd_fd_diff)
# correlation: -0.9071733 

cor.test(intrinsic_modify3$ND, intrinsic_modify3$FD)
# correlation: 0.5537665

library(lme4)
library(sjPlot)
mod_all_ab_sp_focal_r = glmer(presence ~ intrinsic
                              #+ (1|plot)  
                              + (1|sp),
                              data = intrinsic_modify3,
                              family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_r)
plot_model(mod_all_ab_sp_focal_r, type = 'pred', terms = 'intrinsic [all]', show.data = T)

mod_all_ab_sp_focal_nd = glmer(presence ~ ND
                               #+ (1|plot)  
                               + (1|sp),
                               data = intrinsic_modify3,
                               family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_nd)
plot_model(mod_all_ab_sp_focal_nd, type = 'pred', terms = 'ND [all]', show.data = T)

mod_all_ab_sp_focal_fd = glmer(presence ~ FD
                               #+ (1|plot)  
                               + (1|sp),
                               data = intrinsic_modify3,
                               family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_fd)
plot_model(mod_all_ab_sp_focal_fd, type = 'pred', terms = 'FD [all]', show.data = T)


mod_all_ab_sp_focal_nd_fd_diff = glmer(presence ~ nd_fd_diff
                               #+ (1|plot)  
                               + (1|sp),
                               data = intrinsic_modify3,
                               family = binomial(link = 'logit'))
summary(mod_all_ab_sp_focal_nd_fd_diff)
plot_model(mod_all_ab_sp_focal_nd_fd_diff, type = 'pred', terms = 'nd_fd_diff [all]', show.data = T)



mod_all_ab_sp_focal_4 = glmer(presence ~ intrinsic + ND + FD
                              #+ (1|plot)  
                              + (1|sp),
                              data = intrinsic_modify3,
                              family = binomial(link = 'logit'))
vif(mod_all_ab_sp_focal_4)
summary(mod_all_ab_sp_focal_4)
unique(intrinsic_modify3$n_spec_used)

# predict data for r
#plot_model(mod_all_ab_sp_focal_0.2, type = 'pred', terms = 'r')
v = seq(min(intrinsic_modify3$intrinsic, na.rm = T),
        max(intrinsic_modify3$intrinsic, na.rm = T),
        by = 0.01)
pre_mod_01_r = as.data.frame(ggpredict(mod_all_ab_sp_focal_r,
                                       terms=c("intrinsic[v]"),
                                       type = 'fixed'))
colnames(pre_mod_01_r)[1] = 'intrinsic'
pre_mod_01_r$intrinsic = as.numeric(pre_mod_01_r$intrinsic)

# predict data for nd 
v = seq(min(intrinsic_modify3$ND, na.rm = T),
        max(intrinsic_modify3$ND, na.rm = T),
        by = 0.01)
pre_mod_01_nd_focal = as.data.frame(ggpredict(mod_all_ab_sp_focal_nd,
                                              terms=c("ND[v]"),
                                              type = 'fixed'))
colnames(pre_mod_01_nd_focal)[1] = 'ND'
pre_mod_01_nd_focal$ND = as.numeric(pre_mod_01_nd_focal$ND)

# predict data for fd
v = seq(min(intrinsic_modify3$FD, na.rm = T),
        max(intrinsic_modify3$FD, na.rm = T),
        by = 0.01)
pre_mod_01_fd_focal = as.data.frame(ggpredict(mod_all_ab_sp_focal_fd,
                                              terms=c("FD[v]"),
                                              type = 'fixed'))
colnames(pre_mod_01_fd_focal)[1] = 'FD'
pre_mod_01_fd_focal$FD = as.numeric(pre_mod_01_fd_focal$FD)

# predict data for nd_fd difference
v = seq(min(intrinsic_modify3$nd_fd_diff, na.rm = T),
        max(intrinsic_modify3$nd_fd_diff, na.rm = T),
        by = 0.01)
pre_mod_01_nd_fd_diff_focal = as.data.frame(ggpredict(mod_all_ab_sp_focal_nd_fd_diff,
                                              terms=c("nd_fd_diff[v]"),
                                              type = 'fixed'))
colnames(pre_mod_01_nd_fd_diff_focal)[1] = 'nd_fd_diff'
pre_mod_01_nd_fd_diff_focal$nd_fd_diff = as.numeric(pre_mod_01_nd_fd_diff_focal$nd_fd_diff)



ggthemr::ggthemr(palette = "fresh", layout = "clean")
(pre_01_r = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = intrinsic_modify3, mapping = aes(x = intrinsic,
                                                        y = presence),
                width = 0.2, height = 0.2, shape = 21, #stroke = 2, size = 3,
                alpha = 1)+
    geom_ribbon(data = pre_mod_01_r, aes(x = intrinsic,
                                         y = predicted,
                                         ymin = conf.low,
                                         ymax = conf.high),
                alpha = .5,
                fill = "#91989F") +
    geom_line(data = pre_mod_01_r, 
              linewidth = 1,
              aes(x = intrinsic,
                  y = predicted),
              color = "black")+
    geom_vline(xintercept = 0, color = 'grey', linetype = 2) +
    labs(x = 'Intrinsic growth rate (r)', y = 'Presence probability')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))


(pre_01_nd_focal = ggplot() +
    #ggtitle('all data_r+nd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = intrinsic_modify3, mapping = aes(x = ND,
                                                        y = presence),
                width = 0.2, height = 0.2, shape = 21,#stroke = 2, size = 3,
                alpha = 1)+
    geom_ribbon(data = pre_mod_01_nd_focal, aes(x = ND,
                                                y = predicted,
                                                ymin = conf.low,
                                                ymax = conf.high),
                alpha = .5,
                fill = "#91989F") +
    geom_line(data = pre_mod_01_nd_focal, 
              aes(x = ND,
                  y = predicted),
              linewidth = 1,
              color = "black")+
    #geom_vline(xintercept = 0, color = 'grey', linetype = 2) +
    labs(x = 'Niche differences (ND)', y = '  ')+
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    theme(legend.position = 'none',
          legend.title = element_blank(),
          legend.background = element_blank(),
          legend.key = element_blank()))

(pre_01_fd_focal = ggplot() +
    #ggtitle('all data_r+lgfd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = intrinsic_modify3, mapping = aes(x = FD,
                                                        y = presence),
                width = 0.2, height = 0.2, shape = 21,#stroke = 2, size = 3,
                alpha = 1)+
    geom_ribbon(data = pre_mod_01_fd_focal, aes(x = FD,
                                                y = predicted,
                                                ymin = conf.low,
                                                ymax = conf.high),
                alpha = .5,
                fill = "#91989F") +
    geom_line(data = pre_mod_01_fd_focal, 
              aes(x = FD,
                  y = predicted),
              linewidth = 1,
              linetype = 1,
              color = "black")+
    #geom_vline(xintercept = 0, color = 'grey', linetype = 2) +
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    labs(x = 'Fitness differences (FD)', y = 'Presence probability')+
    theme(legend.position = c(0.5, 0.5),
          legend.title = element_blank(),
          legend.backgroulgfd = element_blank(),
          legend.key = element_blank()))


(pre_01_nd_fd_diff_focal = ggplot() +
    #ggtitle('all data_r+lgfd+fd') +
    #geom_rug(sides = "b", size = 1) +
    geom_jitter(data = intrinsic_modify3, mapping = aes(x = nd_fd_diff,
                                                        y = presence),
                width = 0.2, height = 0.2, shape = 21,#stroke = 2, size = 3,
                alpha = 1)+
    geom_ribbon(data = pre_mod_01_nd_fd_diff_focal, aes(x = nd_fd_diff,
                                                y = predicted,
                                                ymin = conf.low,
                                                ymax = conf.high),
                alpha = .5,
                fill = "#91989F") +
    geom_line(data = pre_mod_01_nd_fd_diff_focal, 
              aes(x = nd_fd_diff,
                  y = predicted),
              linewidth = 1,
              linetype = 1,
              color = "black")+
    geom_vline(xintercept = 0, color = 'grey', linetype = 2) +
    scale_y_continuous(limits = c(0,1), breaks = seq(0,1,.5))+
    labs(x = 'ND - FD', y = '  ')+
    theme(legend.position = c(0.5, 0.5),
          legend.title = element_blank(),
          legend.backgroulgfd = element_blank(),
          legend.key = element_blank()))


library(ggpubr)
Fig.4_para_trt_nolimit_r_nl_sp = ggarrange(pre_01_r,
                                           pre_01_nd_focal,
                                           pre_01_fd_focal,
                                           pre_01_nd_fd_diff_focal,
                                           nrow = 2, ncol = 2,
                                           labels = c('a', 'b', 'c', 'd'),
                                           common.legend = TRUE, legend="bottom",
                                           hjust = 0.05, vjust = 1,
                                           font.label = list(size = 17, face = "bold",
                                                             color ="black"))


ggsave('figures/Main_plot_202604/Fig.4_para_trt_nolimit_r_nl_sp_lesswzy.svg',
       width = 25*0.8, height = 25*0.8, 
       # ensure text looks correct on the viewing system
       units = 'cm')

# 4. Infer species loss based on r, nd, rfd to infer real community composition ----
intrinsic_modify3[intrinsic_modify3$intrinsic < 0,]$persist = 0

intrinsic_modify4 = intrinsic_modify3 %>% filter(presence == 0 & treat != 'Nil') %>%
  mutate(pred_loss = ifelse(persist == presence, 0, NA)) %>% 
  mutate(pred_r_loss = ifelse(intrinsic < 0, 0, NA)) %>% 
  mutate(pred_nf_loss = ifelse(nd_fd_diff < 0, 0, NA)) 

intrinsic_modify4$treat = factor(intrinsic_modify4$treat,
                                 levels = c(
                                   'N1', 'N*1', 'P', 'FYM', 'FYM/PM',
                                   'N2P', 'PNaMg', 'PKNaMg', 'FYMN*PK',
                                   'N*1PKNaMg','N1PKNaMg', 'N2KNaMg',
                                   'N2PNaMg','N2PKNaMg', 'N*2PKNaMg', 'N3PKNaMg',
                                   'N3PKNaMgSi'
                                 ))

pred_loss_num = intrinsic_modify4 %>% group_by(treat, plot) %>% 
  summarise_at(vars(pred_loss, pred_r_loss, pred_nf_loss, presence),
               function(x)length(which(x == 0))) %>% 
  mutate(unexplained_loss = presence - pred_loss) %>% 
  relocate(unexplained_loss, .after = 'pred_nf_loss') %>% 
  pivot_longer(cols = pred_r_loss:unexplained_loss, 
               values_to = 'num_loss', 
               names_to = 'vars') %>% 
  group_by(treat, var) %>% 
  summarise_at(vars(num_loss),
               mean)

pred_loss_num$vars = factor(pred_loss_num$vars,
                            levels = c("unexplained_loss", "pred_r_loss",
                                       "pred_nf_loss"))

pred_loss_prop = intrinsic_modify4 %>% #group_by(treat, plot) %>% 
  summarise_at(vars(pred_loss, pred_r_loss, pred_nf_loss, presence),
               function(x)length(which(x == 0))) %>% 
  mutate(unexplained_loss = presence - pred_loss) %>%
  mutate(pred_loss_prop = pred_loss/presence,
         pred_r_loss_prop = pred_r_loss/presence,
         pred_nf_loss_prop = pred_nf_loss/presence,
         unexplained_loss_prop = unexplained_loss/presence,
         treat = 'All treatments')  %>% 
  pivot_longer(cols = pred_r_loss_prop:unexplained_loss_prop, 
               values_to = 'prop_loss', 
               names_to = 'vars') 

pred_loss_prop$vars = factor(pred_loss_prop$vars,
                            levels = c("unexplained_loss_prop", "pred_r_loss_prop",
                                       "pred_nf_loss_prop"))
plot_pred_loss_num = ggplot()+
  geom_col(aes(x = treat, y = num_loss, group = vars, fill = vars),
           data = pred_loss_num) + 
  #geom_hline(yintercept = 0, linetype = 2, color = 'black')+
  labs(x = " ", y = "Average number of species loss") +
  scale_fill_manual(values=colors_3d, 
                    labels = c('Unexplained loss',
                               'r driving loss',
                               'ND&FD driving loss'))+
  scale_color_manual(values=colors_3d, 
                     labels = c('Unexplained loss',
                                'r driving loss',
                                'ND&FD driving loss'))+
  guides(colour = guide_legend(title=' '),
         fill = guide_legend(title=' '))+
  theme(panel.grid.minor = element_blank(),
        legend.position = 'None',
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1))

plot_pred_loss_prop = ggplot()+
  geom_col(aes(x = treat, y = prop_loss, group = vars, fill = vars),
           data = pred_loss_prop) + 
  #geom_hline(yintercept = 0, linetype = 2, color = 'black')+
  labs(x = " ", y = "Relative pathway importance") +
  scale_fill_manual(values=colors_3d, 
                    labels = c('Unexplained loss',
                               'r driving loss',
                               'ND&FD driving loss'))+
  scale_color_manual(values=colors_3d, 
                     labels = c('Unexplained loss',
                                'r driving loss',
                                'ND&FD driving loss'))+
  guides(colour = guide_legend(title=' '),
         fill = guide_legend(title=' '))+
  theme(panel.grid.minor = element_blank(),
        legend.position = 'right'
        #,axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
        )



library(ggpubr)
Fig.5_plot_pred_loss = ggarrange(plot_pred_loss_num,
                                 plot_pred_loss_prop,
                                 nrow = 1, ncol = 2,
                                 labels = c('a', 'b'),
                                           common.legend = TRUE, legend="right",
                                           hjust = 0.05, vjust = 1,
                                           font.label = list(size = 17, face = "bold",
                                                             color ="black"))



plot_height = 0.9  # keep a compact vertical layout
gap = 0.01         # small horizontal gap between columns

Fig.5_plot_pred_loss = ggdraw() +
  # Row 4 – Fishes
  draw_plot(plot_pred_loss_num,   x = 0,                 y = 0,    
            width = 0.55, height = plot_height) +
  draw_plot(plot_pred_loss_prop,   x = 0.55,  y = 0.1,    
            width = 0.45, height = plot_height*0.91) +
  # Labels a–l
  draw_plot_label(
    label = letters[1:2],
    size = 13,
    x = c(0.01, 0.55),
    y = c(0.92, 0.92),
    color = 'black'
  )



ggsave(plot = Fig.5_plot_pred_loss,
       filename = 'figures/Main_plot_202604/Fig.5_para_trt_nolimit_r_nl_sp_lesswzy.svg',
       width = 30*0.6, height = 30*0.5, 
       # ensure text looks correct on the viewing system
       units = 'cm')

