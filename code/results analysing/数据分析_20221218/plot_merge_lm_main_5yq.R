##### plot main effects #####
rm(list = ls())
library(dplyr)
library(ggpubr)
library(sjPlot)
library(sjmisc)
library(ggplot2)
library(ggeffects)
library(stringr)

source('D:/Work place for R/data preparation/data preparation for abcd_sp.R')
source('D:/Work place for R/data preparation/data.preparation for longu_sp.R')

#### load data
setwd("D:/Work place for R/results analysing prior/数据分析_20221218")

inter_all_merge = read.csv('inter_all_merge_sp_clear_compare.csv', header = T)
inter_all_merge$fg_ij1 = str_replace(inter_all_merge$fg_ij1,"_","-")
inter_all_merge$fg_ji1 = str_replace(inter_all_merge$fg_ji1,"_","-")
inter_all_merge$fg_ij2 = str_replace(inter_all_merge$fg_ij2,"_","-")

#### add the species abundance information
inter_all_merge$m_ra_i = NA
inter_all_merge$m_ra_j = NA
inter_all_merge$e_ra_i = NA
inter_all_merge$e_ra_j = NA
str(inter_all_merge)

# recent
for (i in c(1:45, 50:83)) {
  ra_mean = ra_abcd_meany[[i]]
  ra_end = ra_abcd_endy[[i]]
  for (j in 1:(ncol(ra_mean)-1)) {
    plot = unique(ra_mean$plot)
    sp = colnames(ra_mean)[2:ncol(ra_mean)][j]
    ra_m = as.numeric(unlist(ra_mean[1,j+1]))
    ra_e = as.numeric(unlist(ra_end[1,j+2]))
    dis_i = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]
    dis_j = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]
    
    if (nrow(dis_i) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$m_ra_i = ra_m
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$e_ra_i = ra_e
    }
    if (nrow(dis_j) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$e_ra_j = ra_e
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$m_ra_j = ra_m
    }
    
  }
}

#### longu
for (i in c(1:18)) {
  ra_mean = ra_longu_meany[[i]]
  ra_end = ra_longu_endy[[12]]
  for (j in 1:(ncol(ra_mean)-1)) {
    plot = unique(ra_mean$fakeplot_u)
    sp = colnames(ra_mean)[2:ncol(ra_mean)][j]
    ra_m = as.numeric(unlist(ra_mean[1,j+1]))
    ra_e = as.numeric(unlist(ra_end[1,j+2]))
    dis_i = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]
    dis_j = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]
    
    if (nrow(dis_i) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$m_ra_i = ra_m
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$e_ra_i = ra_e
    }
    if (nrow(dis_j) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$e_ra_j = ra_e
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$m_ra_j = ra_m
    }
    
  }
}


#### longl
for (i in c(1:17)) {
  ra_mean = ra_longl_meany[[i]]
  ra_end = ra_longl_endy[[i]]
  for (j in 1:(ncol(ra_mean)-1)) {
    plot = unique(ra_mean$fakeplot_l)
    sp = colnames(ra_mean)[2:ncol(ra_mean)][j]
    ra_m = as.numeric(unlist(ra_mean[1,j+1]))
    ra_e = as.numeric(unlist(ra_end[1,j+2]))
    dis_i = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]
    dis_j = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]
    
    if (nrow(dis_i) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$m_ra_i = ra_m
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$e_ra_i = ra_e
    }
    if (nrow(dis_j) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$e_ra_j = ra_e
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$m_ra_j = ra_m
    }
    
  }
}

# add the species abundance information
inter_all_merge$m_ab_i = NA
inter_all_merge$m_ab_j = NA
inter_all_merge$e_ab_i = NA
inter_all_merge$e_ab_j = NA
str(inter_all_merge)

# recent
for (i in c(1:45, 50:83)) {
  ab_mean = ab_abcd_meany[[i]]
  ab_end = ab_abcd_endy[[i]]
  for (j in 1:(ncol(ab_mean)-1)) {
    plot = unique(ab_mean$plot)
    sp = colnames(ab_mean)[2:ncol(ab_mean)][j]
    ab_m = as.numeric(unlist(ab_mean[1,j+1]))
    ab_e = as.numeric(unlist(ab_end[1,j+2]))
    dis_i = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]
    dis_j = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]
    
    if (nrow(dis_i) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$m_ab_i = ab_m
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$e_ab_i = ab_e
    }
    if (nrow(dis_j) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$e_ab_j = ab_e
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$m_ab_j = ab_m
    }
    
  }
}

#longu
for (i in c(1:18)) {
  ab_mean = ab_longu_meany[[i]]
  ab_end = ab_longu_endy[[12]]
  for (j in 1:(ncol(ab_mean)-1)) {
    plot = unique(ab_mean$fakeplot_u)
    sp = colnames(ab_mean)[2:ncol(ab_mean)][j]
    ab_m = as.numeric(unlist(ab_mean[1,j+1]))
    ab_e = as.numeric(unlist(ab_end[1,j+2]))
    dis_i = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]
    dis_j = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]
    
    if (nrow(dis_i) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$m_ab_i = ab_m
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$e_ab_i = ab_e
    }
    if (nrow(dis_j) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$e_ab_j = ab_e
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$m_ab_j = ab_m
    }
    
  }
}

#longl
for (i in c(1:17)) {
  ab_mean = ab_longl_meany[[i]]
  ab_end = ab_longl_endy[[i]]
  for (j in 1:(ncol(ab_mean)-1)) {
    plot = unique(ab_mean$fakeplot_l)
    sp = colnames(ab_mean)[2:ncol(ab_mean)][j]
    ab_m = as.numeric(unlist(ab_mean[1,j+1]))
    ab_e = as.numeric(unlist(ab_end[1,j+2]))
    dis_i = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]
    dis_j = inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]
    
    if (nrow(dis_i) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$m_ab_i = ab_m
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_i == sp,]$e_ab_i = ab_e
    }
    if (nrow(dis_j) == 0) {print('sp is deleted')} else {
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$e_ab_j = ab_e
      inter_all_merge[inter_all_merge$plot == plot & inter_all_merge$sp_bio_j == sp,]$m_ab_j = ab_m
    }
    
  }
}


## Data transformation
# t/ha transform to g/m2
inter_all_merge$yield_cut1_trans = (inter_all_merge$yield_cut1)*100
inter_all_merge = inter_all_merge %>% relocate(yield_cut1_trans, .after = yield_cut1)

inter_all_merge = subset(inter_all_merge, transient %in% c(NA, 0))
inter_all_merge$N_type = factor(inter_all_merge$N_type)
inter_all_merge$P = as.factor(inter_all_merge$P)
inter_all_merge$K = as.factor(inter_all_merge$K)
inter_all_merge$NaMg = as.factor(inter_all_merge$NaMg)
inter_all_merge$ffg_ij1 = factor(inter_all_merge$fg_ij1,
                                 levels=c("Grass-Grass", "Grass-Forb", "Grass-Legume", "Forb-Grass", "Forb-Forb", "Forb-Legume", "Legume-Grass", "Legume-Forb", "Legume-Legume"))
inter_all_merge = inter_all_merge %>% relocate(ffg_ij1, .after = fg_ij1)

inter_all_merge$ffg_ji1 = factor(inter_all_merge$fg_ji1,
                                 levels=c("Grass-Grass", "Grass-Forb", "Grass-Legume", "Forb-Grass", "Forb-Forb", "Forb-Legume", "Legume-Grass", "Legume-Forb", "Legume-Legume"))
inter_all_merge = inter_all_merge %>% relocate(ffg_ji1, .after = fg_ji1)

inter_all_merge$ffg_ij2 = factor(inter_all_merge$fg_ij2,
                                 levels=c("Grass-Grass", "Grass-Forb", "Grass-Legume", "Forb-Forb", "Forb-Legume", "Legume-Legume"))
inter_all_merge = inter_all_merge %>% relocate(ffg_ij2, .after = fg_ij2)

inter_all_merge$log.aii = log10(inter_all_merge$aii)
inter_all_merge$log.aij = log10(inter_all_merge$aij)

#inter_all_merge$log.aiiajj = log10(inter_all_merge$aiiajj)
#inter_all_merge$log.aijaji = log10(inter_all_merge$aijaji)
#inter_all_merge$log.ajj_aii = log10(inter_all_merge$ajj_aii)
#inter_all_merge$log.aji_aij = log10(inter_all_merge$aji_aij)

#inter_all_merge = subset(inter_all_merge, data=="recent")
#inter_all_merge = subset(inter_all_merge, data=="longul")

nrow(inter_all_merge)
str(inter_all_merge)

### r_ij
inter_all_merge_s_i = inter_all_merge[!duplicated(inter_all_merge[c("sp_bio_i", "plot", "data")]),]
inter_all_merge_s_j = inter_all_merge[!duplicated(inter_all_merge[c("sp_bio_j", "plot", "data")]),]
inter_all_merge_s = rbind(inter_all_merge_s_i, inter_all_merge_s_j)
inter_all_merge_s$aii = c(inter_all_merge_s_i$aii, inter_all_merge_s_j$ajj)
inter_all_merge_s$log.aii = log10(inter_all_merge_s$aii)
inter_all_merge_s$r_i_j = c(inter_all_merge_s_i$r_i, inter_all_merge_s_j$r_j)
inter_all_merge_s$fg_i_j = c(inter_all_merge_s_i$fg_i, inter_all_merge_s_j$fg_j)
inter_all_merge_s$fg_i_j = factor(inter_all_merge_s$fg_i_j, levels = c("Grass", "Forb", "Legume"))
inter_all_merge_s$fam_i_j = c(inter_all_merge_s_i$fam_i, inter_all_merge_s_j$fam_j)
inter_all_merge_s$sp_bio_i_j = c(inter_all_merge_s_i$sp_bio_i, inter_all_merge_s_j$sp_bio_j)
inter_all_merge_s$m_ra_i_j = c(inter_all_merge_s_i$m_ra_i, inter_all_merge_s_j$m_ra_j)
inter_all_merge_s$e_ra_i_j = c(inter_all_merge_s_i$e_ra_i, inter_all_merge_s_j$e_ra_j)
inter_all_merge_s = inter_all_merge_s[!duplicated(inter_all_merge_s[c("sp_bio_i_j", "plot", "data")]),]
inter_all_merge_s$N_type = as.factor(inter_all_merge_s$N_type)
inter_all_merge_s$P = as.factor(inter_all_merge_s$P)
inter_all_merge_s$K = as.factor(inter_all_merge_s$K)
inter_all_merge_s$NaMg = as.factor(inter_all_merge_s$NaMg)
inter_all_merge_s$sqrt.r_i_j = sqrt(inter_all_merge_s$r_i_j)

nrow(inter_all_merge_s)
str(inter_all_merge_s)

## Species level
# r
sp = unique(inter_all_merge_s$sp_bio_i_j)
mod_r_sp_all = list()
plot_r_sp_all = list()
for (i in 1:length(sp)) {
  #i = 20
  pairs(inter_all_merge_s %>% filter(sp_bio_i_j == sp[i]) %>% select(c('r_i_j', 'N_type', 'm_ra_i_j', 'pH')))
  data_r_sp = inter_all_merge_s %>% filter(sp_bio_i_j == sp[i])
  if (nrow(data_r_sp) > 12 & length(unique(data_r_sp$N_type)) > 1){
  mod_sp_r = lm(sqrt.r_i_j ~ N_type + m_ra_i_j + pH, data = data_r_sp)}
  sp_1 = unique(data_r_sp$sp_bio_i_j)
  #op = par(mfrow = c(2,2))
  #plot(mod_sp_r)
  #summary(mod_sp_r)
  #mod_sp_r1 = step(mod_sp_r, direction = 'backward')
  #op = par(mfrow = c(2,2))
  #plot(mod_sp_r1)
  #summary(mod_sp_r1)
  cofs = data.frame(summary(mod_sp_r)$coefficients)
  p_ra = cofs['m_ra_i_j',]$Pr...t..
  if (!is.na(p_ra) &  p_ra < 0.05){
  mod_r_sp_all[[i]] = mod_sp_r
  plot_r_sp = plot_model(mod_sp_r, type="pred", terms=c("m_ra_i_j"),
                        jitter = 5, colors="red", dot.size=10, title="") +
    labs(x = 'mean abundance', y = expression(sqrt(r))) + 
    scale_color_manual(labels=c(0, 1), values = c(2, 4))+
    ggtitle(sp_1)
    #ylim(4, 8) +
    #xlab(expression(paste("N amount (kg", " ", ha^-1, year^-1, ")"))) +
    theme(plot.title = element_text(hjust = 0.5,
                                    vjust=0.5, size=80, face='bold'), 
          panel.background = element_rect(fill = 'white', color = 'black'),
          legend.key = element_rect(fill = "white"),
          panel.border = element_blank(),panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
          text = element_text(size = 80),
          axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
          axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
          axis.ticks.length.y = unit(0.3,'cm'),
          axis.ticks.length.x = unit(0.3,'cm'),
          legend.title = element_blank(),
          axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
          axis.text.y = element_text(angle = 0, vjust = 0.5),
          axis.title.x = element_text(margin=margin(t=20)))
  plot_r_sp_all[[i]] = plot_r_sp
  }
}

summary(mod_r_sp_all[[1]])
plot_r_sp_all[[28]]

mod_r_sp_all = mod_r_sp_all[!sapply(mod_r_sp_all,is.null)]
plot_r_sp_all = plot_r_sp_all[!sapply(plot_r_sp_all,is.null)]
plot_r_sp_all[[10]]
summary(mod_r_sp_all[[8]])

# r
sp = unique(inter_all_merge_s$sp_bio_i)
plot_r_sp_all_1 = list()
for (i in 1:length(sp)) {
  #i = 20
  data_r_sp = inter_all_merge %>% filter(sp_bio_i == sp[i])
  if (nrow(data_r_sp) > 12 & length(unique(data_r_sp$N_type)) > 1){
    mod_sp_r = lm(m_ra_i ~ r_i + nd + fd, data = data_r_sp)}
  sp_1 = unique(data_r_sp$sp_bio_i)
  #op = par(mfrow = c(2,2))
  #plot(mod_sp_r)
  #summary(mod_sp_r)
  #mod_sp_r1 = step(mod_sp_r, direction = 'backward')
  #op = par(mfrow = c(2,2))
  #plot(mod_sp_r1)
  #summary(mod_sp_r1)
  cofs = data.frame(summary(mod_sp_r)$coefficients)
  p_ra = cofs['r_i',]$Pr...t..
  if (!is.na(p_ra) &  p_ra < 0.05){
    mod_r_sp_all[[i]] = mod_sp_r
    plot_r_sp_1 = plot_model(mod_sp_r, type="pred", terms=c("r_i"),
                           jitter = 5, colors="red", dot.size=10, title="") +
      labs(x = 'r', y = 'mean abundance') + 
      scale_color_manual(labels=c(0, 1), values = c(2, 4))+
      ggtitle(sp_1)
    #ylim(4, 8) +
    #xlab(expression(paste("N amount (kg", " ", ha^-1, year^-1, ")"))) +
    theme(plot.title = element_text(hjust = 0.5,
                                    vjust=0.5, size=80, face='bold'), 
          panel.background = element_rect(fill = 'white', color = 'black'),
          legend.key = element_rect(fill = "white"),
          panel.border = element_blank(),panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
          text = element_text(size = 80),
          axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
          axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
          axis.ticks.length.y = unit(0.3,'cm'),
          axis.ticks.length.x = unit(0.3,'cm'),
          legend.title = element_blank(),
          axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
          axis.text.y = element_text(angle = 0, vjust = 0.5),
          axis.title.x = element_text(margin=margin(t=20)))
    plot_r_sp_all_1[[i]] = plot_r_sp_1
  }
}

plot_r_sp_all_1 = plot_r_sp_all_1[!sapply(plot_r_sp_all_1,is.null)]
plot_r_sp_all_1[[2]]

## r_abs biomass
plot_r_sp_all_2 = list()
plot_r_sp_all_3 = list()
plot_r_sp_all_4 = list()
plot_r_sp_all_5 = list()
for (i in 1:length(sp)) {
  #i = 20
  data_r_sp = inter_all_merge %>% filter(sp_bio_i == sp[i])
  sp_2 = unique(data_r_sp$sp_bio_i)
  plot_r_sp_all_3[[i]] = ggplot(data = data_r_sp, aes(x = r_i, y = m_ab_i)) +
    geom_point(size = 5)+
    labs(x = 'r', y = 'mean abundance') + 
    ggtitle(sp_2)
  
  plot_r_sp_all_4[[i]] = ggplot(data = data_r_sp, aes(x = fd, y = m_ab_i)) +
    geom_point(size = 5)+
    labs(x = 'fd', y = 'mean abundance') + 
    ggtitle(sp_2)
  
  plot_r_sp_all_5[[i]] = ggplot(data = data_r_sp, aes(x = nd, y = m_ab_i)) +
    geom_point(size = 5)+
    labs(x = 'nd', y = 'mean abundance') + 
    ggtitle(sp_2)
  
  if (nrow(data_r_sp) > 12 & length(unique(data_r_sp$N_type)) > 1 & length(unique(data_r_sp$P)) > 1){
    mod_sp_r = lm(m_ab_i ~ r_i + nd + fd + N_type + P + pH, data = data_r_sp)}
  sp_2 = unique(data_r_sp$sp_bio_i)
  #op = par(mfrow = c(2,2))
  #plot(mod_sp_r)
  #summary(mod_sp_r)
  #mod_sp_r1 = step(mod_sp_r, direction = 'backward')
  #op = par(mfrow = c(2,2))
  #plot(mod_sp_r1)
  #summary(mod_sp_r1)
  cofs = data.frame(summary(mod_sp_r)$coefficients)
  p_ra = cofs['r_i',]$Pr...t..
  if (!is.na(p_ra) &  p_ra < 0.05){
    mod_r_sp_all[[i]] = mod_sp_r
    plot_r_sp_2 = plot_model(mod_sp_r, type="pred", terms=c("r_i"),
                             jitter = 5, colors="red", dot.size=10, title="") +
      labs(x = 'r', y = 'mean abundance') + 
      scale_color_manual(labels=c(0, 1), values = c(2, 4))+
      ggtitle(sp_2)
    #ylim(4, 8) +
    #xlab(expression(paste("N amount (kg", " ", ha^-1, year^-1, ")"))) +
    theme(plot.title = element_text(hjust = 0.5,
                                    vjust=0.5, size=80, face='bold'), 
          panel.background = element_rect(fill = 'white', color = 'black'),
          legend.key = element_rect(fill = "white"),
          panel.border = element_blank(),panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
          text = element_text(size = 80),
          axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
          axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
          axis.ticks.length.y = unit(0.3,'cm'),
          axis.ticks.length.x = unit(0.3,'cm'),
          legend.title = element_blank(),
          axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
          axis.text.y = element_text(angle = 0, vjust = 0.5),
          axis.title.x = element_text(margin=margin(t=20)))
    plot_r_sp_all_2[[i]] = plot_r_sp_2
  }
}

plot_r_sp_all_2 = plot_r_sp_all_2[!sapply(plot_r_sp_all_2,is.null)]
plot_r_sp_all_2[[1]]
plot_r_sp_all_3[[1]]
plot_r_sp_all_4[[1]]
plot_r_sp_all_5[[1]]

mod_sp_r = lm(m_ab_i ~ r_i + nd + fd + N_type + P + pH, data = data_r_sp)
plot(inter_all_merge$r_i, inter_all_merge$nd)
plot(inter_all_merge$r_i, inter_all_merge$fd)
cor.test(inter_all_merge$r_i, inter_all_merge$nd)
cor.test(inter_all_merge$r_i, inter_all_merge$fd)
library(lme4)
mod_sp_6 = lmer(m_ab_i ~ r_i + nd + fd + (1|sp_bio_i), data = inter_all_merge)
summary(mod_sp_6)
drop1(mod_sp_6, test = 'Chisq')


## RA all factors original 
plot_sp_ra_r = list()
plot_sp_ra_nd = list()
plot_sp_ra_fd = list()
plot_sp_ra_n = list()
plot_sp_ra_p = list()
plot_sp_ra_ph = list()
plot_sp_r_n = list()
plot_sp_r_p = list()
plot_sp_r_ph = list()
plot_sp_nd_n = list()
plot_sp_nd_p = list()
plot_sp_nd_ph = list()
plot_sp_fd_n = list()
plot_sp_fd_p = list()
plot_sp_fd_ph = list()

for (i in 1:length(sp)) {
  #i = 20
  data_r_sp = inter_all_merge %>% filter(sp_bio_i == sp[i])
  sp_2 = unique(data_r_sp$sp_bio_i)
  plot_sp_ra_r[[i]] = ggplot(data = data_r_sp, aes(x = r_i, y = m_ra_i)) +
    geom_point(size = 5)+
    labs(x = 'r', y = 'mean abundance') + 
    ggtitle(sp_2)
  
  plot_sp_ra_nd[[i]] = ggplot(data = data_r_sp, aes(x = nd, y = m_ra_i)) +
    geom_point(size = 5)+
    labs(x = 'nd', y = 'mean abundance') + 
    ggtitle(sp_2)
  
  plot_sp_ra_fd[[i]] = ggplot(data = data_r_sp, aes(x = fd, y = m_ra_i)) +
    geom_point(size = 5)+
    labs(x = 'fd', y = 'mean abundance') + 
    ggtitle(sp_2)
  
  plot_sp_ra_n[[i]] = ggplot(data = data_r_sp, aes(x = N_type, y = m_ra_i)) +
    geom_point(size = 5)+
    labs(x = 'N_type', y = 'mean abundance') + 
    ggtitle(sp_2)
  
  plot_sp_ra_p[[i]] = ggplot(data = data_r_sp, aes(x = P, y = m_ra_i)) +
    geom_point(size = 5)+
    labs(x = 'P', y = 'mean abundance') + 
    ggtitle(sp_2)
  
  plot_sp_ra_ph[[i]] = ggplot(data = data_r_sp, aes(x = pH, y = m_ra_i)) +
    geom_point(size = 5)+
    labs(x = 'pH', y = 'mean abundance') + 
    ggtitle(sp_2)
  
  plot_sp_r_n[[i]] = ggplot(data = data_r_sp, aes(x = N_type, y = r_i)) +
    geom_point(size = 5)+
    labs(x = 'N_type', y = 'r') + 
    ggtitle(sp_2)
  
  plot_sp_r_p[[i]] = ggplot(data = data_r_sp, aes(x = P, y = r_i)) +
    geom_point(size = 5)+
    labs(x = 'P', y = 'r') + 
    ggtitle(sp_2)
  
  plot_sp_r_ph[[i]] = ggplot(data = data_r_sp, aes(x = pH, y = r_i)) +
    geom_point(size = 5)+
    labs(x = 'pH', y = 'r') + 
    ggtitle(sp_2)
  
  plot_sp_nd_n[[i]] = ggplot(data = data_r_sp, aes(x = N_type, y = nd)) +
    geom_point(size = 5)+
    labs(x = 'N_type', y = 'nd') + 
    ggtitle(sp_2)
  
  plot_sp_nd_p[[i]] = ggplot(data = data_r_sp, aes(x = P, y = nd)) +
    geom_point(size = 5)+
    labs(x = 'P', y = 'nd') + 
    ggtitle(sp_2)
  
  plot_sp_nd_ph[[i]] = ggplot(data = data_r_sp, aes(x = pH, y = nd)) +
    geom_point(size = 5)+
    labs(x = 'pH', y = 'nd') + 
    ggtitle(sp_2)
  
  plot_sp_fd_n[[i]] = ggplot(data = data_r_sp, aes(x = N_type, y = fd)) +
    geom_point(size = 5)+
    labs(x = 'N_type', y = 'fd') + 
    ggtitle(sp_2)
  
  plot_sp_fd_p[[i]] = ggplot(data = data_r_sp, aes(x = P, y = fd)) +
    geom_point(size = 5)+
    labs(x = 'P', y = 'fd') + 
    ggtitle(sp_2)
  
  plot_sp_fd_ph[[i]] = ggplot(data = data_r_sp, aes(x = pH, y = fd)) +
    geom_point(size = 5)+
    labs(x = 'pH', y = 'fd') + 
    ggtitle(sp_2)
  
}

plot_sp_ra_r[[1]]
plot_sp_ra_nd[[1]]
plot_sp_ra_fd[[1]]
plot_sp_ra_n[[25]]
plot_sp_ra_p[[1]]
plot_sp_ra_ph[[1]]
plot_sp_r_n[[35]]
plot_sp_r_p[[35]]
plot_sp_r_ph[[35]]
plot_sp_nd_n[[35]]
plot_sp_nd_p[[1]]
plot_sp_nd_ph[[35]]
plot_sp_fd_n[[35]]
plot_sp_fd_p[[1]]
plot_sp_fd_ph[[35]]

## Ab biomass all factors original 
plot_sp_ab_r = list()
plot_sp_ab_nd = list()
plot_sp_ab_fd = list()
plot_sp_ab_n = list()
plot_sp_ab_p = list()
plot_sp_ab_ph = list()

for (i in 1:length(sp)) {
  #i = 20
  data_r_sp = inter_all_merge %>% filter(sp_bio_i == sp[i])
  sp_2 = unique(data_r_sp$sp_bio_i)
  plot_sp_ab_r[[i]] = ggplot(data = data_r_sp, aes(x = r_i, y = m_ab_i)) +
    geom_point(size = 5)+
    labs(x = 'r', y = 'biomass') + 
    ggtitle(sp_2)
  
  plot_sp_ab_nd[[i]] = ggplot(data = data_r_sp, aes(x = nd, y = m_ab_i)) +
    geom_point(size = 5)+
    labs(x = 'nd', y = 'biomass') + 
    ggtitle(sp_2)
  
  plot_sp_ab_fd[[i]] = ggplot(data = data_r_sp, aes(x = fd, y = m_ab_i)) +
    geom_point(size = 5)+
    labs(x = 'fd', y = 'biomass') + 
    ggtitle(sp_2)
  
  plot_sp_ab_n[[i]] = ggplot(data = data_r_sp, aes(x = N_type, y = m_ab_i)) +
    geom_point(size = 5)+
    labs(x = 'N_type', y = 'biomass') + 
    ggtitle(sp_2)
  
  plot_sp_ab_p[[i]] = ggplot(data = data_r_sp, aes(x = P, y = m_ab_i)) +
    geom_point(size = 5)+
    labs(x = 'P', y = 'biomass') + 
    ggtitle(sp_2)
  
  plot_sp_ab_ph[[i]] = ggplot(data = data_r_sp, aes(x = pH, y = m_ab_i)) +
    geom_point(size = 5)+
    labs(x = 'pH', y = 'biomass') + 
    ggtitle(sp_2)
  
}

plot_sp_ab_r[[1]]
plot_sp_ab_nd[[1]]
plot_sp_ab_fd[[1]]
plot_sp_ab_n[[1]]
plot_sp_ab_p[[1]]
plot_sp_ab_ph[[1]]

### model r 
mod_sp_r = lm(m_ra_i ~ r_i + nd + fd + N_type + P + pH, data = data_r_sp)
plot(inter_all_merge$r_i, inter_all_merge$nd)
plot(inter_all_merge$r_i, inter_all_merge$fd)
cor.test(inter_all_merge$r_i, inter_all_merge$nd)
cor.test(inter_all_merge$r_i, inter_all_merge$fd)
library(lme4)
mod_sp_6 = lmer(m_ra_i ~ r_i + nd + fd + (1|sp_bio_i), data = inter_all_merge)
summary(mod_sp_6)
drop1(mod_sp_6, test = 'Chisq')

# ND
# data preparation
sp_pair = unique(inter_all_merge$sp_bio_pair)
inter_all_merge$m_ra_i_d_j = inter_all_merge$m_ra_i/inter_all_merge$m_ra_j
inter_all_merge$e_ra_i_d_j = inter_all_merge$e_ra_i/inter_all_merge$e_ra_j

mod_nd_sp_all = list()
plot_nd_sp_all = list()

mod_fd_sp_all = list()
plot_fd_sp_all = list()

plot_mod_sp_1_all = list()
pairs(inter_all_merge %>% select(c('nd', 'N_type', 'm_ra_i_d_j', 'pH')))
pairs(inter_all_merge %>% select(c('fd', 'N_type', 'm_ra_i_d_j', 'pH')))
pairs(inter_all_merge %>% select(c('fd', 'N_type', 'm_ra_i_d_j', 'pH')))

mod_sp_nd_all = lm(nd ~ N_type + m_ra_i_d_j + pH, data = inter_all_merge)
summary(mod_sp_nd_all)

mod_sp_fd_all = lm(fd ~ N_type + m_ra_i_d_j + pH, data = inter_all_merge)
summary(mod_sp_fd_all)

for (i in 1:length(sp_pair)) {
  #i = 2
  #pairs(inter_all_merge %>% filter(sp_bio_pair == sp_pair[i]) %>% select(c('nd', 'N_type', 'm_ra_i_d_j', 'pH')))
  data_pair_sp = inter_all_merge %>% filter(sp_bio_pair == sp_pair[i])
  if (nrow(data_pair_sp) > 12 & length(unique(data_pair_sp$N_type)) > 1){
    mod_sp_nd = lm(nd ~ N_type + m_ra_i_d_j + pH, data = data_pair_sp)
    mod_sp_fd = lm(fd ~ N_type + m_ra_i_d_j + pH, data = data_pair_sp)
    mod_sp_1 = lm(m_ra_i ~ r_i + nd + fd, data = data_pair_sp)
  }
  sp_pair_1 = unique(data_pair_sp$sp_bio_pair)
  #op = par(mfrow = c(2,2))
  #plot(mod_sp_nd)
  #summary(mod_sp_nd)
  #mod_sp_r1 = step(mod_sp_r, direction = 'backward')
  #op = par(mfrow = c(2,2))
  #plot(mod_sp_fd)
  #summary(mod_sp_fd)
  cofs_nd = data.frame(summary(mod_sp_nd)$coefficients)
  p_ra_nd = cofs['m_ra_i_j',]$Pr...t..
  
  if (!is.na(p_ra_nd) & p_ra_nd < 0.05){
    mod_nd_sp_all[[i]] = mod_sp_nd
    plot_nd_sp = plot_model(mod_sp_nd, type="pred", terms=c("m_ra_i_d_j"),
                         jitter = 5, colors="red", dot.size=10, title="") +
    labs(x = 'mean abundance', y = 'nd') + 
    scale_color_manual(labels=c(0, 1), values = c(2, 4))+
    ggtitle(sp_pair_1)+
    #ylim(4, 8) +
    #xlab(expression(paste("N amount (kg", " ", ha^-1, year^-1, ")"))) +
    theme(plot.title = element_text(hjust = 0.5,
                                    vjust=0.5, size=80, face='bold'), 
          panel.background = element_rect(fill = 'white', color = 'black'),
          legend.key = element_rect(fill = "white"),
          panel.border = element_blank(),panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
          text = element_text(size = 80),
          axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
          axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
          axis.ticks.length.y = unit(0.3,'cm'),
          axis.ticks.length.x = unit(0.3,'cm'),
          legend.title = element_blank(),
          axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
          axis.text.y = element_text(angle = 0, vjust = 0.5),
          axis.title.x = element_text(margin=margin(t=20)))
    plot_nd_sp_all[[i]] = plot_nd_sp
  }
  
  cofs_fd = data.frame(summary(mod_sp_fd)$coefficients)
  p_ra_fd = cofs['m_ra_i_j',]$Pr...t..
  if (!is.na(p_ra_fd) & p_ra_fd < 0.05){

    mod_fd_sp_all[[i]] = mod_sp_fd
    plot_fd_sp = plot_model(mod_sp_fd, type="pred", terms=c("m_ra_i_d_j"),
                            jitter = 5, colors="red", dot.size=10, title="") +
      labs(x = 'RA i / RA j', y = 'fd') + 
      scale_color_manual(labels=c(0, 1), values = c(2, 4))+
      ggtitle(sp_pair_1)+
      #ylim(4, 8) +
      #xlab(expression(paste("N amount (kg", " ", ha^-1, year^-1, ")"))) +
      theme(plot.title = element_text(hjust = 0.5,
                                      vjust=0.5, size=80, face='bold'), 
            panel.background = element_rect(fill = 'white', color = 'black'),
            legend.key = element_rect(fill = "white"),
            panel.border = element_blank(),panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
            text = element_text(size = 80),
            axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
            axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
            axis.ticks.length.y = unit(0.3,'cm'),
            axis.ticks.length.x = unit(0.3,'cm'),
            legend.title = element_blank(),
            axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
            axis.text.y = element_text(angle = 0, vjust = 0.5),
            axis.title.x = element_text(margin=margin(t=20)))
    plot_fd_sp_all[[i]] = plot_fd_sp}
    
    cofs_1 = data.frame(summary(mod_sp_1)$coefficients)
    p_r_1 = cofs_1['r_i',]$Pr...t..
    if (!is.na(p_r_1) & p_r_1 < 0.05){
      
      #mod_sp_1_all[[i]] = mod_sp_1
      plot_mod_sp_1 = plot_model(mod_sp_1, type="pred", terms=c("r_i"),
                              jitter = 5, colors="red", dot.size=10, title="") +
        labs(x = 'r_i', y = 'mean abundance') + 
        scale_color_manual(labels=c(0, 1), values = c(2, 4))+
        ggtitle(sp_pair_1)
      plot_mod_sp_1_all[[i]] = plot_mod_sp_1
  }
  
}
mod_nd_sp_all = mod_nd_sp_all[!sapply(mod_nd_sp_all,is.null)]
mod_fd_sp_all = mod_fd_sp_all[!sapply(mod_fd_sp_all,is.null)]
plot_fd_sp_all = plot_fd_sp_all[!sapply(plot_fd_sp_all,is.null)]
plot_nd_sp_all = plot_nd_sp_all[!sapply(plot_nd_sp_all,is.null)]
plot_mod_sp_1_all = plot_mod_sp_1_all[!sapply(plot_mod_sp_1_all, is.null)]

summary(mod_nd_sp_all[[1]])
plot_nd_sp_all[[28]]
summary(mod_fd_sp_all[[1]])
plot_fd_sp_all[[1]]
plot_mod_sp_1_all[[120]]
save.image(file = "sp_level_analysis.Rdata")


##### Create a predict data frame ####
sp_name = unique(inter_all_merge_s$sp_bio_i)
all_pre = abcd_background
name_re = colnames(abcd_background)
colnames(abcd_background)[5] = 'sr_all'
name_re[5] = 'sr_all'
longu_background_1 = longu_background %>% select(name_re)
longl_background_1 = longl_background %>% select(name_re)
all_pre = rbind(abcd_background, longu_background_1, longl_background_1)
all_pre = all_pre %>% filter(!(plot %in% c('nila', 'nilb', 'nilc', 'nild', 'PKNaMga', 'PKNaMgb', 'PKNaMgc', 'PKNaMgd')))
sp_o = as.data.frame(cbind(all_pre$plot, matrix(nrow = 118, ncol = 40)))
colnames(sp_o) = c('plot','N_amount', 'N_type', 'P', sp_name)
plot = unique(inter_all_merge$plot)

for (i in 1:length(plot)) {
  #i = 77
  plot_c = plot[i]
  back = inter_all_merge_s %>% filter(plot == plot_c)
  N_type = unique(back$N_type)
  N_amount = unique(back$N_amount)
  P = unique(back$P)
  sp_o[sp_o$plot == plot[i], ]$N_type = N_type
  sp_o[sp_o$plot == plot[i], ]$N_amount = N_amount
  sp_o[sp_o$plot == plot[i], ]$P = P
}

sp_oc = sp_o %>% select(colnames(sp_o)[-1])
all_pre_ra_m = cbind(all_pre, sp_oc)
all_pre_ra_e = cbind(all_pre, sp_oc)
all_pre_ab = cbind(all_pre, sp_oc)
all_pre_r = cbind(all_pre, sp_oc)
all_pre_ND = cbind(all_pre, sp_oc)
all_pre_FD = cbind(all_pre, sp_oc)
all_pre_persis = cbind(all_pre, sp_oc)

## Recent
for (i in c(1:45,50:83)) {
  #i = 1
  trans = ra_abcd_meany[[i]]
  trans0 = ra0_abcd_meany[[i]]
  trans_end = ra_abcd_endy[[i]]
  trans0_end = ra0_abcd_endy[[i]]
  plot = trans$plot
  sp_c = colnames(trans)[2:ncol(trans)]
  sp_c0 = colnames(trans0)[2:ncol(trans0)]
  
  for (j in 1:length(sp_c0)) {
    sp0 = sp_c0[j]
    ra_m0 = trans0[1,sp0]
    ra_e0 = trans0_end[1,sp0]
    if (sp0 %in% colnames(all_pre_ra_m) & sp0 %in% sp_c){
    all_pre_ra_m[all_pre_ra_m$plot == plot, sp0] = ra_m0
    all_pre_ra_e[all_pre_ra_e$plot == plot, sp0] = ra_e0
    } else if(sp0 %in% colnames(all_pre_ra_m)) {
      all_pre_ra_m[all_pre_ra_m$plot == plot, sp0] = '*' ## species exist but merged into rare 
      all_pre_ra_e[all_pre_ra_e$plot == plot, sp0] = '*' ## species exist but merged into rare 
    }
  }
}

## Longu
for (i in c(1:18)) {
  #i = 1
  trans = ra_longu_meany[[i]]
  trans0 = ra0_longu_meany[[i]]
  trans_end = ra_longu_endy[[i]]
  trans0_end = ra0_longu_endy[[i]]
  plot = trans$fakeplot_u
  sp_c = colnames(trans)[2:ncol(trans)]
  sp_c0 = colnames(trans0)[2:ncol(trans0)]
  for (j in 1:length(sp_c0)) {
    sp0 = sp_c0[j]
    ra_m0 = trans0[1,sp0]
    ra_e0 = trans0_end[1,sp0]
    if (sp0 %in% colnames(all_pre_ra_m) & sp0 %in% sp_c){
      all_pre_ra_m[all_pre_ra_m$plot == plot, sp0] = ra_m0
      all_pre_ra_e[all_pre_ra_e$plot == plot, sp0] = ra_e0
    } else if(sp0 %in% colnames(all_pre_ra_m)) {
      all_pre_ra_m[all_pre_ra_m$plot == plot, sp0] = '*' ## species exist but merged into rare 
      all_pre_ra_e[all_pre_ra_e$plot == plot, sp0] = '*' ## species exist but merged into rare 
    }
  }
}

## Longl
for (i in c(1:17)) {
  #i = 1
  trans = ra_longl_meany[[i]]
  trans0 = ra0_longl_meany[[i]]
  trans_end = ra_longl_endy[[i]]
  trans0_end = ra0_longl_endy[[i]]
  plot = trans$fakeplot_l
  sp_c = colnames(trans)[2:ncol(trans)]
  sp_c0 = colnames(trans0)[2:ncol(trans0)]
  for (j in 1:length(sp_c0)) {
    sp0 = sp_c0[j]
    ra_m0 = trans0[1,sp0]
    ra_e0 = trans0_end[1,sp0]
    if (sp0 %in% colnames(all_pre_ra_m) & sp0 %in% sp_c){
      all_pre_ra_m[all_pre_ra_m$plot == plot, sp0] = ra_m0
      all_pre_ra_e[all_pre_ra_e$plot == plot, sp0] = ra_e0
    } else if(sp0 %in% colnames(all_pre_ra_m)) {
      all_pre_ra_m[all_pre_ra_m$plot == plot, sp0] = '*' ## species exist but merged into rare 
      all_pre_ra_e[all_pre_ra_e$plot == plot, sp0] = '*' ## species exist but merged into rare 
    }
  }
}


## r predict
r_pH_N = list()
r_p = list()

for (i in 1:length(sp)) {
  #i = 6
  data_r_sp = inter_all_merge_s %>% filter(sp_bio_i_j == sp[i])
  
  if (length(unique(data_r_sp$N_amount)) > 1 & length(unique(data_r_sp$P)) > 1) {
    mod_1 = lm(sqrt.r_i_j ~ N_amount + pH + P,
                       data = data_r_sp)
  } 
  # summary(mod_1)
  # op = par(mfrow = c(2,2))
  # plot(mod_1)
  cofs = data.frame(summary(mod_1)$coefficients)
  p_n = cofs['N_amount',]$Pr...t..
  p_ph = cofs['pH',]$Pr...t..
  if (p_n < 0.05 & p_ph < 0.05) {
     r_pH_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                       title = (paste("",sp[i], sep="")))+
       scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
       theme( text = element_text(size = 60))
  }
  p_p = cofs['P1',]$Pr...t..
  if (p_p < 0.05) {
    r_p[[i]] = plot_model(mod_1, type="pred", terms=c("P[0, 1]"),show.data = TRUE,
                             title = (paste("",sp[i], sep="")))+
      scale_x_continuous(limits =c(0,1))+
      theme( text = element_text(size = 60))
  }
  
}
r_pH_N = r_pH_N[!sapply(r_pH_N,is.null)]
r_p = r_p[!sapply(r_p,is.null)]
r_pH_N[[1]]
r_p[[1]]

r_pH_N = list()
r_p = list()
for (i in 1:length(sp)) {
  #i = 5
  data_r_sp = inter_all_merge_s %>% filter(sp_bio_i_j == sp[i])

  if (length(unique(data_r_sp$N_amount)) > 1 & length(unique(data_r_sp$P)) > 1 & length(unique(data_r_sp$K)) > 1 ) {
    mod_1 = lm(r_i_j ~ N_amount + pH + P + K,
               data = data_r_sp)
    #summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    if (p_n < 0.05 & p_ph < 0.05) {
      r_pH_N[[i]] = plot_model(mod_1, type = "pred", terms = c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                               title = (paste("",sp[i], sep = "")))+
        scale_x_continuous(limits = c(0,150),breaks = c(0,48,96,148))+
        theme( text = element_text(size = 60))
    }
    p_p = cofs['P1',]$Pr...t..
    if (p_p < 0.05) {
      r_p[[i]] = plot_model(mod_1, type="pred", terms=c("P[0, 1]"),show.data = TRUE,
                            title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,1))+
        theme( text = element_text(size = 60))
    }
  } else if (length(unique(data_r_sp$N_amount)) > 1 & length(unique(data_r_sp$P)) > 1) {
    mod_1 = lm(r_i_j ~ N_amount + pH + P,
               data = data_r_sp)
    #summary(mod_1)
    #op = par(mfrow = c(2,2))
    #plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    if (p_n < 0.05 & p_ph < 0.05) {
      r_pH_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                               title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    }
    p_p = cofs['P1',]$Pr...t..
    if (p_p < 0.05) {
      r_p[[i]] = plot_model(mod_1, type="pred", terms=c("P[0, 1]"),show.data = TRUE,
                            title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,1))+
        theme( text = element_text(size = 60))
    }
  } else {print('data is not enough!')}
  
}

r_pH_N = r_pH_N[!sapply(r_pH_N,is.null)]
r_p = r_p[!sapply(r_p,is.null)]
r_pH_N
r_p[[1]]

## ND pred
sp_pair = unique(inter_all_merge$sp_bio_pair)

nd_pH_N = list()
nd_pH = list()
nd_N = list()
nd_none = list()
nd_s_pH = list()
nd_none_pH = list()
nd_p = list()

for (i in 1:length(sp_pair)) {
  #i = 5
  data_nd_sp = inter_all_merge %>% filter(sp_bio_pair == sp_pair[i])
  
  if (length(unique(data_nd_sp$N_amount)) > 1 
      & length(unique(data_nd_sp$P)) > 1 
      & length(unique(data_nd_sp$K)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH + P + K,
               data = data_nd_sp)
    #summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05 & p_ph < 0.05) {
      nd_pH_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05) {
      nd_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                             title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_ph < 0.05) {
      nd_pH[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                              title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      nd_none[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    }
    p_p = cofs['P1',]$Pr...t..
    if (!is.na(p_p) & p_p < 0.05) {
      nd_p[[i]] = plot_model(mod_1, type="pred", terms=c("P[0, 1]"),show.data = TRUE,
                            title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,1))+
        theme(text = element_text(size = 60))
    }
  } else if (length(unique(data_nd_sp$N_amount)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH,
               data = data_nd_sp)
    #summary(mod_1)
    #op = par(mfrow = c(2,2))
    #plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05 & p_ph < 0.05) {
      nd_pH_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                               title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05) {
      nd_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                             title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_ph < 0.05) {
      nd_pH[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                              title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      nd_none[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    }
  } else if (length(unique(data_nd_sp$pH)) > 1){
    mod_1 = lm(nd ~ pH,
               data = data_nd_sp)
    #summary(mod_1)
    #op = par(mfrow = c(2,2))
    #plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_ph) & p_ph < 0.05) {
      nd_s_pH[[i]] = plot_model(mod_1, type="pred", terms=c("pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits = c(3,7))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_ph)) {
      nd_none_pH[[i]] = plot_model(mod_1, type="pred", terms=c("pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits = c(3,7))+
        theme( text = element_text(size = 60))
    }
    
  } else {print('data is not enough!')}
  
}

nd_pH_N = nd_pH_N[!sapply(nd_pH_N,is.null)]
nd_p = nd_p[!sapply(nd_p,is.null)]
nd_pH = nd_pH[!sapply(nd_pH,is.null)]
nd_N = nd_N[!sapply(nd_N,is.null)]
nd_none = nd_none[!sapply(nd_none,is.null)]
nd_s_pH = nd_s_pH[!sapply(nd_s_pH,is.null)]
nd_none_pH = nd_none_pH[!sapply(nd_none_pH,is.null)]

nd_pH_N
nd_p
nd_pH[[1]]
nd_N
nd_s_pH
nd_none_pH

## FD pred
sp_pair = unique(inter_all_merge$sp_bio_pair)

fd_pH_N = list()
fd_pH = list()
fd_N = list()
fd_none = list()
fd_s_pH = list()
fd_none_pH = list()
fd_p = list()

for (i in 1:length(sp_pair)) {
  #i = 5
  data_fd_sp = inter_all_merge %>% filter(sp_bio_pair == sp_pair[i])
  
  if (length(unique(data_fd_sp$N_amount)) > 1 
      & length(unique(data_fd_sp$P)) > 1 
      & length(unique(data_fd_sp$K)) > 1) {
    mod_1 = lm(fd ~ N_amount + pH + P + K,
               data = data_fd_sp)
    #summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05 & p_ph < 0.05) {
      fd_pH_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05) {
      fd_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                             title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_ph < 0.05) {
      fd_pH[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                              title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      fd_none[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    }
    p_p = cofs['P1',]$Pr...t..
    if (!is.na(p_p) & p_p < 0.05) {
      fd_p[[i]] = plot_model(mod_1, type="pred", terms=c("P[0, 1]"),show.data = TRUE,
                             title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,1))+
        theme(text = element_text(size = 60))
    }
  } else if (length(unique(data_fd_sp$N_amount)) > 1) {
    mod_1 = lm(fd ~ N_amount + pH,
               data = data_fd_sp)
    #summary(mod_1)
    #op = par(mfrow = c(2,2))
    #plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05 & p_ph < 0.05) {
      fd_pH_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05) {
      fd_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                             title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_ph < 0.05) {
      fd_pH[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                              title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      fd_none[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    }
  } else if (length(unique(data_fd_sp$pH)) > 1){
    mod_1 = lm(fd ~ pH,
               data = data_fd_sp)
    #summary(mod_1)
    #op = par(mfrow = c(2,2))
    #plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_ph) & p_ph < 0.05) {
      fd_s_pH[[i]] = plot_model(mod_1, type="pred", terms=c("pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits = c(3,7))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_ph)) {
      fd_none_pH[[i]] = plot_model(mod_1, type="pred", terms=c("pH[3.6,5,6,7]"),show.data = TRUE,
                                   title = (paste("",sp_pair[i], sep="")))+
        scale_x_continuous(limits = c(3,7))+
        theme( text = element_text(size = 60))
    }
    
  } else {print('data is not enough!')}
  
}

fd_pH_N = fd_pH_N[!sapply(fd_pH_N,is.null)]
fd_p = fd_p[!sapply(fd_p,is.null)]
fd_pH = fd_pH[!sapply(fd_pH,is.null)]
fd_N = fd_N[!sapply(fd_N,is.null)]
fd_none = fd_none[!sapply(fd_none,is.null)]
fd_s_pH = fd_s_pH[!sapply(fd_s_pH,is.null)]
fd_none_pH = fd_none_pH[!sapply(fd_none_pH,is.null)]

fd_pH_N
fd_p
fd_pH[[1]]
fd_N
fd_none
fd_s_pH
fd_none_pH

## ND pred single species
sp = unique(inter_all_merge$sp_bio_i)

nd_pH_N = list()
nd_pH = list()
nd_N = list()
nd_none = list()
nd_s_pH = list()
nd_none_pH = list()
nd_p = list()

for (i in 1:length(sp)) {
  i = 5
  data_nd_sp_1 = inter_all_merge %>% filter(sp_bio_i == sp[i])
  data_nd_sp = data_nd_sp_1 %>% group_by(plot, N_amount, pH, P, K) %>% summarise_at(vars(nd), c(mean, sd), na.rm = T)
  colnames(data_nd_sp)[6:7] = c('nd', 'nd_se')
  
  if (length(unique(data_nd_sp$N_amount)) > 1 
      & length(unique(data_nd_sp$P)) > 1 
      & length(unique(data_nd_sp$K)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH + P + K,
               data = data_nd_sp_1)
    # summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05 & p_ph < 0.05) {
      nd_pH_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05) {
      nd_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                             title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_ph < 0.05) {
      nd_pH[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                              title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      nd_none[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    }
    p_p = cofs['P1',]$Pr...t..
    if (!is.na(p_p) & p_p < 0.05) {
      nd_p[[i]] = plot_model(mod_1, type="pred", terms=c("P[0, 1]"),show.data = TRUE,
                             title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,1))+
        theme(text = element_text(size = 60))
    }
  } else if (length(unique(data_nd_sp_1$N_amount)) > 1) {
    mod_1 = lm(nd ~ N_amount + pH,
               data = data_nd_sp_1)
    #summary(mod_1)
    #op = par(mfrow = c(2,2))
    #plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05 & p_ph < 0.05) {
      nd_pH_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05) {
      nd_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                             title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_ph < 0.05) {
      nd_pH[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                              title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      nd_none[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    }
  } else if (length(unique(data_nd_sp$pH)) > 1){
    mod_1 = lm(nd ~ pH,
               data = data_nd_sp_1)
    #summary(mod_1)
    #op = par(mfrow = c(2,2))
    #plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_ph) & p_ph < 0.05) {
      nd_s_pH[[i]] = plot_model(mod_1, type="pred", terms=c("pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits = c(3,7))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_ph)) {
      nd_none_pH[[i]] = plot_model(mod_1, type="pred", terms=c("pH[3.6,5,6,7]"),show.data = TRUE,
                                   title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits = c(3,7))+
        theme( text = element_text(size = 60))
    }
    
  } else {print('data is not enough!')}
  
}

nd_pH_N = nd_pH_N[!sapply(nd_pH_N,is.null)]
nd_p = nd_p[!sapply(nd_p,is.null)]
nd_pH = nd_pH[!sapply(nd_pH,is.null)]
nd_N = nd_N[!sapply(nd_N,is.null)]
nd_none = nd_none[!sapply(nd_none,is.null)]
nd_s_pH = nd_s_pH[!sapply(nd_s_pH,is.null)]
nd_none_pH = nd_none_pH[!sapply(nd_none_pH,is.null)]

nd_pH_N
nd_p
nd_pH
nd_N
nd_s_pH
nd_none_pH

## FD pred single species

sp = unique(inter_all_merge$sp_bio_i)

fd_pH_N = list()
fd_pH = list()
fd_N = list()
fd_none = list()
fd_s_pH = list()
fd_none_pH = list()
fd_p = list()

for (i in 1:length(sp)) {
  #i = 2
  data_fd_sp = inter_all_merge %>% filter(sp_bio_i == sp[i])
  #data_fd_sp = data_fd_sp_1 %>% group_by(plot, N_amount, pH, P, K) %>% summarise_at(vars(lgfd), c(mean, sd), na.rm = T)
  #colnames(data_fd_sp)[6:7] = c('lgfd', 'lgfd_se')
  
  if (length(unique(data_fd_sp$N_amount)) > 1 
      & length(unique(data_fd_sp$P)) > 1 
      & length(unique(data_fd_sp$K)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH + P + K,
               data = data_fd_sp)
    #summary(mod_1)
    # op = par(mfrow = c(2,2))
    # plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05 & p_ph < 0.05) {
      fd_pH_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05) {
      fd_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                             title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_ph < 0.05) {
      fd_pH[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                              title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      fd_none[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    }
    p_p = cofs['P1',]$Pr...t..
    if (!is.na(p_p) & p_p < 0.05) {
      fd_p[[i]] = plot_model(mod_1, type="pred", terms=c("P[0, 1]"),show.data = TRUE,
                             title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,1))+
        theme(text = element_text(size = 60))
    }
  } else if (length(unique(data_fd_sp$N_amount)) > 1) {
    mod_1 = lm(lgfd ~ N_amount + pH,
               data = data_fd_sp)
    #summary(mod_1)
    #op = par(mfrow = c(2,2))
    #plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_n = cofs['N_amount',]$Pr...t..
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05 & p_ph < 0.05) {
      fd_pH_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_n < 0.05) {
      fd_N[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                             title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph) & p_ph < 0.05) {
      fd_pH[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                              title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    } else if (!is.na(p_n) & !is.na(p_ph)) {
      fd_none[[i]] = plot_model(mod_1, type="pred", terms=c("N_amount[0, 48, 96, 148]", "pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits =c(0,150),breaks=c(0,48,96,148))+
        theme(text = element_text(size = 60))
    }
  } else if (length(unique(data_fd_sp$pH)) > 1){
    mod_1 = lm(lgfd ~ pH,
               data = data_fd_sp)
    #summary(mod_1)
    #op = par(mfrow = c(2,2))
    #plot(mod_1)
    cofs = data.frame(summary(mod_1)$coefficients)
    p_ph = cofs['pH',]$Pr...t..
    if (!is.na(p_ph) & p_ph < 0.05) {
      fd_s_pH[[i]] = plot_model(mod_1, type="pred", terms=c("pH[3.6,5,6,7]"),show.data = TRUE,
                                title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits = c(3,7))+
        theme( text = element_text(size = 60))
    } else if (!is.na(p_ph)) {
      fd_none_pH[[i]] = plot_model(mod_1, type="pred", terms=c("pH[3.6,5,6,7]"),show.data = TRUE,
                                   title = (paste("",sp[i], sep="")))+
        scale_x_continuous(limits = c(3,7))+
        theme( text = element_text(size = 60))
    }
    
  } else {print('data is not enough!')}
  
}

fd_pH_N = fd_pH_N[!sapply(fd_pH_N,is.null)]
fd_p = fd_p[!sapply(fd_p,is.null)]
fd_pH = fd_pH[!sapply(fd_pH,is.null)]
fd_N = fd_N[!sapply(fd_N,is.null)]
fd_none = fd_none[!sapply(fd_none,is.null)]
fd_s_pH = fd_s_pH[!sapply(fd_s_pH,is.null)]
fd_none_pH = fd_none_pH[!sapply(fd_none_pH,is.null)]

fd_pH_N
fd_p
fd_pH[[2]]
fd_N
fd_none
fd_s_pH
fd_none_pH

## Community level
mod_r_i_j_all = lm(r_i_j ~ N_type + P + K + NaMg + pH + fg_i_j,
                   data = inter_all_merge_s)

par(mfrow = c(2,2))
plot(mod_r_i_j_all)
summary(mod_r_i_j_all)
summary(mod_r_i_j_all_1)
drop1(mod_r_i_j_all, test="Chi")

r.N_type = plot_model(mod_r_i_j_all, type="pred", terms=c("N_type"),
                      jitter = 5, colors="red", dot.size=10, title="") +
  labs(x = 'N type', y = expression(sqrt(r))) +
  scale_x_continuous(breaks = c(1, 2, 3),
                     labels = c(expression("0"[""]^""),
                                expression("NH"["4"]^"+"),
                                expression("NO"["3"]^"-"))) +
  scale_color_manual(labels=c(0, 1), values = c(2, 4))+
  #ylim(4, 8) +
  #xlab(expression(paste("N amount (kg", " ", ha^-1, year^-1, ")"))) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))

r.P = plot_model(mod_r_i_j_all, type="pred", terms=c("P"),
                 jitter = 0, title="", dot.size=10, show.data = F) +
  labs(x = 'P', y = expression(sqrt(r))) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))


r.pH = plot_model(mod_r_i_j_all, type="pred", terms=c("pH"), title="",
                  jitter=0, dot.size=10, show.data = T) +
  scale_x_reverse() +
  labs(x = 'Soil pH', y = '')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))

mrg.final = lm(sqrt.r_i_j ~ N_type + P + K + NaMg + pH + fg_i_j +
                 N_type:P + N_type:K + N_type:NaMg + P:K + N_type:pH + P:pH + K:pH + NaMg:pH+
                 N_type:fg_i_j + P:fg_i_j + K:fg_i_j + NaMg:fg_i_j + pH:fg_i_j,
               data = inter_all_merge_s)

mrg.final_1 = lm(sqrt.r_i_j ~ N_type + P + K + NaMg + pH + fg_i_j +
                 N_type:P + N_type:pH + P:pH + NaMg:pH+
                 N_type:fg_i_j + P:fg_i_j + pH:fg_i_j,
               data = inter_all_merge_s)
summary(mrg.final_1)
AIC(mrg.final, mrg.final_1)
str(inter_all_merge_s)
summary(mrg.final)
mrg.final_1 = step(mrg.final, direction = 'backward')
summary(mrg.final_1)
mrg.final_2 = update(mrg.final_1, .~.-N_type:NaMg)
mrg.final_3 = step(mrg.final_2, direction = 'backward')
summary(mrg.final_3)
drop1(mod_r_i_j_all, test="Chi")

r.N_type.P = plot_model(mrg.final_3, type="pred", terms=c("N_type", "P"),
                        title="", show.legend=T, legend.title="P",
                        jitter=0, dot.size=10, show.data = F) +
  labs(x = 'N type', y = expression(sqrt(r))) +
  scale_x_continuous(breaks = c(1, 2, 3),
                     labels = c(expression("0"[""]^""),
                                expression("NH"["4"]^"+"), expression("NO"["3"]^"-"))) +
  scale_color_manual(labels=c(0, 1), values = c(2, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))
r.N_type.P

r.P.K = plot_model(mrg.final_3, type="pred",
                   terms=c("P", "K"),
                   title="", jitter=0, dot.size=10, show.data = F)  +
  labs(x = 'P', y = '') +
  scale_color_manual(labels=c(0, 1), values = c(2, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))


r.pH.N_type = plot_model(mrg.final_3, type="pred", terms=c("pH", "N_type"),
                         title="", show.legend=T, legend.title="N type",
                         jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Soil pH', y = '') +
  scale_x_reverse() +
  scale_color_manual(labels=c(expression("0"[""]^""), expression("NH"["4"]^"+"), expression("NO"["3"]^"-")), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.text.align = 0,
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0),
        axis.title.x = element_text(margin=margin(t=20)))

inter_all_merge_s$N = 1
inter_all_merge_s[inter_all_merge_s$N_type == 0,]$N = 0
inter_all_merge_s$N = as.factor(inter_all_merge_s$N)
str(inter_all_merge_s)

mrg.forfg = lm(sqrt.r_i_j ~ N + P + K + NaMg + pH + fg_i_j +
                 N:P + N:K + N:NaMg + P:K + N:pH + P:pH + K:pH + NaMg:pH+
                 N:fg_i_j,
               data = inter_all_merge_s)

drop1_me(mrg.forfg,
         scope = c('N:P', 'N:K', 'N:NaMg',
                   'P:K', 'N:pH', 'P:pH', 'K:pH',
                   'NaMg:pH','N:fg_i_j'),
         test = 'Chi')
par(mfrow = c(2,2))
plot(mrg.forfg)

r.fg.N = plot_model(mrg.forfg, type="pred", terms=c("fg_i_j", "N"), title="",
                    show.legend=T, legend.title="N", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = expression(sqrt(r))) +
  scale_color_manual(labels=c(0, 1), values = c(2, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size = 80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

r.fg.P = plot_model(mrg.final, type="pred",
                    terms=c("fg_i_j", "P"),
                    title="", show.legend=T,
                    legend.title="P", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = expression(sqrt(r))) +
  scale_color_manual(labels=c(0, 1), values = c(2, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))

r.fg.pH = plot_model(mrg.final, type="pred", terms=c("pH", "fg_i_j"),
                     title="", show.legend=T, legend.title="FG", jitter=0,
                     dot.size=10, show.data = F) +
  labs(x = 'Soil pH', y = '') +
  scale_x_reverse() +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0),
        axis.title.x = element_text(margin=margin(t=20)))

Fig.1 = ggarrange(r.N_type, r.P, r.pH,
                  r.N_type.P, r.P.K, r.pH.N_type,
                  r.fg.N, r.fg.P, r.fg.pH,
                  nrow = 3, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                 'd)', 'e)', 'f)',
                                                 'g)', 'h)', 'i)'
                  ),
                  font.label = list(size = 70, face = "plain", color ="black"))

Fig.1_for_thesis = ggarrange(r.N_type, r.P, r.pH,
                             r.N_type.P, r.P.K, r.pH.N_type,
                             r.fg.N, r.fg.P, r.fg.pH,
                             nrow = 3, ncol = 3, labels = c('A)', 'B)', 'C)',
                                                            'D)', 'E)', 'F)',
                                                            'G)', 'H)', 'I)'
                             ),
                             font.label = list(size = 50, face = "bold", color ="black"))

Fig.1_for_gradu = ggarrange(r.N_type, 
                            r.fg.N, r.fg.pH,
                            nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'),
                            font.label = list(size = 50, face = "bold", color ="black"))

Fig.1_for_gradu_2 = ggarrange(r.P, r.fg.P, r.fg.transient1,
                              nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'),
                              font.label = list(size = 50, face = "bold", color ="black"))

ggsave('figures/Fig.1_newestest.svg',
       plot = Fig.1, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.1_for_thesis.svg',
       plot = Fig.1_for_thesis, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.1_for_gradu.svg',
       plot = Fig.1_for_gradu, 
       width = 160, height = 60, dpi = 300, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.1_for_gradu2.svg',
       plot = Fig.1_for_gradu_2, 
       width = 160, height = 60, dpi = 300, units = 'cm',
       limitsize = F)

### nd & fd

## nd
inter_all_merge$N_type = factor(inter_all_merge$N_type, 
                                levels = c('0', 'NH4', 'NO3'))
inter_all_merge$P = as.factor(inter_all_merge$P)
inter_all_merge$K = as.factor(inter_all_merge$K)
inter_all_merge$NaMg = as.factor(inter_all_merge$NaMg)

mod_nd_all = lm(nd ~  N_type +P + K + NaMg + pH + fg_ij2,
                data = inter_all_merge)
#par(mfrow = c(2,2))
#plot(mod_nd_all)
#drop1_me(mod_nd_all, test = 'Chi')

nd.N_type = plot_model(mod_nd_all, type="pred", terms=c("N_type"),
                       title="", show.legend=T,
                       jitter=0, dot.size=10, show.data = F) +
  labs(x = 'N type', y = "ND")+
  scale_x_continuous(breaks = c(1, 2, 3),
                     labels = c(expression("0"[""]^""),
                                expression("NH"["4"]^"+"),
                                expression("NO"["3"]^"-")))+  
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.text.align = 0,
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

nd.pH = plot_model(mod_nd_all, type="pred", terms=c("pH"),
                   title="", show.legend=T,
                   jitter=0, dot.size=10, show.data = T) +
  labs(x = 'Soil pH', y = "ND")+
  scale_x_reverse() +  
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.text.align = 0,
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


mod_nd_all = lm(10^nd ~  N_type +P + K + NaMg + pH + ffg_ij2 +
                  N_type:P + N_type:K + N_type:NaMg + P:K + N_type:pH + P:pH + K:pH + NaMg:pH+
                  N_type:ffg_ij2 + P:ffg_ij2 + K:ffg_ij2 + NaMg:ffg_ij2 + pH:ffg_ij2,
                data = inter_all_merge)

#par(mfrow = c(2,2))
#plot(mod_nd_all)
#drop1(mod_nd_all, test="Chi")
#drop1_me(mod_nd_all_2, test="Chi") 

nd.fg.N_type = plot_model(mod_nd_all, type="pred", terms=c("ffg_ij2", "N_type"),
                          title="", show.legend=T, legend.title="N type",
                          jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = expression("10"^"ND")) +
  scale_color_manual(labels=c(expression("0"[""]^""), expression("NH"["4"]^"+"),
                              expression("NO"["3"]^"-")), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.text.align = 0,
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

nd.fg.pH = plot_model(mod_nd_all, type="pred", terms=c("ffg_ij2", "pH"),
                      title="", show.legend=T, legend.title="Soil pH",
                      jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = expression("10"^"ND")) +
  scale_color_manual(labels=c(5.25, 5.96, 6.66), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

## aiiajj & aijaji

inter_all_merge_ss_i <- inter_all_merge[!duplicated(inter_all_merge[c("sp_bio_i", "plot")]),]
inter_all_merge_ss_j <- inter_all_merge[!duplicated(inter_all_merge[c("sp_bio_j", "plot")]),]
inter_all_merge_ss1 <- rbind(inter_all_merge_ss_i, inter_all_merge_ss_j)
inter_all_merge_ss1$intra_inter <- c(inter_all_merge_ss_i$aii, inter_all_merge_ss_j$ajj)
inter_all_merge_ss1$sp_bio_ij <- c(inter_all_merge_ss_i$sp_bio_i, inter_all_merge_ss_j$sp_bio_j)
inter_all_merge_ss1 <- inter_all_merge_ss1[!duplicated(inter_all_merge_ss1[c("sp_bio_ij", "plot")]),]
inter_all_merge_ss1$log.intra_inter <- log10(inter_all_merge_ss1$intra_inter)
inter_all_merge_ss1$Type <- "aii"

inter_all_merge_ss2 <- rbind(inter_all_merge, inter_all_merge)
inter_all_merge_ss2$intra_inter <- c(inter_all_merge$aij, inter_all_merge$aji)
inter_all_merge_ss2$sp_bio_ij <- c(inter_all_merge$sp_bio_i, inter_all_merge$sp_bio_j)
inter_all_merge_ss2$log.intra_inter <- log10(inter_all_merge_ss2$intra_inter)
inter_all_merge_ss2$Type <- "aij"

inter_all_merge_ss <- rbind(inter_all_merge_ss1, inter_all_merge_ss2)

#ggplot(inter_all_merge_ss, aes(x=as.factor(fertilizer), y=log(intra_inter), fill=Type)) + geom_boxplot()


#plot(log(intra_inter) ~ fertilizer, data=inter_all_merge_ss)
#boxplot(log(intra_inter) ~ N_type, data=inter_all_merge_ss)
#plot(log(intra_inter) ~ pH, data=inter_all_merge_ss)
#boxplot(log(intra_inter) ~ fg_ij2, data=inter_all_merge_ss)

mod_intra_inter_all = lm(log(intra_inter) ~ fertilizer + pH,
                         data = inter_all_merge_ss)
#par(mfrow = c(2,2))
#plot(mod_intra_inter_all)
#summary(mod_intra_inter_all)
#drop1(mod_intra_inter_all, test="Chi")
#plot_model(mod_intra_inter_all, type="pred", terms=c("fertilizer"))

intra_inter = ggplot(inter_all_merge_ss, aes(x=as.factor(fertilizer), y=log(intra_inter), fill=Type)) +
  geom_boxplot() +
  labs(x = 'Nutrient addition', y = '') +
  scale_x_discrete(breaks=c("0","1"), labels=c("CK", "Fertilised")) +
  ylab(expression(paste(log[10], "(Competition)"))) +
  scale_fill_manual(labels=c(expression("a"["ii"]), expression("a"["ij"])), values = c(2, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.text=element_text(size=70),
        legend.text.align = 0,
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        plot.margin = margin(1, 1, 1, 1, "cm"),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)))


# fd
str(inter_all_merge)
mod_lgfd_all = lm(lgfd ~ N_type + P + K + NaMg + pH + ffg_ij1 +
                    N_type:P + N_type:K + N_type:NaMg + P:K + N_type:pH + P:pH + K:pH + NaMg:pH+
                    N_type:ffg_ij1 + P:ffg_ij1 + K:ffg_ij1 + NaMg:ffg_ij1 + pH:ffg_ij1,
                  data = inter_all_merge)

#par(mfrow = c(2,2))
#plot(mod_lgfd_all)
#summary(mod_lgfd_all)
#drop1_me(mod_lgfd_all, test="Chi")

fd.fg.N_type = plot_model(mod_lgfd_all, type="pred", terms=c("ffg_ij1", "N_type"),
                          title="", show.legend=T, legend.title="N type",
                          jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(CD)"))) +
  ylim(c(-0.10, 0.15)) +
  scale_color_manual(labels=c(expression("0"[""]^""), expression("NH"["4"]^"+"), expression("NO"["3"]^"-")), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))

fd.fg.pH = plot_model(mod_lgfd_all, type="pred", terms=c("ffg_ij1", "pH"),
                      title="", show.legend=T, legend.title="Soil pH",
                      jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(CD)"))) +
  scale_color_manual(labels=c(5.25, 5.96, 6.66), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5, hjust = 0),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(r=20)))


## aii
inter_all_merge_s_i <- inter_all_merge[!duplicated(inter_all_merge[c("sp_bio_i", "plot", "data")]),]
inter_all_merge_s_j <- inter_all_merge[!duplicated(inter_all_merge[c("sp_bio_j", "plot", "data")]),]
inter_all_merge_s <- rbind(inter_all_merge_s_i, inter_all_merge_s_j)
inter_all_merge_s$aii <- c(inter_all_merge_s_i$aii, inter_all_merge_s_j$ajj)
inter_all_merge_s$log.aii = log10(inter_all_merge_s$aii)
inter_all_merge_s$fg_iijj <- c(inter_all_merge_s_i$fg_i, inter_all_merge_s_j$fg_j)
inter_all_merge_s$ffg_iijj <- factor(inter_all_merge_s$fg_iijj,
                                     levels = c('Grass', 'Forb', 'Legume'))
inter_all_merge_s$N_type <- factor(inter_all_merge_s$N_type)
inter_all_merge_s$P <- factor(inter_all_merge_s$P)
inter_all_merge_s$K <- factor(inter_all_merge_s$K)
inter_all_merge_s$NaMg <- factor(inter_all_merge_s$NaMg)
inter_all_merge_s$fam_iijj <- c(inter_all_merge_s_i$fam_i, inter_all_merge_s_j$fam_j)
inter_all_merge_s$sp_bio_iijj <- c(inter_all_merge_s_i$sp_bio_i, inter_all_merge_s_j$sp_bio_j)
inter_all_merge_s <- inter_all_merge_s[!duplicated(inter_all_merge_s[c("sp_bio_iijj", "plot", "data")]),]
nrow(inter_all_merge_s)
str(inter_all_merge_s)
#hist(inter_all_merge_s$aii)
#hist(log(inter_all_merge_s$aii))

# aii ~ yield (fertilizer)
mod_aii_all_1 = lm(log.aii ~ yield_cut1_trans + pH + fg_iijj,
                   data = inter_all_merge_s)
summary(mod_aii_all_1) # slope=-0.010, p<0.001
#drop1_me(mod_aii_all, test="Chi")
pre_aii_all_1 = get_model_data(mod_aii_all_1, type = 'pred', terms=c("yield_cut1_trans" ))

mod_aii_all_2 = lm(log.aii ~ N_type + P + K + NaMg + pH + fg_iijj + yield_cut1_trans,
                   data = inter_all_merge_s)
summary(mod_aii_all_2) # slope=-0.003, p=0.171
pre_aii_all_2 = get_model_data(mod_aii_all_2, type = 'pred', terms=c("yield_cut1_trans" ))

aii_yield = ggplot(NULL) + 
  geom_point(data = inter_all_merge_s,
             aes(x = yield_cut1_trans, y = log.aii),
             col ='black', size = 10, alpha = 0.1)+
  geom_line(data = pre_aii_all_1, aes(x = x,
                                      y = predicted),
            size = 2, color = '#4a8bad') + 
  geom_ribbon(data = pre_aii_all_1,
              aes(x = x,
                  y = predicted,
                  ymin = conf.low, ymax = conf.high), alpha = .3,
              fill = '#4a8bad')+
  geom_line(data = pre_aii_all_2, aes(x = x,
                                      y = predicted),
            size = 2, color = '#ffa500') + 
  geom_ribbon(data = pre_aii_all_2,
              aes(x = x,
                  y = predicted,
                  ymin = conf.low, ymax = conf.high), alpha = .3,
              fill = '#ffa500')+
  geom_text(aes(x = 52, y = 0.7,
                label = "slope=-0.003, p=0.171"),
            stat = "unique", size = 25,
            color = '#ffa500') + 
  geom_text(aes(x = 52, y = 0.4,
                label = "slope=-0.010, p<0.001"),
            stat = "unique",size = 25,
            color = '#4a8bad') +
  ylab(expression(paste(log[10], "(", a[ii], ")"))) +
  #expression("NH"["4"]^"+")
  xlab(bquote('Biomass (g/0.125 '*m^2*')')) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))
ggsave('figures/Fig.6test.svg',
       plot = aii_yield, 
       width = 60, height = 60, dpi = 300, units = 'cm',
       limitsize = F)


mod_aii_all = lm(log.aii ~ N_type + P + K + NaMg + pH + ffg_iijj +
                   N_type:P + N_type:K + N_type:NaMg + P:K + N_type:pH + P:pH + K:pH + NaMg:pH+
                   N_type:ffg_iijj + P:ffg_iijj + K:ffg_iijj + NaMg:ffg_iijj + pH:ffg_iijj,
                 data = inter_all_merge_s)

#summary(mod_aii_all)
#drop1(mod_aii_all, test="Chi")

aii.fg.N_type = plot_model(mod_aii_all, type="pred",
                           terms=c("ffg_iijj", "N_type"),
                           title="", show.legend=T,
                           legend.title="N type", jitter=0,
                           dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ii], ")"))) +
  scale_color_manual(labels=c(expression("0"[""]^""), expression("NH"["4"]^"+"), expression("NO"["3"]^"-")), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


aii.fg.pH = plot_model(mod_aii_all, type="pred",
                       terms=c("ffg_iijj", "pH"),
                       title="", show.legend=T,
                       legend.title="Soil pH",
                       jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ii], ")"))) +
  scale_color_manual(labels=c(5.25, 5.96, 6.66), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


## aij

inter_all_merge_s <- rbind(inter_all_merge, inter_all_merge)
inter_all_merge_s$aij <- c(inter_all_merge$aij, inter_all_merge$aji)
inter_all_merge_s$fg_ijji <- c(inter_all_merge$fg_ij1, inter_all_merge$fg_ji)
inter_all_merge_s$ffg_ijji= factor(inter_all_merge_s$fg_ijji,
                                   levels = c("Grass-Grass", "Grass-Forb", "Grass-Legume", "Forb-Grass", "Forb-Forb", "Forb-Legume", "Legume-Grass", "Legume-Forb", "Legume-Legume"))
inter_all_merge_s$N_type <- factor(inter_all_merge_s$N_type)
inter_all_merge_s$P <- factor(inter_all_merge_s$P)
inter_all_merge_s$K <- factor(inter_all_merge_s$K)
inter_all_merge_s$NaMg <- factor(inter_all_merge_s$NaMg)
inter_all_merge_s$fam_ijji = c(inter_all_merge$fam_ij, inter_all_merge$fam_ji)
inter_all_merge_s$log.aij = log10(inter_all_merge_s$aij)
nrow(inter_all_merge_s)
str(inter_all_merge_s)
#hist(inter_all_merge_s$aij)
#hist(log(inter_all_merge_s$aij))


# aij ~ yield (fertilizer)
mod_aij_all_1 = lm(log.aij ~ yield_cut1_trans + pH + ffg_ijji,
                   data = inter_all_merge_s)
summary(mod_aij_all_1) # slope=-0.010, p<0.001
#drop1_me(mod_aij_all, test="Chi")
pre_aij_all_1 = get_model_data(mod_aij_all_1, type = 'pred', terms=c("yield_cut1_trans" ))

mod_aij_all_2 = lm(log.aij ~ N_type + P + K + NaMg + pH + ffg_ijji + yield_cut1_trans,
                   data = inter_all_merge_s)
summary(mod_aij_all_2) # slope=-0.004, p<0.001
pre_aij_all_2 = get_model_data(mod_aij_all_2, type = 'pred', terms=c("yield_cut1_trans" ))

aij_yield = ggplot(NULL) + 
  geom_point(data = inter_all_merge_s,
             aes(x = yield_cut1_trans, y = log.aij),
             col ='black', size = 10, alpha = 0.1)+
  geom_line(data = pre_aij_all_1, aes(x = x,
                                      y = predicted),
            size = 2, color = '#4a8bad') + 
  geom_ribbon(data = pre_aij_all_1,
              aes(x = x,
                  y = predicted,
                  ymin = conf.low, ymax = conf.high), alpha = .3,
              fill = '#4a8bad')+
  geom_line(data = pre_aij_all_2, aes(x = x,
                                      y = predicted),
            size = 2, color = '#ffa500') + 
  geom_ribbon(data = pre_aij_all_2,
              aes(x = x,
                  y = predicted,
                  ymin = conf.low, ymax = conf.high), alpha = .3,
              fill = '#ffa500')+
  geom_text(aes(x = 52, y = 0.5,
                label = "slope=-0.004, p<0.001"),
            stat = "unique", size = 25,
            color = '#ffa500') + 
  geom_text(aes(x = 52, y = 0.15,
                label = "slope=-0.010, p<0.001"),
            stat = "unique",size = 25,
            color = '#4a8bad') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
  #expression("NH"["4"]^"+")
  xlab(expression('Biomass (g/0.125 '*m^2*')')) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 0, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))
ggsave('figures/Fig.6test2.svg',
       plot = aij_yield, 
       width = 60, height = 60, dpi = 300, units = 'cm',
       limitsize = F)

mod_aij_all = lm(log.aij ~ N_type + P + K + NaMg + pH + ffg_ijji +
                   N_type:P + N_type:K + N_type:NaMg + P:K + N_type:pH + P:pH + K:pH + NaMg:pH+
                   N_type:ffg_ijji + P:ffg_ijji + K:ffg_ijji + NaMg:ffg_ijji + pH:ffg_ijji,
                 data = inter_all_merge_s)

#summary(mod_aij_all)
#drop1(mod_aij_all, test="Chi")

aij.fg.N_type = plot_model(mod_aij_all, type="pred", terms=c("ffg_ijji", "N_type"), title="", show.legend=T, legend.title="N type", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
  scale_color_manual(labels=c(expression("0"[""]^""), expression("NH"["4"]^"+"), expression("NO"["3"]^"-")), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        legend.text.align = 0,
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

aij.fg.pH = plot_model(mod_aij_all, type="pred", terms=c("ffg_ijji", "pH"),
                       title="", show.legend=T, legend.title="Soil pH",
                       jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
  scale_color_manual(labels=c(5.25, 5.96, 6.66), values = c(2, 3, 4)) +
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=80, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(0.3,'cm'),
        axis.ticks.length.x = unit(0.3,'cm'),
        #legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


Fig.3 = ggarrange(nd.fg.N_type, nd.fg.pH, intra_inter,
                  fd.fg.N_type, aii.fg.N_type, aij.fg.N_type,
                  fd.fg.pH, aii.fg.pH, aij.fg.pH,
                  nrow = 3, ncol = 3, labels = c('a)', 'b)', 'c)',
                                                 'd)', 'e)', 'f)',
                                                 'g)', 'h)', 'i)'
                  ),
                  font.label = list(size = 80, face = "plain", color ="black"))

Fig.3_for_thesis = ggarrange(nd.N_type, nd.pH, intra_inter,
                             fd.fg.N_amount, ajj_aii.fg.N_amount, aji_aij.fg.N_amount,
                             fd.fg.pH, ajj_aii.fg.pH, aji_aij.fg.pH,
                             nrow = 3, ncol = 3, labels = c('A)', 'B)', 'C)',
                                                            'D)', 'E)', 'F)',
                                                            'G)', 'H)', 'I)'
                             ),
                             font.label = list(size = 50, face = "bold", color ="black"))

Fig.3_for_gradu_1 = ggarrange(intra_inter, nd.N_type, nd.pH,
                              nrow = 1, ncol = 3, labels = c('a)', 'b)', 'c)'
                              ),
                              font.label = list(size = 50, face = "bold", color ="black"))

Fig.3_for_gradu_2 = ggarrange(fd.fg.N_type, aii.fg.N_type,
                              fd.fg.pH, aii.fg.pH,
                              nrow = 2, ncol = 2, labels = c('a)', 'b)', 'c)',
                                                             'd)'
                              ),
                              font.label = list(size = 50, face = "bold", color ="black"))

Fig.6 = ggarrange(aii_yield, aij_yield,
                  nrow = 1, ncol = 2, labels = c('a)', 'b)'
                  ),
                  font.label = list(size = 80, face = "plain", color ="black"))

ggsave('figures/Fig.3.svg',
       plot = Fig.3, 
       width = 120, height = 120, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.6.svg',
       plot = Fig.6, 
       width = 120, height = 60, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.3_for_thesis.svg',
       plot = Fig.3_for_thesis, 
       width = 120, height = 120, dpi = 300, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.3_for_gradu_1.svg',
       plot = Fig.3_for_gradu_1, 
       width = 160, height = 60, dpi = 300, units = 'cm',
       limitsize = F)

ggsave('figures/Fig.3_for_gradu_2.svg',
       plot = Fig.3_for_gradu_2, 
       width = 160, height = 100, dpi = 300, units = 'cm',
       limitsize = F)

