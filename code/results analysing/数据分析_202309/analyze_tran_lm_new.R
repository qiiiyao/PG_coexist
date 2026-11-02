
#### tran statistical analyses ####

library(dplyr)
library(ggpubr)
library(sjPlot)
library(sjmisc)
library(ggplot2)

### load data
inter_all_merge = read.csv('inter_all_merge_clean.csv', header = T)
inter_all_tran = subset(inter_all_merge, transient %in% c(0, 1))
inter_all_tran$N_type <- factor(inter_all_tran$N_type, levels=c('NH4', 'NO3'))
inter_all_tran$transient = factor(inter_all_tran$transient, levels=c('0', '1'))
inter_all_tran$fg_ij1 <- factor(inter_all_tran$fg_ij1,
                                labels=c("Grass-Grass", "Grass-Forb", "Grass-Legume", "Forb-Grass", "Forb-Forb", "Forb-Legume", "Legume-Grass", "Legume-Forb", "Legume-Legume"))
inter_all_tran$fg_ij2 <- factor(inter_all_tran$fg_ij2,
                                 labels=c("Grass-Grass", "Grass-Forb", "Grass-Legume", "Forb-Forb", "Forb-Legume", "Legume-Legume"))
inter_all_tran$log.aiiajj <- log10(inter_all_tran$aiiajj)
inter_all_tran$log.aijaji <- log10(inter_all_tran$aijaji)
inter_all_tran$log.ajj_aii <- log10(inter_all_tran$ajj_aii)
inter_all_tran$log.aji_aij <- log10(inter_all_tran$aji_aij)

nrow(inter_all_tran)
str(inter_all_tran)


## r_i

inter_all_tran_s_i <- inter_all_tran[!duplicated(inter_all_tran[c("sp_bio_i", "plot")]),]
inter_all_tran_s_j <- inter_all_tran[!duplicated(inter_all_tran[c("sp_bio_j", "plot")]),]
inter_all_tran_s <- rbind(inter_all_tran_s_i, inter_all_tran_s_j)
inter_all_tran_s$r_i_j <- c(inter_all_tran_s_i$r_i, inter_all_tran_s_j$r_j)
inter_all_tran_s$fg_i_j <- c(inter_all_tran_s_i$fg_i, inter_all_tran_s_j$fg_j)
inter_all_tran_s$fam_i_j <- c(inter_all_tran_s_i$fam_i, inter_all_tran_s_j$fam_j)
inter_all_tran_s$sp_bio_i_j <- c(inter_all_tran_s_i$sp_bio_i, inter_all_tran_s_j$sp_bio_j)
inter_all_tran_s <- inter_all_tran_s[!duplicated(inter_all_tran_s[c("sp_bio_i_j", "plot")]),]
nrow(inter_all_tran_s)
str(inter_all_tran_s)

ggplot(inter_all_tran_s, aes(x=as.factor(transient), y=r_i_j, fill=fg_i_j)) +
  geom_boxplot()


mod_r_i_j_all = lm(r_i_j ~ transient + N_type + pH + fg_i_j,
                   data = inter_all_tran_s)

summary(mod_r_i_j_all)
drop1(mod_r_i_j_all, test="Chi")
plot_model(mod_r_i_j_all, type="pred", terms=c("transient"))
plot_model(mod_r_i_j_all, type="pred", terms=c("N_type"))
plot_model(mod_r_i_j_all, type="pred", terms=c("pH"))
plot_model(mod_r_i_j_all, type="pred", terms=c("fg_i_j"))

mod_r_i_j_all = lm(r_i_j ~ transient + N_type + pH + fg_i_j +
                     transient:N_type + transient:fg_i_j,
                   data = inter_all_tran_s)

summary(mod_r_i_j_all)
drop1(mod_r_i_j_all, test="Chi")
plot_model(mod_r_i_j_all, type="pred", terms=c("N_type", "transient"))
plot_model(mod_r_i_j_all, type="pred", terms=c("fg_i_j", "transient"))



## nd

plot(nd ~ transient, data=inter_all_tran)
boxplot(nd ~ N_type, data=inter_all_tran)
plot(nd ~ pH, data=inter_all_tran)
boxplot(nd ~ fg_ij2, data=inter_all_tran)

mod_nd_all = lm(nd ~ transient + N_type + pH + fg_ij2,
                    data = inter_all_tran)

summary(mod_nd_all)
drop1(mod_nd_all, test="Chi")
plot_model(mod_nd_all, type="pred", terms=c("pH"))

mod_nd_all = lm(nd ~ transient + N_type + pH + fg_ij2 +
                      transient:N_type + transient:fg_ij2,
                    data = inter_all_tran)

summary(mod_nd_all)
drop1(mod_nd_all, test="Chi")


## aiiajj

plot(log(aiiajj) ~ transient, data=inter_all_tran)
boxplot(log(aiiajj) ~ N_type, data=inter_all_tran)
plot(log(aiiajj) ~ pH, data=inter_all_tran)
boxplot(log(aiiajj) ~ fg_ij2, data=inter_all_tran)

mod_aiiajj_all = lm(log.aiiajj ~ transient + N_type + pH + fg_ij2,
                    data = inter_all_tran)

summary(mod_aiiajj_all)
drop1(mod_aiiajj_all, test="Chi")
plot_model(mod_aiiajj_all, type="pred", terms=c("transient"))
plot_model(mod_aiiajj_all, type="pred", terms=c("N_type"))
plot_model(mod_aiiajj_all, type="pred", terms=c("pH"))
plot_model(mod_aiiajj_all, type="pred", terms=c("fg_ij2"))

mod_aiiajj_all = lm(log.aiiajj ~ transient + N_type + pH + fg_ij2 +
                      transient:N_type + transient:fg_ij2,
                    data = inter_all_tran)

summary(mod_aiiajj_all)
drop1(mod_aiiajj_all, test="Chi")
plot_model(mod_aiiajj_all, type="pred", terms=c("N_type", "transient"))
plot_model(mod_aiiajj_all, type="pred", terms=c("fg_ij2", "transient"))


## aijaji

plot(log(aijaji) ~ transient, data=inter_all_tran)
boxplot(log(aijaji) ~ N_type, data=inter_all_tran)
plot(log(aijaji) ~ pH, data=inter_all_tran)
boxplot(log(aijaji) ~ fg_ij2, data=inter_all_tran)

mod_aijaji_all = lm(log.aijaji ~ transient + N_type + pH + fg_ij2,
                    data = inter_all_tran)

summary(mod_aijaji_all)
drop1(mod_aijaji_all, test="Chi")
plot_model(mod_aijaji_all, type="pred", terms=c("transient"))
plot_model(mod_aijaji_all, type="pred", terms=c("N_type"))
plot_model(mod_aijaji_all, type="pred", terms=c("pH"))
plot_model(mod_aijaji_all, type="pred", terms=c("fg_ij2"))

mod_aijaji_all = lm(log.aijaji ~ transient + N_type + pH + fg_ij2 +
                      transient:N_type + transient:fg_ij2,
                    data = inter_all_tran)

summary(mod_aijaji_all)
drop1(mod_aijaji_all, test="Chi")
plot_model(mod_aijaji_all, type="pred", terms=c("N_type", "transient"))
plot_model(mod_aijaji_all, type="pred", terms=c("fg_ij2", "transient"))


## aii

inter_all_tran_s_i <- inter_all_tran[!duplicated(inter_all_tran[c("sp_bio_i", "plot")]),]
inter_all_tran_s_j <- inter_all_tran[!duplicated(inter_all_tran[c("sp_bio_j", "plot")]),]
inter_all_tran_s <- rbind(inter_all_tran_s_i, inter_all_tran_s_j)
inter_all_tran_s$aii <- c(inter_all_tran_s_i$aii, inter_all_tran_s_j$ajj)
inter_all_tran_s$fg_iijj <- c(inter_all_tran_s_i$fg_i, inter_all_tran_s_j$fg_j)
inter_all_tran_s$fam_iijj <- c(inter_all_tran_s_i$fam_i, inter_all_tran_s_j$fam_j)
inter_all_tran_s$sp_bio_iijj <- c(inter_all_tran_s_i$sp_bio_i, inter_all_tran_s_j$sp_bio_j)
inter_all_tran_s <- inter_all_tran_s[!duplicated(inter_all_tran_s[c("sp_bio_iijj", "plot")]),]
inter_all_tran_s$log.aii <- log10(inter_all_tran_s$aii)

mod_aii_all = lm(log.aii ~ transient + N_type + pH + fg_iijj,
                 data = inter_all_tran_s)

summary(mod_aii_all)
drop1(mod_aii_all, test="Chi")
plot_model(mod_aii_all, type="pred", terms=c("transient"))
plot_model(mod_aii_all, type="pred", terms=c("fg_iijj"))

mod_aii_all = lm(log.aii ~ transient + N_type + pH + fg_iijj +
                   transient:N_type + transient:fg_iijj,
                 data = inter_all_tran_s)

summary(mod_aii_all)
drop1(mod_aii_all, test="Chi")
plot_model(mod_aii_all, type="pred", terms=c("N_type", "transient"))
plot_model(mod_aii_all, type="pred", terms=c("fg_iijj", "transient"))


## aij

inter_all_tran_s <- rbind(inter_all_tran, inter_all_tran)
inter_all_tran_s$aij <- c(inter_all_tran$aij, inter_all_tran$aji)
inter_all_tran_s$fg_ijji <- c(inter_all_tran$fg_ij1, inter_all_tran$fg_ji1)
inter_all_tran_s$fam_ijji <- c(inter_all_tran$fam_ij, inter_all_tran$fam_ji)
inter_all_tran_s$log.aij <- log10(inter_all_tran_s$aij)

nrow(inter_all_tran_s)
str(inter_all_tran_s)
hist(inter_all_tran_s$aij)
hist(log(inter_all_tran_s$aij))


mod_aij_all = lm(log.aij ~ transient + N_type + pH + fg_ijji,
                 data = inter_all_tran_s)

summary(mod_aij_all)
drop1(mod_aij_all, test="Chi")
plot_model(mod_aij_all, type="pred", terms=c("transient"))
plot_model(mod_aij_all, type="pred", terms=c("fg_ijji"))

mod_aij_all = lm(log.aij ~ transient + N_type + pH + fg_ijji +
                   transient:N_type + transient:fg_ijji,
                 data = inter_all_tran_s)

summary(mod_aij_all)
drop1(mod_aij_all, test="Chi")
plot_model(mod_aij_all, type="pred", terms=c("N_type", "transient"))
plot_model(mod_aij_all, type="pred", terms=c("fg_ijji", "transient"))


## lgfd

plot(lgfd ~ transient, data=inter_all_tran)
boxplot(lgfd ~ N_type, data=inter_all_tran)
plot(lgfd ~ pH, data=inter_all_tran)
boxplot(lgfd ~ fg_ij1, data=inter_all_tran)

mod_lgfd_all = lm(lgfd ~ transient + N_type + pH + fg_ij1,
                     data = inter_all_tran)

summary(mod_lgfd_all)
drop1(mod_lgfd_all, test="Chi")
plot_model(mod_lgfd_all, type="pred", terms=c("pH"))

mod_lgfd_all = lm(lgfd ~ transient + N_type + pH + fg_ij1 +
                       transient:N_type + transient:fg_ij1,
                     data = inter_all_tran)

summary(mod_lgfd_all)
drop1(mod_lgfd_all, test="Chi")
plot_model(mod_lgfd_all, type="pred", terms=c("fg_ij1", "transient"))
plot_model(mod_lgfd_all, type="pred", terms=c("N_type", "fg_ij1"))



## ablgfd

plot(sqrt(ablgfd) ~ transient, data=inter_all_tran)
boxplot(sqrt(ablgfd) ~ N_type, data=inter_all_tran)
plot(sqrt(ablgfd) ~ pH, data=inter_all_tran)
boxplot(sqrt(ablgfd) ~ fg_ij1, data=inter_all_tran)

mod_ablgfd_all = lm(sqrt(ablgfd) ~ transient + N_type + pH + fg_ij2,
                  data = inter_all_tran)

summary(mod_ablgfd_all)
drop1(mod_ablgfd_all, test="Chi")
plot_model(mod_ablgfd_all, type="pred", terms=c("N_type"))


mod_ablgfd_all = lm(sqrt(ablgfd) ~ transient + N_type + pH + fg_ij2 +
                    transient:N_type + transient:fg_ij2,
                  data = inter_all_tran)

summary(mod_ablgfd_all)
drop1(mod_ablgfd_all, test="Chi")
plot_model(mod_ablgfd_all, type="pred", terms=c("transient", "pH"))
plot_model(mod_ablgfd_all, type="pred", terms=c("N_type", "pH"))


## ajj_aii

plot(log(ajj_aii) ~ transient, data=inter_all_tran)
boxplot(log(ajj_aii) ~ N_type, data=inter_all_tran)
plot(log(ajj_aii) ~ pH, data=inter_all_tran)
boxplot(log(ajj_aii) ~ fg_ij1, data=inter_all_tran)

mod_ajj_aii_all = lm(log.ajj_aii ~ transient + N_type + pH + fg_ij1,
                     data = inter_all_tran)

summary(mod_ajj_aii_all)
drop1(mod_ajj_aii_all, test="Chi")
plot_model(mod_ajj_aii_all, type="pred", terms=c("transient"))
plot_model(mod_ajj_aii_all, type="pred", terms=c("fg_ij1"))

mod_ajj_aii_all = lm(log.ajj_aii ~ transient + N_type + pH + fg_ij1 +
                       transient:N_type + transient:fg_ij1,
                     data = inter_all_tran)

summary(mod_ajj_aii_all)
drop1(mod_ajj_aii_all, test="Chi")
plot_model(mod_ajj_aii_all, type="pred", terms=c("N_type", "transient"))
plot_model(mod_ajj_aii_all, type="pred", terms=c("fg_ij1", "transient"))


## aji_aij

plot(log(aji_aij) ~ transient, data=inter_all_tran)
boxplot(log(aji_aij) ~ N_type, data=inter_all_tran)
plot(log(aji_aij) ~ pH, data=inter_all_tran)
boxplot(log(aji_aij) ~ fg_ij1, data=inter_all_tran)

mod_aji_aij_all = lm(log.aji_aij ~ transient + N_type + pH + fg_ij1,
                     data = inter_all_tran)

summary(mod_aji_aij_all)
drop1(mod_aji_aij_all, test="Chi")
plot_model(mod_aji_aij_all, type="pred", terms=c("transient"))
plot_model(mod_aji_aij_all, type="pred", terms=c("fg_ij1"))

mod_aji_aij_all = lm(log.aji_aij ~ transient + N_type + pH + fg_ij1 +
                       transient:N_type + transient:fg_ij1,
                     data = inter_all_tran)

summary(mod_aji_aij_all)
drop1(mod_aji_aij_all, test="Chi")
plot_model(mod_aji_aij_all, type="pred", terms=c("fg_ij1", "transient"))

