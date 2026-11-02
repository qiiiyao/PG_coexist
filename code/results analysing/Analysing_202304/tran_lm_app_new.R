
#### plot tran app ####

library(dplyr)
library(ggpubr)
library(sjPlot)
library(sjmisc)
library(ggplot2)

### load data
inter_all_merge = read.csv('inter_all_merge_clean.csv', header = T)
inter_all_tran = subset(inter_all_merge, transient %in% c(0, 1))
inter_all_tran$N_type <- factor(inter_all_tran$N_type, levels=c('NH4', 'NO3'))
#inter_all_tran$transient = factor(inter_all_tran$transient, levels=c('0', '1'))
inter_all_tran$fg_ij1 <- factor(inter_all_tran$fg_ij1,
                                labels=c("Grass-Grass", "Grass-Forb", "Grass-Legume", "Forb-Grass", "Forb-Forb", "Forb-Legume", "Legume-Grass", "Legume-Forb", "Legume-Legume"))
inter_all_tran$fg_ji1 <- factor(inter_all_tran$fg_ji1,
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

plot(r_i_j ~ transient, data=inter_all_tran_s)
boxplot(r_i_j ~ N_type, data=inter_all_tran_s)
plot(r_i_j ~ pH, data=inter_all_tran_s)
boxplot(r_i_j ~ fg_ij2, data=inter_all_tran_s)


mod_r_i_j_all = lm(r_i_j ~ transient + N_type + pH + fg_i_j,
                   data = inter_all_tran_s)
drop1(mod_r_i_j_all, test="Chi")

## r
r.transient = plot_model(mod_r_i_j_all, type="pred", terms=c("transient"), title="", jitter=0.1, dot.size=10, show.data = T) +
  labs(x = 'N withholding', y = 'r') +
  scale_x_continuous(breaks=c(0, 1)) +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

r.N_type = plot_model(mod_r_i_j_all, type="pred", terms=c("N_type"), title="", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'N type', y = 'r') +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

r.pH = plot_model(mod_r_i_j_all, type="pred", terms=c("pH"), title="", jitter=0, dot.size=10, show.data = T) +
  labs(x = 'Soil pH', y = 'r') +
  scale_x_reverse() +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

r.fg = plot_model(mod_r_i_j_all, type="pred", terms=c("fg_i_j"), title="", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = 'r') +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


mod_r_i_j_all = lm(r_i_j ~ transient + N_type + pH + fg_i_j +
                     transient:N_type + transient:fg_i_j,
                   data = inter_all_tran_s)

summary(mod_r_i_j_all)
drop1(mod_r_i_j_all, test="Chi")


r.fg.transient = plot_model(mod_r_i_j_all, type="pred", terms=c("fg_i_j", "transient"), title="", show.legend=T, legend.title="N WH", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = 'r') +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


## nd

mod_nd_all = lm(nd ~ transient + N_type + pH + fg_ij2,
                data = inter_all_tran)
drop1(mod_nd_all, test="Chi")


nd.pH = plot_model(mod_nd_all, type="pred", terms=c("pH"), title="", jitter=0, dot.size=10, show.data = T) +
  labs(x = 'Soil pH', y = 'r') +
  scale_x_reverse() +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))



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
drop1(mod_aii_all, test="Chi")

aii.transient = plot_model(mod_aii_all, type="pred", terms=c("transient"), title="", jitter=0.1, dot.size=10, show.data = T) +
  labs(x = 'N withholding', y = '') +
  ylab(expression(paste(log[10], "(", a[ii], ")"))) +
  scale_x_continuous(breaks=c(0, 1)) +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

aii.fg = plot_model(mod_aii_all, type="pred", terms=c("fg_iijj"), title="", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ii], ")"))) +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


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
drop1(mod_aij_all, test="Chi")


aij.transient = plot_model(mod_aij_all, type="pred", terms=c("transient"), title="", jitter=0.1, dot.size=10, show.data = T) +
  labs(x = 'N withholding', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
  scale_x_continuous(breaks=c(0, 1)) +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

aij.N_type = plot_model(mod_aij_all, type="pred", terms=c("N_type"), title="", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'N type', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

aij.pH = plot_model(mod_aij_all, type="pred", terms=c("pH"), title="", jitter=0, dot.size=10, show.data = T) +
  labs(x = 'Soil pH', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
  scale_x_reverse() +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))

aij.fg = plot_model(mod_aij_all, type="pred", terms=c("fg_ijji"), title="", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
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

mod_aij_all = lm(log.aij ~ transient + N_type + pH + fg_ijji +
                   transient:N_type + transient:fg_ijji,
                 data = inter_all_tran)

summary(mod_aij_all)
drop1(mod_aij_all, test="Chi")

aij.fg.transient = plot_model(mod_aij_all, type="pred", terms=c("fg_ijji", "transient"), title="", show.legend=T, legend.title="N WH", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'Functional group', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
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

aij.N_type.transient = plot_model(mod_aij_all, type="pred", terms=c("N_type", "transient"), title="", show.legend=T, legend.title="N WH", jitter=0, dot.size=10, show.data = F) +
  labs(x = 'N type', y = '') +
  ylab(expression(paste(log[10], "(", a[ij], ")"))) +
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



## lgfd

mod_lgfd_all = lm(lgfd ~ transient + N_type + pH + fg_ij1,
                  data = inter_all_tran)

summary(mod_lgfd_all)
drop1(mod_lgfd_all, test="Chi")

lgfd.pH = plot_model(mod_lgfd_all, type="pred", terms=c("pH"), title="", jitter=0, dot.size=10, show.data = T) +
  labs(x = 'Soil pH', y = '') +
  ylab(expression(paste(log[10], "(CD)"))) +
  scale_x_reverse() +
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
        axis.text.x = element_text(angle = 0, hjust = 0.5, vjust = 0),
        axis.text.y = element_text(angle = 0, vjust = 0.5),
        axis.title.x = element_text(margin=margin(t=20)),
        axis.title.y = element_text(margin=margin(t=20)))


transient = ggarrange(r.transient, r.N_type, r.pH, r.fg, r.fg.transient, nd.pH,
                       aii.transient, aii.fg, aij.transient, aij.N_type, aij.pH, aij.fg, aij.N_type.transient, aij.fg.transient, lgfd.pH,
                       nrow = 3, ncol = 5, labels = c('a)', 'b)', 'c)', 'd)', 'e)',
                                                      'f)', 'g)', 'h)', 'i)', 'j)',
                                                      'k)', 'l)', 'm)', 'n)', 'o)'),
                       font.label = list(size = 60, face = "bold", color ="black")) +
  theme(plot.margin = margin(5,0,0,0, "cm"))
transient = annotate_figure(transient, fig.lab = "", fig.lab.size = 100, fig.lab.face = "bold")


ggsave('figures/transient.svg',
       plot = transient, 
       width = 240, height = 120, dpi = 600, units = 'cm',
       limitsize = F)



