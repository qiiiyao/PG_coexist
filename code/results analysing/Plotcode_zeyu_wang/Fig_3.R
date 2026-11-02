### Draw the coexistence plot
rm(list = ls())
library(lme4)
library(lmerTest)
library(dplyr)
library(ggplot2)
library(ggpubr)
library(ggeffects)
library(stringr)

setwd("D:/R projects/Park Grass")
load("results analysing prior/Analysing_202304/inter_all_merge_sp_clear.rdata")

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


inter_all_merge_sp_clear_intra_rank = inter_all_merge_sp_clear %>% 
  filter(rank_status_ij1 %in% c('dominant-dominant',
                                'common-common',
                                'rare-rare'))

inter_all_merge_sp_clear_inter_rank_1 = inter_all_merge_sp_clear %>% 
  filter(rank_status_ij %in% c('dominant-common',
                               'dominant-rare',
                               'common-rare')) %>% 
  arrange(ablgfd)

inter_all_merge_sp_clear_inter_rank_2 = inter_all_merge_sp_clear %>% 
  filter(rank_status_ij %in% c('common-dominant',
                               'rare-dominant',
                               'rare-common')) %>% 
  arrange(ablgfd)
plot(inter_all_merge_sp_clear_inter_rank_1$ablgfd)
plot(inter_all_merge_sp_clear_inter_rank_2$ablgfd)
inter_all_merge_sp_clear_forrank = rbind(inter_all_merge_sp_clear_intra_rank,
                                         inter_all_merge_sp_clear_inter_rank_1)



##### Get the model effects
## FD
mod_fd_forfg_reml = lmer(lgfd ~ N_type + P + pH + ffg_ij1 +
                           N_type:pH+
                           N_type:ffg_ij1 + P:ffg_ij1 + pH:ffg_ij1 + (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear_forfg, REML = T)
summary(mod_fd_forfg_reml)

v = c(3.6, 5.1, 6.6)
pre_fd_forfg_N_pH = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                         terms=c("ffg_ij1",
                                                 "N_type",
                                                 "pH[v]"),
                                         type = 'fixed'))
colnames(pre_fd_forfg_N_pH)[c(1,6,7)] = c('fg','N_type','pH')

pre_fd_forfg_P = as.data.frame(ggpredict(mod_fd_forfg_reml,
                                         terms=c("ffg_ij1",
                                                 "P"), type = 'fixed'))
colnames(pre_fd_forfg_P)[6] = 'P'
colnames(pre_fd_forfg_P)[1] = 'fg'


#pre_fd_forfg_pH = as.data.frame(ggpredict(mod_fd_forfg_reml,
#                                          terms=c("ffg_ij1",
#                                                  "pH[v]"), type = 'fixed'))
#colnames(pre_fd_forfg_pH)[6] = 'pH'
#colnames(pre_fd_forfg_pH)[1] = 'fg'

## ND
mod_nd_forfg_reml = lmer(nd ~ N_type + P + pH + ffg_ij2 +
                           N_type:pH+
                           N_type:ffg_ij2 + P:ffg_ij2 + pH:ffg_ij2 + (1|sp_bio_pair),
                         data = inter_all_merge_sp_clear, REML = T)
summary(mod_nd_forfg_reml)

v = c(3.6, 5.1, 6.6)
pre_nd_forfg_N_pH = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                         terms=c("ffg_ij2",
                                                 "N_type",
                                                 "pH[v]"), type = 'fixed',
                                         back.transform = TRUE))
colnames(pre_nd_forfg_N_pH)[c(1,6,7)] = c('fg','N_type','pH')

pre_nd_forfg_P = as.data.frame(ggpredict(mod_nd_forfg_reml,
                                         terms=c("ffg_ij2",
                                                 "P"), type = 'fixed'))
colnames(pre_nd_forfg_P)[6] = 'P'
colnames(pre_nd_forfg_P)[1] = 'fg'


#pre_nd_forfg_pH = as.data.frame(ggpredict(mod_nd_forfg_reml,
 #                                         terms=c("ffg_ij2",
#                                                  "pH[v]"), type = 'fixed'))
#colnames(pre_nd_forfg_pH)[6] = 'pH'
#colnames(pre_nd_forfg_pH)[1] = 'fg'

pre_ndfd_N_pH = data.frame(nd = pre_nd_forfg_N_pH$predicted,
                      lgfd = pre_fd_forfg_N_pH$predicted,
                      N_type = pre_nd_forfg_N_pH$N_type,
                      pH = pre_nd_forfg_N_pH$pH,
                      fg = pre_nd_forfg_N_pH$fg,
                      nd_sd = pre_nd_forfg_N_pH$std.error,
                      nd_low = pre_nd_forfg_N_pH$conf.low,
                      nd_high = pre_nd_forfg_N_pH$conf.high,
                      fd_sd = pre_fd_forfg_N_pH$std.error,
                      fd_low = pre_fd_forfg_N_pH$conf.low,
                      fd_high = pre_fd_forfg_N_pH$conf.high)


spss.f = function(x) log10(1-x)
x = seq(-1, 100, 0.001)
spss.ff = function(x) -log10(1-x)

theme_custom_1 = function() {
  mytheme = theme(plot.title=element_text(hjust=0.5,
                                vjust=0.5, size=80, face='bold'), 
        panel.background=element_rect(fill='white', color='black'),
        legend.key=element_rect(fill="white"),
        panel.border=element_blank(),panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),axis.line=element_line(colour="black"),
        text=element_text(size=80),
        axis.ticks.y=element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x=element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y=unit(0.3,'cm'),
        axis.ticks.length.x=unit(0.3,'cm'),
        #legend.title=element_blank(),
        axis.text.x=element_text(angle=0, hjust=0.5, vjust=0),
        axis.text.y=element_text(angle=0, vjust=0.5),
        axis.title.x=element_text(margin=margin(t=30)),
        axis.title.y=element_text(margin=margin(r=30)),
        legend.spacing.y = unit(2, "cm"))
  return(mytheme)
}

#### ck_fertilizer ####
mod_ck_fer_fd <-lmer(lgfd ~ fertilizer + pH + (1|sp_bio_pair),
                     data = inter_all_merge_sp_clear_forfg, REML = T)
summary(mod_ck_fer_fd) 
pre_mod_ck_fer_fd = as.data.frame(ggpredict(mod_ck_fer_fd,
                                            terms=c('fertilizer'),
                                            type = 'fixed'))
colnames(pre_mod_ck_fer_fd)[c(1)] = c('fertilizer')

mod_ck_fer_nd = lmer(nd ~ fertilizer+ pH  + (1|sp_bio_pair),
                     data = inter_all_merge_sp_clear, REML = T)
summary(mod_ck_fer_nd)

pre_mod_ck_fer_nd = as.data.frame(ggpredict(mod_ck_fer_nd,
                                            terms=c("fertilizer"), type = 'fixed',
                                            back.transform = TRUE))
colnames(pre_mod_ck_fer_nd)[c(1)] = c('fertilizer')

pre_ndfd_ck_fer = data.frame(nd = pre_mod_ck_fer_nd$predicted,
                             lgfd = pre_mod_ck_fer_fd$predicted,
                             nd_sd = pre_mod_ck_fer_nd$std.error,
                             nd_low = pre_mod_ck_fer_nd$conf.low,
                             nd_high = pre_mod_ck_fer_nd$conf.high,
                             fd_sd = pre_mod_ck_fer_fd$std.error,
                             fd_low = pre_mod_ck_fer_fd$conf.low,
                             fd_high = pre_mod_ck_fer_fd$conf.high,
                             Treatment  = c('Control','Fertilization') )
Fig_ck_fer = ggplot(pre_ndfd_ck_fer, aes(x=nd, y=lgfd, color=Treatment, fill = Treatment )) +
  geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
  geom_point(size=10) + 
  labs(x = "nd", y = "lgfd") +
  scale_color_manual(labels=c('Control',
                              'Fertilization'),values=c("#00ba38", "#56b4e9"))+
  scale_fill_manual(labels=c('Control',
                             'Fertilization'),values=c("#00ba38", "#56b4e9"))+
  scale_x_continuous(limits=c(0, 1)) +
  scale_y_continuous(limits=c(-0.2, 0.2)) +
  geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  ggtitle('Control-Fertilization')+
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black")+
  stat_function(fun=spss.ff, colour="black")+
  annotate(geom="text", x=0.75, y=0.17, label=str_wrap("Coexistence",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.75, y=-0.17, label=str_wrap("Coexistence",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.12, y=-0.15, label=str_wrap("Competitive exclusion",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.12, y=0.15, label=str_wrap("Competitive exclusion",
                                                       width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20)+
  theme_custom_1()

#### Plot for Grass_Legume
pre_ndfd_N_pH_Grass_Legume = pre_ndfd_N_pH %>% filter(fg == 'Grass-Legume')

Fig.3_Grass_Legume = ggplot(pre_ndfd_N_pH_Grass_Legume,
                            aes(x=nd, y=lgfd, shape=pH, color=N_type, fill = N_type)) +
  geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
  geom_point(size=10) + 
  labs(x = "nd", y = "lgfd") +
  scale_shape_manual(values=c(19,15,17)) +
  scale_color_manual(labels=c('Control',
                              expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_fill_manual(labels=c('Control',
                             expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_x_continuous(limits=c(0, 1)) +
  scale_y_continuous(limits=c(-0.2, 0.2)) +
  geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  ggtitle('Grass-Legume')+
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black")+
  stat_function(fun=spss.ff, colour="black")+
  annotate(geom="text", x=0.75, y=0.17, label=str_wrap("Coexistence",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.75, y=-0.17, label=str_wrap("Coexistence",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.12, y=-0.15, label=str_wrap("Competitive exclusion",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.12, y=0.15, label=str_wrap("Competitive exclusion",
                                                       width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  theme_custom_1()

#### Plot for grass-forb
pre_ndfd_N_pH_Grass_Forb = pre_ndfd_N_pH %>% filter(fg == 'Grass-Forb')

Fig.3_Grass_Forb = ggplot(pre_ndfd_N_pH_Grass_Forb, aes(x=nd, y=lgfd, shape=pH, color=N_type, fill = N_type )) +
  geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
  geom_point(size=10)+
  labs(x = "nd", y = "lgfd") +
  scale_shape_manual(values=c(19,15,17)) +
  scale_color_manual(labels=c('Control',
                              expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_fill_manual(labels=c('Control',
                             expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_x_continuous(limits=c(0, 1)) +
  scale_y_continuous(limits=c(-0.2, 0.2)) +
  geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  ggtitle('Grass-Forb')+
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black")+
  stat_function(fun=spss.ff, colour="black")+
  annotate(geom="text", x=0.77, y=0.17, label=str_wrap("Coexistence",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.77, y=-0.17, label=str_wrap("Coexistence",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.12, y=-0.15, label=str_wrap("Competitive exclusion",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.12, y=0.15, label=str_wrap("Competitive exclusion",
                                                       width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  theme_custom_1()

#### Plot for Forb-Legume
pre_ndfd_N_pH_Forb_Legume = pre_ndfd_N_pH %>% filter(fg == 'Forb-Legume')

Fig.3_Forb_Legume = ggplot(pre_ndfd_N_pH_Forb_Legume, aes(x=nd, y=lgfd, shape=pH, color=N_type, fill = N_type )) +
  geom_errorbar(aes(ymin=fd_low, ymax=fd_high), width=.01, size = 2) + 
  geom_errorbarh(aes(xmin=nd_low, xmax=nd_high), height=.01, size = 2) +
  geom_point(size=10)+
  labs(x = "nd", y = "lgfd") +
  scale_shape_manual(values=c(19,15,17)) +
  scale_color_manual(labels=c('Control',
                              expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_fill_manual(labels=c('Control',
                             expression("NH"["4"]^"+"), expression("NO"["3"]^"-")),values=c("#00ba38", "#56b4e9","#e69f00"))+
  scale_x_continuous(limits=c(0, 1)) +
  scale_y_continuous(limits=c(-0.4, 0.3)) +
  geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  ggtitle('Forb-Legume')+
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black")+
  stat_function(fun=spss.ff, colour="black")+
  annotate(geom="text", x=0.75, y=0.15, label=str_wrap("Coexistence",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.75, y=-0.3, label=str_wrap("Coexistence",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.12, y=-0.15, label=str_wrap("Competitive exclusion",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.12, y=0.15, label=str_wrap("Competitive exclusion",
                                                       width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  theme_custom_1()

Fig.3 = ggarrange(Fig_ck_fer,
                  Fig.3_Grass_Legume,
                  Fig.3_Grass_Forb,
                  Fig.3_Forb_Legume,
                  nrow = 2, ncol = 2, labels = c('a)', 'b)', 'c)','d)'
                  ),
                  font.label = list(size = 80,
                                    face = "plain",
                                    color ="black"))

ggsave('Fig.3.svg',
       plot = Fig.3, 
       width = 130, height = 110, dpi = 600, units = 'cm',
       limitsize = F)
#### Plot for Grass-Grass
pre_ndfd_N_pH_Grass_Grass = pre_ndfd_N_pH %>% filter(fg == 'Grass-Grass')

Fig.3_Grass_Grass = ggplot(NULL) +
  geom_pointrange(data = pre_ndfd_N_pH_Grass_Grass,
                  mapping = aes(x = nd,y = lgfd, ymin = fd_low,
                                ymax = fd_high,
                                color = N_type,
                                shape = pH),
                  fatten = 20,linewidth = 4)+
  geom_pointrange(data = pre_ndfd_N_pH_Grass_Grass,
                  mapping = aes(y = lgfd,x = nd, xmin = nd_low,
                                xmax = nd_high,
                                color = N_type,
                                shape = pH),
                  fatten = 20,linewidth = 4)+
  scale_color_brewer(palette="Set2")+
  scale_x_continuous(limits=c(0, 1)) +
  scale_y_continuous(limits=c(-0.4, 0.3)) +
  geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  ggtitle('Grass-Grass')+
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black")+
  stat_function(fun=spss.ff, colour="black")+
  annotate(geom="text", x=0.75, y=0.15, label=str_wrap("Coexistence",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.75, y=-0.15, label=str_wrap("Coexistence",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.1, y=-0.15, label=str_wrap("Competitive exclusion",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.1, y=0.15, label=str_wrap("Competitive exclusion",
                                                      width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  guides(colour=guide_legend(title="N type"),
         shape=guide_legend(title="Soil pH"))+
  theme_custom_1()

#### Plot for Forb-Forb
pre_ndfd_N_pH_Forb_Forb = pre_ndfd_N_pH %>% filter(fg == 'Forb-Forb')

Fig.3_Forb_Forb = ggplot(NULL) +
  geom_pointrange(data = pre_ndfd_N_pH_Forb_Forb,
                  mapping = aes(x = nd,y = lgfd, ymin = fd_low,
                                ymax = fd_high,
                                color = N_type,
                                shape = pH),
                  fatten = 20,linewidth = 4)+
  geom_pointrange(data = pre_ndfd_N_pH_Forb_Forb,
                  mapping = aes(y = lgfd,x = nd, xmin = nd_low,
                                xmax = nd_high,
                                color = N_type,
                                shape = pH),
                  fatten = 20,linewidth = 4)+
  scale_color_brewer(palette="Set2")+
  scale_x_continuous(limits=c(0, 1)) +
  scale_y_continuous(limits=c(-0.4, 0.3)) +
  geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  ggtitle('Forb-Forb')+
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black")+
  stat_function(fun=spss.ff, colour="black")+
  annotate(geom="text", x=0.75, y=0.15, label=str_wrap("Coexistence",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.75, y=-0.15, label=str_wrap("Coexistence",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.1, y=-0.15, label=str_wrap("Competitive exclusion",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.1, y=0.15, label=str_wrap("Competitive exclusion",
                                                      width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  guides(colour=guide_legend(title="N type"),
         shape=guide_legend(title="Soil pH"))+
  theme_custom_1()

#### Plot for Legume-Legume
pre_ndfd_N_pH_Legume_Legume = pre_ndfd_N_pH %>% filter(fg == 'Legume-Legume')

Fig.3_Legume_Legume = ggplot(NULL) +
  geom_pointrange(data = pre_ndfd_N_pH_Legume_Legume,
                  mapping = aes(x = nd,y = lgfd, ymin = fd_low,
                                ymax = fd_high,
                                color = N_type,
                                shape = pH),
                  fatten = 20,linewidth = 4)+
  geom_pointrange(data = pre_ndfd_N_pH_Legume_Legume,
                  mapping = aes(y = lgfd,x = nd, xmin = nd_low,
                                xmax = nd_high,
                                color = N_type,
                                shape = pH),
                  fatten = 20,linewidth = 4)+
  scale_color_brewer(palette="Set2")+
  scale_x_continuous(limits=c(0, 1)) +
  scale_y_continuous(limits=c(-0.4, 0.3)) +
  geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  ggtitle('Legume-Legume')+
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black")+
  stat_function(fun=spss.ff, colour="black")+
  annotate(geom="text", x=0.75, y=0.15, label=str_wrap("Coexistence",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.75, y=-0.15, label=str_wrap("Coexistence",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.1, y=-0.15, label=str_wrap("Competitive exclusion",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.1, y=0.15, label=str_wrap("Competitive exclusion",
                                                      width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  guides(colour=guide_legend(title="N type"),
         shape=guide_legend(title="Soil pH"))+
  theme_custom_1()

library(ggpubr)
Fig.3 = ggarrange(Fig.3_Grass_Legume,
                  Fig.3_Grass_Forb,
                  Fig.3_Forb_Legume,
                         nrow = 3, ncol = 1, labels = c('a)', 'b)', 'c)'
                         ),
                         font.label = list(size = 80,
                                           face = "plain",
                                           color ="black"))

ggsave('results analysing prior/Main_plot_20230421/Fig.3.svg',
       plot = Fig.3, 
       width = 70, height = 180, dpi = 600, units = 'cm',
       limitsize = F)
