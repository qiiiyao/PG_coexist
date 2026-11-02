library(dplyr)
library(ggpubr)
library(effects)
library(sjPlot)
library(sjmisc)
library(ggplot2)

### abcd sp
inter_all_merge = read.csv('D:/Work place for R/results analysing lme/merge_sp_results_analyzing/inter_all_merge_sp_clear_compare_half1.csv', header = T)


inter_all_merge_s <- inter_all_merge

inter_all_merge_s <- subset(inter_all_merge, subplot %in% c("c", "d"))
inter_all_merge_s <- subset(inter_all_merge, fg_ij %in% c("Grass_Grass"))
inter_all_merge_s <- subset(inter_all_merge, fg_ij %in% c("Grass_Forb", "Forb_Grass"))
inter_all_merge_s <- subset(inter_all_merge, fg_ij %in% c("Grass_Legume", "Legume_Grass"))
inter_all_merge_s <- subset(inter_all_merge, fg_ij %in% c("Grass_Legume"))
inter_all_merge_s <- subset(inter_all_merge, sp_bio_pair %in% c("Agr.cap_Lat.pra"))
inter_all_merge_s <- subset(inter_all_merge, sp_bio_pair %in% c("Agr.cap_Lat.pra", "Agr.cap_Lot.cor", "Agr.cap_Tri.rep", 
                                                                "Ant.odo_Lat.pra", "Ant.odo_Lot.cor", "Ant.odo_Tri.rep"))
inter_all_merge_s <- subset(inter_all_merge, sp_bio_pair %in% c("Agr.cap_Lat.pra", "Agr.cap_Lot.cor", "Agr.cap_Tri.rep", "Lat.pra_Agr.cap", "Lot.cor_Agr.cap", "Tri.rep_Agr.cap",
                                                                "Ant.odo_Lat.pra", "Ant.odo_Lot.cor", "Ant.odo_Tri.rep", "Lat.pra_Ant.odo", "Lot.cor_Ant.odo", "Tri.rep_Ant.odo"))
inter_all_merge_s <- subset(inter_all_merge, fam_ij %in% c("Poa_Fab", "Fab_Poa"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Grass"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Forb"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Legume"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Grass") & fg_j %in% c("Grass"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Grass") & fg_j %in% c("Forb"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Grass") & fg_j %in% c("Legume"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Forb") & fg_j %in% c("Grass"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Forb") & fg_j %in% c("Forb"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Forb") & fg_j %in% c("Legume"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Legume") & fg_j %in% c("Grass"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Legume") & fg_j %in% c("Forb"))
inter_all_merge_s <- subset(inter_all_merge, fg_i %in% c("Legume") & fg_j %in% c("Legume"))
inter_all_merge_s <- subset(inter_all_merge, sp_bio_i %in% c("Agr.cap", "Ant.odo"))
inter_all_merge_s <- subset(inter_all_merge, sp_bio_i %in% c("Lat.pra", "Lot.cor", "Tri.rep"))

# sr ~ diff_nf is 
# significant positive if we delete the 4_2d,whose rare species were all extincted.

## data visualizing by box plot
# nd for different treatments
unique(inter_all_merge_s$data)
treat = sort(unique(inter_all_merge_s$treat))
my_comparison = list(c('nil', treat[1]), c('nil', treat[2]),c('nil', treat[3]),
                     c('nil', treat[4]), c('nil', treat[5]),c('nil', treat[6]),
                     c('nil', treat[7]), c('nil', treat[8]),c('nil', treat[9]),
                     c('nil', treat[10]), c('nil', treat[11]),
                     c('nil', treat[13]),
                     c('nil', treat[14]),
                     c('nil', treat[15]))

p = ggplot(aes(x = treat, y = nd, fill = subplot), data = inter_all_merge_s)
or_nd = p + geom_boxplot() + labs(x = '', y = 'ND')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))  

p = ggplot(aes(x = treat, y = lgfd, fill = subplot), data = inter_all_merge_s)
or_lgfd = p+geom_boxplot() + labs(x = '', y = 'log10(FD)')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

p = ggplot(aes(x = treat, y = ablgfd, fill = subplot), data = inter_all_merge_s)
or_ablgfd = p+geom_boxplot() + labs(x = '', y = 'abs(log10(FD))')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

p = ggplot(aes(x = treat, y = r_i, fill = subplot), data = inter_all_merge_s)
or_r_i = p+geom_boxplot() + labs(x = '', y = 'r')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

p = ggplot(aes(x = treat, y = log(aiiajj), fill = subplot), data = inter_all_merge_s)
or_aiiajj = p+geom_boxplot() + labs(x = '', y = 'log10(aiiajj)')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

p = ggplot(aes(x = treat, y = log(aijaji), fill = subplot), data = inter_all_merge_s)
or_aijaji = p+geom_boxplot() + labs(x = '', y = 'log10(aijaji)')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

p = ggplot(aes(x = treat, y = log(ajj_aii), fill = subplot), data = inter_all_merge_s)
or_ajj_aii = p+geom_boxplot() + labs(x = 'Treat', y = 'log10(ajj/aii)')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

p = ggplot(aes(x = treat, y = log(aji_aij), fill = subplot), data = inter_all_merge_s)
or_aji_aij = p+geom_boxplot() + labs(x = 'Treat', y = 'log10(aji/aij)')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))


p = ggplot(aes(x = treat, y = log(aiiaij), fill = subplot), data = inter_all_merge_s)
or_aiiaij = p+geom_boxplot() + labs(x = '', y = 'log10(aiiaij)')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

p = ggplot(aes(x = treat, y = log(ajjaji), fill = subplot), data = inter_all_merge_s)
or_ajjaji = p+geom_boxplot() + labs(x = '', y = 'log10(ajjaji)')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        legend.key = element_rect(fill = "white"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))

library('ggpubr')

or_all = ggarrange(or_nd, or_lgfd, 
                   or_ablgfd, or_r_i,
                   or_aiiaij, or_aijaji,
                   or_aiiaij, or_ajjaji,
                   or_aji_aij, or_ajj_aii,
                           nrow = 5, ncol = 2, labels = c('(a', '(b',
                                                          '(c', '(d',
                                                          '(e', '(f',
                                                          '(g', '(h',
                                                          '(i', '(j'),
                           font.label = list(size = 40, face = "bold", color ="black"))

ggsave('D:/Work place for R/Appendix/S3/or_all.svg',
       plot = or_all, 
       width = 80, height = 150, dpi = 600, units = 'cm',
       limitsize = F)
