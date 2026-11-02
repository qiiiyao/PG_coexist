setwd('C:\\Desktop\\PGanaly\\r_aii_aij_fig')
d1 <- read.csv('inter_posi_all_abcd_sp.csv',header = T)
d1. <- filter(d1,sp_bio_i %in% c('Agr.cap','Alo.pra','Ant.odo','Arr.ela','Dac.glo',
                                'Fes.rub','Hol.lan','Poa.pra','Her.sph','Ach.mil',
                                'Cen.nig','Leo.his','Tar.off','Pla.lan','Rum.ace',
                                'Ran.acr','San.min','Lat.pra','Lot.cor','Tri.pra'))
d2 <- rbind(d1,d1)
d2$sp_i_j <- c(d1$sp_bio_i,d1$sp_bio_j)
d2$aii_i_j <- c(d1$aii,d1$ajj)
d2$r_i_j <- c(d1$r_i,d1$r_j)
d2$fg_i_j <- c(d1$fg_i,d1$fg_j)
d3 <- filter(d2, sp_i_j %in% c('Agr.cap','Alo.pra','Ant.odo','Arr.ela','Dac.glo',
                               'Fes.rub','Hol.lan','Poa.pra','Her.sph','Ach.mil',
                               'Cen.nig','Leo.his','Tar.off','Pla.lan','Rum.ace',
                               'Ran.acr','San.min','Lat.pra','Lot.cor','Tri.pra'))
unique(d3$sp_i_j)
d4 <- d3[!duplicated(d3[c("sp_i_j","treat", "plot")]),]
d1.$treat <- factor(d1.$treat ,levels=c("Nil","N1","N*1","P","N2P","PNaMg","PKNaMg","N2PNaMg","N2KNaMg",
                                      "N1PKNaMg" ,"N*1PKNaMg","N2PKNaMg","N*2PKNaMg" ,"N3PKNaMg","N3PKNaMgSi"))
d4$treat <- factor(d4$treat ,levels=c("Nil","N1","N*1","P","N2P","PNaMg","PKNaMg","N2PNaMg","N2KNaMg",
                                      "N1PKNaMg" ,"N*1PKNaMg","N2PKNaMg","N*2PKNaMg" ,"N3PKNaMg","N3PKNaMgSi"))
hist(d4$r_i_j)
hist(d4$aii_i_j)
hist(d1.$aij,breaks = 200)

aij_1 = ggplot(aes(x = fg_i, y = aij, color = subplot), data = d1.)+
  geom_boxplot(size= 1.5)+  
  scale_y_continuous(limits = c (-0.25,0.25))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 0, hjust = 1))
aij_2 = ggplot(aes(x = sp_bio_i, y = aij, color = subplot), data = d1.)+
  geom_boxplot(size= 1.5)+
  scale_y_continuous(limits = c (-0.25,0.25))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 60, hjust = 1))
aij_3 = ggplot(aes(x = treat, y = aij, color = fg_i), data = d1.)+
  geom_boxplot(size= 1.5)+
  scale_y_continuous(limits = c (-0.25,0.25))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 60, hjust = 1))
aij_4 = ggplot(aes(x = treat, y = aij, color = subplot), data = d1.)+
  geom_boxplot(size= 1.5)+
  scale_y_continuous(limits = c (-0.25,0.25))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 60, hjust = 1))
aij_5 = ggplot(aes(x = pH, y = aij), data = d1.)+
  geom_point(size=3)+
  scale_y_continuous(limits = c (-0.25,0.25))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 0, hjust = 1))
aij_6 = ggplot(aes(x = fg_i, y = aij, color = fg_i), data = d1.)+
  geom_boxplot(size= 1.5)+
  scale_y_continuous(limits = c (-0.25,0.25))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 0, hjust = 1))
aij_all = ggarrange(aij_6,aij_1,aij_2,aij_3,aij_4,aij_5,
                  nrow = 3, ncol = 2,
                  font.label = list(size = 60, face = "bold", color ="black")) +
  theme(plot.margin = margin(2,0,0,0, "cm"))
ggsave(paste("aij_all",
             ".svg", sep=""),
       plot = aij_all, 
       width = 200, height = 150, dpi = 600, units = 'cm',
       limitsize = F)



r_1 = ggplot(aes(x = fg_i_j, y = r_i_j, color = subplot), data = d4)+
  geom_boxplot(size= 1.5)+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 0, hjust = 1))
r_2 = ggplot(aes(x = sp_i_j, y = r_i_j, color = subplot), data = d4)+
  geom_boxplot(size= 1.5)+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 60, hjust = 1))
r_3 = ggplot(aes(x = treat, y = r_i_j, color = fg_i_j), data = d4)+
  geom_boxplot(size= 1.5)+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 60, hjust = 1))
r_4 = ggplot(aes(x = treat, y = r_i_j, color = subplot), data = d4)+
  geom_boxplot(size= 1.5)+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 60, hjust = 1))
r_5 = ggplot(aes(x = pH, y = r_i_j), data = d4)+
  geom_point(size=3)+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 0, hjust = 1))
r_6 = ggplot(aes(x = fg_i_j, y = r_i_j, color = fg_i_j), data = d4)+
  geom_boxplot(size= 1.5)+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 0, hjust = 1))
r_all = ggarrange(r_6,r_1,r_2,r_3,r_4,r_5,
                     nrow = 3, ncol = 2,
                     font.label = list(size = 60, face = "bold", color ="black")) +
  theme(plot.margin = margin(2,0,0,0, "cm"))
ggsave(paste("r_all",
             ".svg", sep=""),
       plot = r_all, 
       width = 200, height = 150, dpi = 600, units = 'cm',
       limitsize = F)
aii_1 = ggplot(aes(x = fg_i_j, y = aii_i_j, color = subplot), data = d4)+
  geom_boxplot(size= 1.5)+
  scale_y_continuous(limits = c (-1.5,1.5))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 0, hjust = 1))
aii_2 = ggplot(aes(x = sp_i_j, y = aii_i_j, color = subplot), data = d4)+
  geom_boxplot(size= 1.5)+
  scale_y_continuous(limits = c (-1.5,1.5))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 60, hjust = 1))
aii_3 = ggplot(aes(x = treat, y = aii_i_j, color = fg_i_j), data = d4)+
  geom_boxplot(size= 1.5)+
  scale_y_continuous(limits = c (-1.5,1.5))+
    theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 60, hjust = 1))
aii_4 = ggplot(aes(x = treat, y = aii_i_j, color = subplot), data = d4)+
  geom_boxplot(size= 1.5)+
  scale_y_continuous(limits = c (-1.5,1.5))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 60, hjust = 1))
aii_5 = ggplot(aes(x = pH, y = aii_i_j), data = d4)+
  geom_point(size=3)+
  scale_y_continuous(limits = c (-1.5,1.5))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 0, hjust = 1))
aii_6 = ggplot(aes(x = fg_i_j, y = aii_i_j, color = fg_i_j), data = d4)+
  geom_boxplot(size= 1.5)+
  scale_y_continuous(limits = c (-1.5,1.5))+
  theme(text = element_text(size = 40),
        axis.text.x = element_text(angle = 0, hjust = 1))
aii_all = ggarrange(aii_6,aii_1,aii_2,aii_3,aii_4,aii_5,
                  nrow = 3, ncol = 2,
                  font.label = list(size = 60, face = "bold", color ="black")) +
  theme(plot.margin = margin(2,0,0,0, "cm"))
ggsave(paste("aii_all",
             ".svg", sep=""),
       plot = aii_all, 
       width = 200, height = 150, dpi = 600, units = 'cm',
       limitsize = F)
