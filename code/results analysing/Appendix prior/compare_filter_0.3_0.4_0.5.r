### import the data

inter_all_abcd_sp = read.csv('D:/Work place for R/fit species/fit_species_abcd/mean parameters/inter_noranr_all_abcd_sp.csv',
                             header = T) ### print n_eff < 400, no plot
intra_abcd_sp = read.csv('D:/Work place for R/fit species/fit_species_abcd/mean parameters/intra_noranr_all_abcd_sp.csv',
                         header = T)

inter_norare_noranr_all_abcd_sp = read.csv('D:/Work place for R/fit species/fit_sp_abcd_no_rare/parameters/inter_norare_noranr_all_abcd_sp.csv',
                                          header = T)

intra_norare_noranr_all_abcd_sp = read.csv('D:/Work place for R/fit species/fit_sp_abcd_no_rare/parameters/intra_norare_noranr_all_abcd_sp.csv',
                                         header = T)

### compare with no rare
inter_compare_all_abcd_sp = inter_all_abcd_sp %>% filter(plot %in% unique(inter_norare_noranr_all_abcd_sp$plot)
                                                         & sp_bio_i != 'rare' 
                                                         & sp_bio_j != 'rare')
intra_abcd_sp = intra_abcd_sp %>% filter(plot %in% unique(inter_norare_noranr_all_abcd_sp$plot)
                                     & sp != 'rare')

inter_compare_all_abcd_sp = arrange(inter_compare_all_abcd_sp, 
                                    inter_compare_all_abcd_sp$plot,
                                    inter_compare_all_abcd_sp$sp_bio_pair)
intra_abcd_sp = arrange(intra_abcd_sp,
                        intra_abcd_sp$plot,
                        intra_abcd_sp$sp)

inter_all_abcd_sp_0.3 = inter_compare_all_abcd_sp
intra_all_abcd_sp_0.3 = intra_abcd_sp
### 0.3
sound_plo = unique(inter_all_abcd_sp_0.3$plot)

inter_all_abcd_sp_0.3$r_i = 100
inter_all_abcd_sp_0.3$r_j = 100

intra_abcd_sp_0.3_plo = split(intra_all_abcd_sp_0.3, 
                              intra_all_abcd_sp_0.3$plot)

inter_all_abcd_sp_0.3_plo = split(inter_all_abcd_sp_0.3, 
                                  inter_all_abcd_sp_0.3$plot)

inter_all_abcd_sp_0.3_1 = data.frame()
for (i in 1:length(sound_plo)) {
  
  trans_inter = inter_all_abcd_sp_0.3_plo[[i]]
  trans_intra = intra_abcd_sp_0.3_plo[[i]]
  
  for (j in 1:length(trans_intra$sp)) {
    
    trans_inter[trans_inter$sp_bio_i == trans_intra$sp[[j]],]$r_i = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    trans_inter[trans_inter$sp_bio_j == trans_intra$sp[[j]],]$r_j = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    
  }
  inter_all_abcd_sp_0.3_1 = rbind(inter_all_abcd_sp_0.3_1,
                                  trans_inter)
}

inter_all_abcd_sp_0.3 = inter_all_abcd_sp_0.3_1

inter_all_abcd_sp_0.3$aii = inter_all_abcd_sp_0.3$aii/inter_all_abcd_sp_0.3$r_i
inter_all_abcd_sp_0.3$ajj = inter_all_abcd_sp_0.3$ajj/inter_all_abcd_sp_0.3$r_j
inter_all_abcd_sp_0.3$aij = inter_all_abcd_sp_0.3$aij/inter_all_abcd_sp_0.3$r_i

# no rare
inter_all_abcd_sp_norare=inter_norare_noranr_all_abcd_sp
intra_all_abcd_sp_norare=intra_norare_noranr_all_abcd_sp

intra_all_abcd_sp_norare = arrange(intra_all_abcd_sp_norare,
                                   intra_all_abcd_sp_norare$plot,
                                   intra_all_abcd_sp_norare$sp)
sound_plo = unique(inter_all_abcd_sp_norare$plot)

inter_all_abcd_sp_norare$r_i = 100
inter_all_abcd_sp_norare$r_j = 100

intra_abcd_sp_norare_plo = split(intra_all_abcd_sp_norare, 
                              intra_all_abcd_sp_norare$plot)

inter_all_abcd_sp_norare_plo = split(inter_all_abcd_sp_norare, 
                                  inter_all_abcd_sp_norare$plot)

inter_all_abcd_sp_norare_1 = data.frame()
for (i in 1:length(sound_plo)) {
  
  trans_inter = inter_all_abcd_sp_norare_plo[[i]]
  trans_intra = intra_abcd_sp_norare_plo[[i]]
  
  for (j in 1:length(trans_intra$sp)) {
    
    trans_inter[trans_inter$sp_bio_i == trans_intra$sp[[j]],]$r_i = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    trans_inter[trans_inter$sp_bio_j == trans_intra$sp[[j]],]$r_j = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    
  }
  inter_all_abcd_sp_norare_1 = rbind(inter_all_abcd_sp_norare_1,
                                  trans_inter)
}

inter_all_abcd_sp_norare = inter_all_abcd_sp_norare_1

inter_all_abcd_sp_norare$aii = inter_all_abcd_sp_norare$aii/inter_all_abcd_sp_norare$r_i
inter_all_abcd_sp_norare$ajj = inter_all_abcd_sp_norare$ajj/inter_all_abcd_sp_norare$r_j
inter_all_abcd_sp_norare$aij = inter_all_abcd_sp_norare$aij/inter_all_abcd_sp_norare$r_i

spp_no_0.3 = cbind(sp_bio_pair = inter_all_abcd_sp_0.3$sp_bio_pair,
                  aij_0.3 = inter_all_abcd_sp_0.3$aij,
                  aij_no = inter_all_abcd_sp_norare$aij)

spp_intra_no_0.3 = cbind(sp_bio_pair = inter_all_abcd_sp_0.3$sp_bio_pair,
                        aij_0.3 = inter_all_abcd_sp_0.3$aii,
                        aij_no = inter_all_abcd_sp_norare$aii)

spp_no_0.3 = rbind(spp_no_0.3, spp_intra_no_0.3)

spp_intra_no_3 = data.frame(cbind(sp = intra_all_abcd_sp_0.3$sp,
                                 r_0.3 = intra_all_abcd_sp_0.3$r,
                                 r_no = intra_all_abcd_sp_norare$r))

spp_no_0.3 = data.frame(spp_no_0.3)
spp_no_0.3$aij_0.3 = as.numeric(spp_no_0.3$aij_0.3)
spp_no_0.3$aij_no = as.numeric(spp_no_0.3$aij_no)

spp_intra_no_3$r_0.3 = as.numeric(spp_intra_no_3$r_0.3)
spp_intra_no_3$r_no = as.numeric(spp_intra_no_3$r_no)


cor.test(spp_no_0.3$aij_0.3, spp_no_0.3$aij_no, method = 'pearson')

cor.test(spp_intra_no_3$r_0.3, spp_intra_no_3$r_no, method = 'pearson')



### inter aij
aij_no_3 = ggplot(aes(x = aij_0.3, y = aij_no), data = spp_no_0.3)+
  geom_point()+
  geom_text(x = (max(spp_no_0.3$aij_0.3)+min(spp_no_0.3$aij_0.3))/2,
            y = max(spp_no_0.3$aij_no),
            label = 'rho = 0.998',
            size = 15) +
  theme_minimal() +
  labs(x='aij_0.3', y='aij_norare') +
  theme(legend.position = c(0.1, 0.8),plot.title = element_text(hjust = 0.5,
                                                                vjust=0.5, size=40, face='bold'),  
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank())  

### intra r
r_no_3 = ggplot(aes(x = r_0.3, y = r_no), data = spp_intra_no_3)+
  geom_point()+
  geom_text(x = (max(spp_intra_no_3$r_0.3)+min(spp_intra_no_3$r_0.3))/2,
            y = max(spp_intra_no_3$r_no),
            label = 'rho = 0.997',
            size = 15) +
  theme_minimal() +
  labs(x='r_0.3', y='r_norare') +
  theme(legend.position = c(0.1, 0.8),plot.title = element_text(hjust = 0.5,
                                                                vjust=0.5, size=40, face='bold'),  
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank())  

library('ggpubr')
#comp_no_2 = ggarrange(aij_no_3, r_no_3,
 #                    labels = 'auto', 
 #                    ncol = 2, nrow = 1,
 #                    font.label = list(size = 50, face = 'bold'))

#ggsave("D:/Work place for R/Appendix/comp_no_2.svg",plot = comp_no_2,
#       width = 80, height = 35, dpi = 400, units = 'cm',
#       limitsize = FALSE) 
### compare the different filter standard(0.3, 0.4, 0.5)
inter_noranr_all_abcd_sp_0.5 = read.csv('D:/Work place for R/fit species/fit_species_abcd/parameters_0.5/inter_noranr_all_abcd_sp_0.5.csv',
                                        header = T)
intra_noranr_all_abcd_sp_0.5 = read.csv('D:/Work place for R/fit species/fit_species_abcd/parameters_0.5/intra_noranr_all_abcd_sp_0.5.csv',
                                        header = T)
inter_noranr_all_abcd_sp_0.4 = read.csv('D:/Work place for R/fit species/fit_species_abcd/parameters_0.4/inter_noranr_all_abcd_sp_0.4.csv',
                                        header = T)
intra_noranr_all_abcd_sp_0.4 = read.csv('D:/Work place for R/fit species/fit_species_abcd/parameters_0.4/intra_noranr_all_abcd_sp_0.4.csv',
                                        header = T)
inter_all_abcd_sp_0.3 = data.frame()
plot_d_0.5 = unique(inter_noranr_all_abcd_sp_0.5$plot)
for (i in 1:length(plot_d_0.5)) {
  
  spp_1 = unique(inter_noranr_all_abcd_sp_0.5[inter_noranr_all_abcd_sp_0.5$plot == plot_d_0.5[i],]$sp_bio_pair)
  
  trans_1 = inter_all_abcd_sp[inter_all_abcd_sp$plot == plot_d_0.5[i],] %>%
    filter(sp_bio_pair %in% spp_1)
  
  inter_all_abcd_sp_0.3 = rbind(trans_1,
                                inter_all_abcd_sp_0.3)
  
}
inter_all_abcd_sp_0.4 = data.frame()
for (i in 1:length(plot_d_0.5)) {
  
  spp_1 = unique(inter_noranr_all_abcd_sp_0.5[inter_noranr_all_abcd_sp_0.5$plot == plot_d_0.5[i],]$sp_bio_pair)
  
  trans_1 = inter_noranr_all_abcd_sp_0.4[inter_noranr_all_abcd_sp_0.4$plot == plot_d_0.5[i],] %>%
    filter(sp_bio_pair %in% spp_1)
  
  inter_all_abcd_sp_0.4 = rbind(trans_1,
                                inter_all_abcd_sp_0.4)
  
}
inter_all_abcd_sp_0.3 = inter_all_abcd_sp_0.3%>% filter(sp_bio_i != 'rare' &
                                                          sp_bio_j != 'rare'&
                                                          plot != '2_1a'&
                                                          plot != '2_1b'&
                                                          plot != '2_1c'&
                                                          plot != '2_1d')
inter_all_abcd_sp_0.4 = inter_all_abcd_sp_0.4%>% filter(sp_bio_i != 'rare' &
                                                          sp_bio_j != 'rare'&
                                                          plot != '2_1a'&
                                                          plot != '2_1b'&
                                                          plot != '2_1c'&
                                                          plot != '2_1d')
inter_all_abcd_sp_0.5 = inter_noranr_all_abcd_sp_0.5%>% filter(sp_bio_i != 'rare' &
                                                                 sp_bio_j != 'rare'&
                                                                 plot != '2_1a'&
                                                                 plot != '2_1b'&
                                                                 plot != '2_1c'&
                                                                 plot != '2_1d')
inter_all_abcd_sp_0.3 = arrange(inter_all_abcd_sp_0.3,
                                inter_all_abcd_sp_0.3$plot,
                                inter_all_abcd_sp_0.3$sp_bio_pair)
inter_all_abcd_sp_0.4 = arrange(inter_all_abcd_sp_0.4,
                                inter_all_abcd_sp_0.4$plot,
                                inter_all_abcd_sp_0.4$sp_bio_pair)
inter_all_abcd_sp_0.5 = arrange(inter_all_abcd_sp_0.5,
                                inter_all_abcd_sp_0.5$plot,
                                inter_all_abcd_sp_0.5$sp_bio_pair)







intra_all_abcd_sp_0.3 = data.frame()
plot_d_0.5 = unique(intra_noranr_all_abcd_sp_0.5$plot)
for (i in 1:length(plot_d_0.5)) {
  
  spp_1 = unique(intra_noranr_all_abcd_sp_0.5[intra_noranr_all_abcd_sp_0.5$plot == plot_d_0.5[i],]$sp)
  
  trans_1 = intra_abcd_sp[intra_abcd_sp$plot == plot_d_0.5[i],] %>%
    filter(sp %in% spp_1)
  
  intra_all_abcd_sp_0.3 = rbind(trans_1,
                                intra_all_abcd_sp_0.3)
  
}
intra_all_abcd_sp_0.4 = data.frame()
for (i in 1:length(plot_d_0.5)) {
  
  spp_1 = unique(intra_noranr_all_abcd_sp_0.5[intra_noranr_all_abcd_sp_0.5$plot == plot_d_0.5[i],]$sp)
  
  trans_1 = intra_noranr_all_abcd_sp_0.4[intra_noranr_all_abcd_sp_0.4$plot == plot_d_0.5[i],] %>%
    filter(sp %in% spp_1)
  
  intra_all_abcd_sp_0.4 = rbind(trans_1,
                                intra_all_abcd_sp_0.4)
  
}
intra_all_abcd_sp_0.3 = intra_all_abcd_sp_0.3%>% filter(sp != 'rare' &
                                                          plot != '11_1d'&
                                                          plot != '11_2d'&
                                                          plot != '2_1a'&
                                                          plot != '2_1b'&
                                                          plot != '2_1c'&
                                                          plot != '2_1d')
intra_all_abcd_sp_0.4 = intra_all_abcd_sp_0.4%>% filter(sp != 'rare'&
                                                          plot != '11_1d'&
                                                          plot != '11_2d'&
                                                          plot != '2_1a'&
                                                          plot != '2_1b'&
                                                          plot != '2_1c'&
                                                          plot != '2_1d')
intra_all_abcd_sp_0.5 = intra_noranr_all_abcd_sp_0.5%>% filter(sp != 'rare'&
                                                                 plot != '11_1d'&
                                                                 plot != '11_2d'&
                                                                 plot != '2_1a'&
                                                                 plot != '2_1b'&
                                                                 plot != '2_1c'&
                                                                 plot != '2_1d')

intra_all_abcd_sp_0.3 = arrange(intra_all_abcd_sp_0.3,
                                intra_all_abcd_sp_0.3$plot,
                                intra_all_abcd_sp_0.3$sp)
intra_all_abcd_sp_0.4 = arrange(intra_all_abcd_sp_0.4,
                                intra_all_abcd_sp_0.4$plot,
                                intra_all_abcd_sp_0.4$sp)
intra_all_abcd_sp_0.5 = arrange(intra_all_abcd_sp_0.5,
                                intra_all_abcd_sp_0.5$plot,
                                intra_all_abcd_sp_0.5$sp)

### get the real aij
### 0.3
sound_plo = unique(inter_all_abcd_sp_0.3$plot)

inter_all_abcd_sp_0.3$r_i = 100
inter_all_abcd_sp_0.3$r_j = 100

intra_abcd_sp_0.3_plo = split(intra_all_abcd_sp_0.3, 
                              intra_all_abcd_sp_0.3$plot)

inter_all_abcd_sp_0.3_plo = split(inter_all_abcd_sp_0.3, 
                                  inter_all_abcd_sp_0.3$plot)

inter_all_abcd_sp_0.3_1 = data.frame()
for (i in 1:length(sound_plo)) {
  
  trans_inter = inter_all_abcd_sp_0.3_plo[[i]]
  trans_intra = intra_abcd_sp_0.3_plo[[i]]
  
  for (j in 1:length(trans_intra$sp)) {
    
    trans_inter[trans_inter$sp_bio_i == trans_intra$sp[[j]],]$r_i = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    trans_inter[trans_inter$sp_bio_j == trans_intra$sp[[j]],]$r_j = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    
  }
  inter_all_abcd_sp_0.3_1 = rbind(inter_all_abcd_sp_0.3_1,
                                  trans_inter)
}

inter_all_abcd_sp_0.3 = inter_all_abcd_sp_0.3_1

inter_all_abcd_sp_0.3$aii = inter_all_abcd_sp_0.3$aii/inter_all_abcd_sp_0.3$r_i
inter_all_abcd_sp_0.3$ajj = inter_all_abcd_sp_0.3$ajj/inter_all_abcd_sp_0.3$r_j
inter_all_abcd_sp_0.3$aij = inter_all_abcd_sp_0.3$aij/inter_all_abcd_sp_0.3$r_i

### 0.4
sound_plo = unique(inter_all_abcd_sp_0.4$plot)

inter_all_abcd_sp_0.4$r_i = 100
inter_all_abcd_sp_0.4$r_j = 100

intra_abcd_sp_0.4_plo = split(intra_all_abcd_sp_0.4, 
                              intra_all_abcd_sp_0.4$plot)

inter_all_abcd_sp_0.4_plo = split(inter_all_abcd_sp_0.4, 
                                  inter_all_abcd_sp_0.4$plot)

inter_all_abcd_sp_0.4_1 = data.frame()
for (i in 1:length(sound_plo)) {
  
  trans_inter = inter_all_abcd_sp_0.4_plo[[i]]
  trans_intra = intra_abcd_sp_0.4_plo[[i]]
  
  for (j in 1:length(trans_intra$sp)) {
    
    trans_inter[trans_inter$sp_bio_i == trans_intra$sp[[j]],]$r_i = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    trans_inter[trans_inter$sp_bio_j == trans_intra$sp[[j]],]$r_j = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    
  }
  inter_all_abcd_sp_0.4_1 = rbind(inter_all_abcd_sp_0.4_1,
                                  trans_inter)
}

inter_all_abcd_sp_0.4 = inter_all_abcd_sp_0.4_1

inter_all_abcd_sp_0.4$aii = inter_all_abcd_sp_0.4$aii/inter_all_abcd_sp_0.4$r_i
inter_all_abcd_sp_0.4$ajj = inter_all_abcd_sp_0.4$ajj/inter_all_abcd_sp_0.4$r_j
inter_all_abcd_sp_0.4$aij = inter_all_abcd_sp_0.4$aij/inter_all_abcd_sp_0.4$r_i

### 0.5
sound_plo = unique(inter_all_abcd_sp_0.5$plot)

inter_all_abcd_sp_0.5$r_i = 100
inter_all_abcd_sp_0.5$r_j = 100

intra_abcd_sp_0.5_plo = split(intra_all_abcd_sp_0.5, 
                              intra_all_abcd_sp_0.5$plot)

inter_all_abcd_sp_0.5_plo = split(inter_all_abcd_sp_0.5, 
                                  inter_all_abcd_sp_0.5$plot)

inter_all_abcd_sp_0.5_1 = data.frame()
for (i in 1:length(sound_plo)) {
  
  trans_inter = inter_all_abcd_sp_0.5_plo[[i]]
  trans_intra = intra_abcd_sp_0.5_plo[[i]]
  
  for (j in 1:length(trans_intra$sp)) {
    
    trans_inter[trans_inter$sp_bio_i == trans_intra$sp[[j]],]$r_i = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    trans_inter[trans_inter$sp_bio_j == trans_intra$sp[[j]],]$r_j = trans_intra[trans_intra$sp == trans_intra$sp[[j]],]$r
    
  }
  inter_all_abcd_sp_0.5_1 = rbind(inter_all_abcd_sp_0.5_1,
                                  trans_inter)
}

inter_all_abcd_sp_0.5 = inter_all_abcd_sp_0.5_1

inter_all_abcd_sp_0.5$aii = inter_all_abcd_sp_0.5$aii/inter_all_abcd_sp_0.5$r_i
inter_all_abcd_sp_0.5$ajj = inter_all_abcd_sp_0.5$ajj/inter_all_abcd_sp_0.5$r_j
inter_all_abcd_sp_0.5$aij = inter_all_abcd_sp_0.5$aij/inter_all_abcd_sp_0.5$r_i

### results
spp_0.345 = cbind(sp_bio_pair = inter_all_abcd_sp_0.3$sp_bio_pair,
                  aij_0.3 = inter_all_abcd_sp_0.3$aij,
                  aij_0.4 = inter_all_abcd_sp_0.4$aij,
                  aij_0.5 = inter_all_abcd_sp_0.5$aij)

spp_intra_0.345 = cbind(sp_bio_pair = inter_all_abcd_sp_0.3$sp_bio_pair,
                        aij_0.3 = inter_all_abcd_sp_0.3$aii,
                        aij_0.4 = inter_all_abcd_sp_0.4$aii,
                        aij_0.5 = inter_all_abcd_sp_0.5$aii)
spp_0.345 = rbind(spp_0.345, spp_intra_0.345)

spp_intra_345 = data.frame(cbind(sp = intra_all_abcd_sp_0.3$sp,
                                 r_0.3 = intra_all_abcd_sp_0.3$r,
                                 r_0.4 = intra_all_abcd_sp_0.4$r,
                                 r_0.5 = intra_all_abcd_sp_0.5$r))

spp_0.345 = data.frame(spp_0.345)
spp_0.345$aij_0.3 = as.numeric(spp_0.345$aij_0.3)
spp_0.345$aij_0.4 = as.numeric(spp_0.345$aij_0.4)
spp_0.345$aij_0.5 = as.numeric(spp_0.345$aij_0.5)
spp_intra_345$r_0.3 = as.numeric(spp_intra_345$r_0.3)
spp_intra_345$r_0.4 = as.numeric(spp_intra_345$r_0.4)
spp_intra_345$r_0.5 = as.numeric(spp_intra_345$r_0.5)

cor.test(spp_intra_345$r_0.3, spp_intra_345$r_0.4, method = 'pearson')

cor.test(spp_intra_345$r_0.3, spp_intra_345$r_0.5, method = 'pearson')

cor.test(spp_intra_345$r_0.4, spp_intra_345$r_0.5, method = 'pearson')

cor.test(spp_0.345$aij_0.3, spp_0.345$aij_0.4, method = 'pearson')

cor.test(spp_0.345$aij_0.3, spp_0.345$aij_0.5, method = 'pearson')

cor.test(spp_0.345$aij_0.4, spp_0.345$aij_0.5, method = 'pearson')



### inter aij
aij_34 = ggplot(aes(x = aij_0.3, y = aij_0.4), data = spp_0.345)+
  geom_point()+
  geom_text(x = (max(spp_0.345$aij_0.3)+min(spp_0.345$aij_0.3))/2,
            y = max(spp_0.345$aij_0.4),
            label = 'rho = 0.994',
            size = 15) +
  theme_minimal() +
  labs(x='aij_0.3', y='aij_0.4') +
  theme(legend.position = c(0.1, 0.8),plot.title = element_text(hjust = 0.5,
                                                                vjust=0.5, size=40, face='bold'),  
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank())  

aij_45 = ggplot(aes(x = aij_0.4, y = aij_0.5), data = spp_0.345)+
  geom_point()+
  geom_text(x = (max(spp_0.345$aij_0.4)+min(spp_0.345$aij_0.4))/2,
            y = max(spp_0.345$aij_0.5),
            label = 'rho = 0.997',
            size = 15) +
  theme_minimal() +
  labs(x='aij_0.4', y='aij_0.5') +
  theme(legend.position = c(0.1, 0.8),plot.title = element_text(hjust = 0.5,
                                                                vjust=0.5, size=40, face='bold'),  
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank()) 

aij_35 = ggplot(aes(x = aij_0.3, y = aij_0.5), data = spp_0.345)+
  geom_point()+
  geom_text(x = (max(spp_0.345$aij_0.3)+min(spp_0.345$aij_0.3))/2,
            y = max(spp_0.345$aij_0.5),
            label = 'rho = 0.992',
            size = 15) +
  theme_minimal() +
  labs(x='aij_0.3', y='aij_0.5') +
  theme(legend.position = c(0.1, 0.8),plot.title = element_text(hjust = 0.5,
                                                                vjust=0.5, size=40, face='bold'),  
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank())

### intra r
r_34 = ggplot(aes(x = r_0.3, y = r_0.4), data = spp_intra_345)+
  geom_point()+
  geom_text(x = (max(spp_intra_345$r_0.3)+min(spp_intra_345$r_0.3))/2,
            y = max(spp_intra_345$r_0.4),
            label = 'rho = 0.981',
            size = 15) +
  theme_minimal() +
  labs(x='r_0.3', y='r_0.4') +
  coord_cartesian(ylim = c(0, 16))+
  theme(legend.position = c(0.1, 0.8),plot.title = element_text(hjust = 0.5,
                                                                vjust=0.5, size=40, face='bold'),  
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank())  

r_45 = ggplot(aes(x = r_0.4, y = r_0.5), data = spp_intra_345)+
  geom_point()+
  geom_text(x = (max(spp_intra_345$r_0.4)+min(spp_intra_345$r_0.4))/2,
            y = max(spp_intra_345$r_0.5),
            label = 'rho = 0.987',
            size = 15) +
  theme_minimal() +
  labs(x='r_0.4', y='r_0.5') +
  coord_cartesian(ylim = c(0, 16))+
  theme(legend.position = c(0.1, 0.8),plot.title = element_text(hjust = 0.5,
                                                                vjust=0.5, size=40, face='bold'),  
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank()) 

r_35 = ggplot(aes(x = r_0.3, y = r_0.5), data = spp_intra_345)+
  geom_point()+
  geom_text(x = (max(spp_intra_345$r_0.3)+min(spp_intra_345$r_0.3))/2,
            y = max(spp_intra_345$r_0.5),
            label = 'rho = 0.975',
            size = 15) +
  theme_minimal() +
  labs(x='r_0.3', y='r_0.5') +coord_cartesian(ylim = c(0, 16))+
  theme(legend.position = c(0.1, 0.8),plot.title = element_text(hjust = 0.5,
                                                                vjust=0.5, size=40, face='bold'),  
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.x = element_line(linetype=1,color="black",size=0.5),
        axis.ticks.length.y = unit(-0.15,'cm'),
        axis.ticks.length.x = unit(-0.15,'cm'),
        legend.title = element_blank())  

library('ggpubr')
comp_345 = ggarrange(r_34, r_35, r_45,
                     aij_34, aij_35, aij_45,
                     labels = 'auto', 
                     ncol = 3, nrow = 2,
                     font.label = list(size = 50, face = 'bold'))

ggsave("D:/Work place for R/Appendix/comp_345.svg",plot = comp_345,
       width = 120, height = 70, dpi = 400, units = 'cm',
       limitsize = FALSE) 
