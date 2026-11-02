### Fast start for longu fit
setwd("D:/R projects/Park Grass/data preparation")
all_year_ul = read.csv("all_year_ul.csv", header = T)
all_year_ul = all_year_ul[,-1]
d1 = all_year_ul[,c(1:5)]
d2 = all_year_ul[,c(6:ncol(all_year_ul))]
d3 = 8*d2
all_year_ul = cbind(d1,d3)
#sort(unique(all_year_ul$year))

## For longul based incidence
all_year_ul_trans = all_year_ul
tplot = gsub("[a-z]+$|[A-Z]+$", '', all_year_ul_trans$plot)
all_year_ul_trans$tplot = tplot
all_year_longul = all_year_ul_trans %>% filter(tplot != '9_1' & tplot != '14_1')

all_longul_num = nrow(all_year_longul)
incidence_longul = apply(all_year_longul[,6:(ncol(all_year_longul)-1)], 
                         2,
                         function(x){
                           length(x[x!=0])/all_longul_num
                         })

incidence_longul_dat = data.frame(incidence_prop = sort(incidence_longul,
                                                        decreasing = T),
                                  rank = c(1:length(incidence_longul)))

plot(incidence_longul_dat$rank, incidence_longul_dat$incidence_prop)

incidence_longul_dat$species = NA
incidence_longul_dat$rank_status = NA
incidence_longul_dat$species = row.names(incidence_longul_dat)
incidence_longul_dat[incidence_longul_dat$incidence_prop >= 0.4, ]$rank_status = 'dominant'
incidence_longul_dat[incidence_longul_dat$incidence_prop >= 0.1 & incidence_longul_dat$incidence_prop < 0.4, ]$rank_status = 'common'
incidence_longul_dat[incidence_longul_dat$incidence_prop < 0.1, ]$rank_status = 'rare'

incidence_longul_dat[c(93:95),] = NA
incidence_longul_dat[c(93:95), 3] = c('Grass.rare', 'Forb.rare', 'Legume.rare')
incidence_longul_dat[c(93:95), 4] = c('Grass.rare', 'Forb.rare', 'Legume.rare')

### Calculating the abundance of species in Ck-limed
## For longul
all_year_ul_longul = all_year_ul
tplot = gsub("[a-z]$", '', all_year_ul_longul$plot)
all_year_ul_longul$tplot = tplot
all_year_longul = all_year_ul_longul %>% filter(tplot != '9_1' & tplot != '14_1')
unique(all_year_longul$fakeplot_l)
all_year_longul_Cka = all_year_longul %>% filter(fakeplot_l %in% c('1_limed',
                                                                   '12_limed',
                                                                   '3_limed'))

all_year_longul_Cka_1 = apply(all_year_longul_Cka[,6:(ncol(all_year_longul_Cka)-1)], 
                              2,
                              function(x){
                                as.numeric(x)
                              })

abundance_longul = t(apply(all_year_longul_Cka_1[,1:ncol(all_year_longul_Cka_1)], 
                           1,
                           function(x){
                             as.numeric(x)/as.numeric(sum(x, na.rm = T))
                           }))
colnames(abundance_longul) = colnames(all_year_longul_Cka_1)
abundance_longul_2 = colMeans(abundance_longul)
abundance_longul_dat = data.frame(abundance_prop = sort(abundance_longul_2, decreasing = T),
                                  rank = c(1:length(abundance_longul_2)))

plot(abundance_longul_dat$rank, abundance_longul_dat$abundance_prop)

abundance_longul_dat$species = NA
abundance_longul_dat$rank_status = NA
abundance_longul_dat$species = row.names(abundance_longul_dat)
abundance_longul_dat[abundance_longul_dat$abundance_prop >= 0.05, ]$rank_status = 'dominant'
abundance_longul_dat[abundance_longul_dat$abundance_prop >= 0.02 & abundance_longul_dat$abundance_prop < 0.05, ]$rank_status = 'common'
abundance_longul_dat[abundance_longul_dat$abundance_prop < 0.02, ]$rank_status = 'rare'

abundance_longul_dat[c(93:95),] = NA
abundance_longul_dat[c(93:95), 3] = c('Grass.rare', 'Forb.rare', 'Legume.rare')
abundance_longul_dat[c(93:95), 4] = c('Grass.rare', 'Forb.rare', 'Legume.rare')

