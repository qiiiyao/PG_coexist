### sperate family entirely for abcd
setwd("D:/R projects/Park Grass/data preparation")
library(dplyr)

#all_year_ul = read.csv("all_year_ul.csv", header = T)
#all_year_ul = all_year_ul[,-1]
#library('dplyr')
#all_year_since = all_year_ul %>%
#                 filter(year %in% c(1964:2000)) ### add the data points before 1991

#all_year_since[all_year_since$plot == '9a',][,1] = '9_2a'### same name for same treatment
#all_year_since[all_year_since$plot == '9b',][,1] = '9_2b'
#all_year_since[all_year_since$plot == '9c',][,1] = '9_2c'
#all_year_since[all_year_since$plot == '9d',][,1] = '9_2d'

#write.csv(all_year_since, 'all_year_since.csv')

### fast start
all_year_since = read.csv('all_year_since.csv',
                          header = T)
all_year_since = all_year_since[,-1]

### correct the biomass from xx g/0.125m2 to xx g/m2
d1 = all_year_since[,c(1:5)]
d2 = all_year_since[,c(6:ncol(all_year_since))]
d3 = 8*d2
all_year_since = cbind(d1,d3)

### calculating the incidence across all plots and samples for each species
## for recent
all_year_since_recent = all_year_since
tplot = gsub("[a-z]$", '', all_year_since_recent$plot)
all_year_since_recent$tplot = tplot
all_year_recent = all_year_since_recent %>% filter(tplot != '9_1' & tplot != '14_1')

all_recent_num = nrow(all_year_recent)
incidence_recent = apply(all_year_recent[,6:(ncol(all_year_recent)-1)], 
                         2,
                         function(x){
                           length(x[x!=0])/all_recent_num
                         })

incidence_recent_dat = data.frame(incidence_prop = sort(incidence_recent, decreasing = T), rank = c(1:length(incidence_recent)))

plot(incidence_recent_dat$rank, incidence_recent_dat$incidence_prop)

incidence_recent_dat$species = NA
incidence_recent_dat$rank_status = NA
incidence_recent_dat$species = row.names(incidence_recent_dat)
incidence_recent_dat[incidence_recent_dat$incidence_prop >= 0.4, ]$rank_status = 'dominant'
incidence_recent_dat[incidence_recent_dat$incidence_prop >= 0.1 & incidence_recent_dat$incidence_prop < 0.4, ]$rank_status = 'common'
incidence_recent_dat[incidence_recent_dat$incidence_prop < 0.1, ]$rank_status = 'rare'

incidence_recent_dat[c(93:95),] = NA
incidence_recent_dat[c(93:95), 3] = c('Grass.rare', 'Forb.rare', 'Legume.rare')
incidence_recent_dat[c(93:95), 4] = c('Grass.rare', 'Forb.rare', 'Legume.rare')

## for transient
all_year_since_trans = all_year_since
tplot = gsub("[a-z]$", '', all_year_since_trans$plot)
all_year_since_trans$tplot = tplot
all_year_transient = all_year_since_trans %>% filter(tplot %in% c('9_1', '9_2', '14_1', '14_2') & year %in% c(1990:2000))

all_transient_num = nrow(all_year_transient)
incidence_transient = apply(all_year_transient[,6:(ncol(all_year_transient)-1)], 
                            2,
                            function(x){
                              length(x[x!=0])/all_transient_num
                            })

incidence_transient_dat = data.frame(incidence_prop = sort(incidence_transient, decreasing = T), rank = c(1:length(incidence_transient)))

plot(incidence_transient_dat$rank, incidence_transient_dat$incidence_prop)

incidence_transient_dat$species = NA
incidence_transient_dat$rank_status = NA
incidence_transient_dat$species = row.names(incidence_transient_dat)
incidence_transient_dat[incidence_transient_dat$incidence_prop >= 0.4, ]$rank_status = 'dominant'
incidence_transient_dat[incidence_transient_dat$incidence_prop >= 0.1 & incidence_transient_dat$incidence_prop < 0.4, ]$rank_status = 'common'
incidence_transient_dat[incidence_transient_dat$incidence_prop < 0.1, ]$rank_status = 'rare'

incidence_transient_dat[c(93:95),] = NA
incidence_transient_dat[c(93:95), 3] = c('Grass.rare', 'Forb.rare', 'Legume.rare')
incidence_transient_dat[c(93:95), 4] = c('Grass.rare', 'Forb.rare', 'Legume.rare')

### Calculating the abundance of species in CK-a
## For recent
all_year_since_recent = all_year_since
tplot = gsub("[a-z]$", '', all_year_since_recent$plot)
all_year_since_recent$tplot = tplot
all_year_recent = all_year_since_recent %>% filter(tplot != '9_1' & tplot != '14_1')

all_year_recent_Cka = all_year_recent %>% filter(plot %in% c('2_2a','12a','3a'))

all_year_recent_Cka_1 = apply(all_year_recent_Cka[,6:(ncol(all_year_recent_Cka)-1)], 
                            2,
                            function(x){
                              as.numeric(x)
                            })

abundance_recent = t(apply(all_year_recent_Cka_1[,1:ncol(all_year_recent_Cka_1)], 
                         1,
                         function(x){
                           as.numeric(x)/as.numeric(sum(x, na.rm = T))
                         }))
colnames(abundance_recent) = colnames(all_year_recent_Cka_1)
abundance_recent_2 = colMeans(abundance_recent)
abundance_recent_dat = data.frame(abundance_prop = sort(abundance_recent_2, decreasing = T),
                                  rank = c(1:length(abundance_recent_2)))

plot(abundance_recent_dat$rank, abundance_recent_dat$abundance_prop)

abundance_recent_dat$species = NA
abundance_recent_dat$rank_status = NA
abundance_recent_dat$species = row.names(abundance_recent_dat)
abundance_recent_dat[abundance_recent_dat$abundance_prop >= 0.06, ]$rank_status = 'dominant'
abundance_recent_dat[abundance_recent_dat$abundance_prop >= 0.02 & abundance_recent_dat$abundance_prop < 0.058, ]$rank_status = 'common'
abundance_recent_dat[abundance_recent_dat$abundance_prop < 0.02, ]$rank_status = 'rare'

abundance_recent_dat[c(93:95),] = NA
abundance_recent_dat[c(93:95), 3] = c('Grass.rare', 'Forb.rare', 'Legume.rare')
abundance_recent_dat[c(93:95), 4] = c('Grass.rare', 'Forb.rare', 'Legume.rare')

#### For transient
all_year_since_trans = all_year_since
tplot = gsub("[a-z]$", '', all_year_since_trans$plot)
all_year_since_trans$tplot = tplot
all_year_transient = all_year_since_trans %>%
                     filter(tplot %in% c('9_1', '9_2', '14_1', '14_2') &
                            year %in% c(1990:2000))

all_year_transient_withN = all_year_transient %>%
                           filter(tplot %in% c('9_2', '14_2'))
### ### Calculating the abundance of species in withN
all_year_transient_withN_1 = apply(all_year_transient_withN[,6:(ncol(all_year_transient_withN)-1)], 
                              2,
                              function(x){
                                as.numeric(x)
                              })

abundance_transient = t(apply(all_year_transient_withN_1[,1:ncol(all_year_transient_withN_1)], 
                           1,
                           function(x){
                             as.numeric(x)/as.numeric(sum(x, na.rm = T))
                           }))
colnames(abundance_transient) = colnames(all_year_transient_withN_1)
abundance_transient_2 = colMeans(abundance_transient)
abundance_transient_dat = data.frame(abundance_prop = sort(abundance_transient_2,
                                                           decreasing = T),
                                     rank = c(1:length(abundance_transient_2)))

plot(abundance_transient_dat$rank, abundance_transient_dat$abundance_prop)

abundance_transient_dat$species = NA
abundance_transient_dat$rank_status = NA
abundance_transient_dat$species = row.names(abundance_transient_dat)
abundance_transient_dat[abundance_transient_dat$abundance_prop >= 0.05, ]$rank_status = 'dominant'
abundance_transient_dat[abundance_transient_dat$abundance_prop >= 0.01 & abundance_transient_dat$abundance_prop < 0.05, ]$rank_status = 'common'
abundance_transient_dat[abundance_transient_dat$abundance_prop < 0.01, ]$rank_status = 'rare'

abundance_transient_dat[c(93:95),] = NA
abundance_transient_dat[c(93:95), 3] = c('Grass.rare', 'Forb.rare', 'Legume.rare')
abundance_transient_dat[c(93:95), 4] = c('Grass.rare', 'Forb.rare', 'Legume.rare')
