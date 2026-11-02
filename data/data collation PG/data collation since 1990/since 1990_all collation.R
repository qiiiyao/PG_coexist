setwd("D:/R projects/Park Grass")

plo10 = read.csv("data collation PG/data collation since 1990/origin/10abcd.csv", header = T)
N1_Nstar1 = read.csv('data collation PG/data collation since 1990/N_Nstar/N1_Nstar1.csv', header = T)
nil = read.csv('data collation PG/data collation since 1990/origin/nil2_3_12.csv', header = T)
P = read.csv('data collation PG/data collation since 1990/origin/P4_1.csv', header = T)
PKNaMg = read.csv('data collation PG/data collation since 1990/origin/PKNaMg7_9 1_14 1_15.csv', header = T)
plot6_16 = read.csv('data collation PG/data collation since 1990/N_Nstar/plot 6_16.csv', header = T)
plot4_2_18_11_1_11_2 = read.csv('data collation PG/data collation since 1990/4_2 18 11_1 11_2.csv', header = T)
PNaMg = read.csv('data collation PG/data collation since 1990/origin/PNaMg8.csv', header = T)
K =  read.csv('data collation PG/data collation since 1990/origin/2_1abcd.csv', header = T)
before1990_cleared_com_ordered = read.csv('data collation PG/data collation before 1990/before1990_cleared.csv', header = T)

spe_10 = plo10$species

spe_ann_10 = data.frame()

library('stringr')

for (i in 1:length(spe_10)) {
  spe_i  = unlist(strsplit(spe_10[i], ' '))
  spe_ann_10 = rbind(spe_ann_10,c(spe_10[i],paste(str_extract(spe_i[1], "^.{3}"), 
                                                  str_extract(spe_i[2], "^.{3}"),
                                                  sep = '.')))
  
}

plo10 = cbind(plo10[,1:2], species = spe_ann_10$X.Ach.mil., 
              plo10[,3:ncol(plo10)])

setdiff(spe_ann_10$X.Ach.mil., colnames(before1990_cleared_com_ordered[,5:ncol(before1990_cleared_com_ordered)]))  

plo10[plo10$species == 'Rub.sp.',][,3] = 'Rub.sp'

setdiff(unique(plo10$species), colnames(before1990_cleared_com_ordered[,5:ncol(before1990_cleared_com_ordered)]))

plo10 = plo10[,-4]

since_1991 = rbind(N1_Nstar1, nil, P,K,
                   PKNaMg, plot4_2_18_11_1_11_2,
                   plot6_16, PNaMg, plo10)

since_1991 = since_1991[!(since_1991$species == 'Que.rob'),]
spe_all_1991 = unique(since_1991$species)
y_all_1991 = unique(since_1991$year)
plo_all_1991 = unique(since_1991$plot)
plo_all_1991 = sort(plo_all_1991)

spe_allinall = colnames(before1990_cleared_com_ordered[,5:ncol(before1990_cleared_com_ordered)])
library('tidyr')
since_1991_y = split(since_1991, since_1991$year)
since_1991_1 = data.frame()
for (i in 1:length(y_all_1991)) {
  
  since_1991_i = since_1991_y[[paste(y_all_1991[i])]] %>%
    complete(plot, species = spe_allinall,
             fill = list(year = as.integer(paste(y_all_1991[i])), rep1.gm = 0, rep2.gm = 0, rep3.gm = 0,
                         rep4.gm = 0, rep5.gm = 0, rep6.gm = 0 )) %>%
    as.data.frame()
  since_1991_1 = rbind(since_1991_1, since_1991_i)
  
  
}

setdiff(unique(since_1991_1$species), spe_allinall)

since_1991_1 = since_1991_1[,-3]

since_1991_1_y = split(since_1991_1, since_1991_1$year)

library('dplyr')

since_1991_2_all = data.frame()
since_1991_2_no = data.frame()
for ( i in 1:length(plo_all_1991)) {
  for (j in 1:length(y_all_1991)){ 
    
    new_i = since_1991_1_y[[paste(y_all_1991[j])]] %>% filter(plot %in% plo_all_1991[i])
    if (nrow(new_i) > 0){
      new_i = cbind(t(new_i[, 1])[, 1:6],
                    t(new_i[, 3])[, 1:6],
                    c(1:6),
                    t(new_i[,4:9]))
      colnames(new_i) = c('plot', 'year', 'rep', spe_allinall)
      new_i = data.frame(new_i)
      since_1991_2_all = rbind(since_1991_2_all, new_i)
    } 
    else {
      new_j = t(cbind(rep(NA, 95)))
      colnames(new_j) = c('plot', 'year', rep, spe_allinall)
      new_j = data.frame(new_j)
      since_1991_2_no = rbind(since_1991_2_no, new_j)
    }
  }
}


###merge 1991and before1990
setdiff(colnames(before1990_cleared_com_ordered[,5:96]), colnames(since_1991_2_all[,4:95]))
all_year_all = rbind(before1990_cleared_com_ordered[,-1], since_1991_2_all)
for (i in 4:ncol(all_year_all)) {
  all_year_all[,i] = as.numeric(all_year_all[,i])
}

write.csv(all_year_all, 'data collation PG/data collation before 1990/all_year_all_new.csv') ### include 10abcd and 2_1 abcd


### read data
all_year = read.csv('data collation PG/data collation before 1990/all_year_all_new.csv', header = T)

all_year_m = all_year %>%
  group_by(plot, year, rep) %>%
  summarise_at(colnames(all_year)[5:ncol(all_year)], sum)
sort(unique(all_year_m$year))

## convert unit keeping consistency for both two data series 
# 1t/ha = 12.5g/0.125m2 for before 1991 compare to 1g/0.125m2 for since 1991
all_year_m[all_year_m$year %in% c(1862:1976),][,4:ncol(all_year_m)] = all_year_m[all_year_m$year %in% c(1862:1976),][,4:ncol(all_year_m)]*12.5

### fit for long time series
all_year_ul = cbind(all_year_m[,1:3], 
                    fakeplot_u = rep(NA, nrow(all_year_m)), 
                    fakeplot_l = rep(NA, nrow(all_year_m)),
                    all_year_m[,4:ncol(all_year_m)])

all_year_ul[all_year_ul$plot == '18_1d',][,1] = '18d'
all_year_ul[all_year_ul$plot == '18_1a',][,1] = '18a'
all_year_ul[all_year_ul$plot == '18_1b',][,1] = '18b'
all_year_ul[all_year_ul$plot == '18_1c',][,1] = '18c'

sort(unique(all_year_ul$plot))
library('dplyr')
library('stringr')

# #fake plot name for fit
all_year_ul[all_year_ul$plot == '1',][,4] = '1_ulimed'# #N1
all_year_ul[all_year_ul$plot == '1U',][,4] = '1_ulimed'
all_year_ul[all_year_ul$plot == '1d',][,4] = '1_ulimed'

all_year_ul[all_year_ul$plot == '1',][,5] = '1_limed'# #N1
all_year_ul[all_year_ul$plot == '1L',][,5] = '1_limed'
all_year_ul[all_year_ul$plot == '1b',][,5] = '1_limed'

all_year_ul[all_year_ul$plot == '15',][4,4] = '15_ulimed'# #4 for since 1876 fit
all_year_ul[all_year_ul$plot == '15U',][,4] = '15_ulimed'
all_year_ul[all_year_ul$plot == '15d',][,4] = '15_ulimed'

all_year_ul[all_year_ul$plot == '15',][4,5] = '15_limed'# #4 for since 1876 fit
all_year_ul[all_year_ul$plot == '15L',][,5] = '15_limed'
all_year_ul[all_year_ul$plot == '15b',][,5] = '15_limed'

all_year_ul[all_year_ul$plot == '9',][,4] = '9_ulimed'
all_year_ul[all_year_ul$plot == '9U',][,4] = '9_ulimed'
all_year_ul[all_year_ul$plot == '9d',][,4] = '9_ulimed'
all_year_ul[all_year_ul$plot == '9_2d',][,4] = '9_ulimed' # #since 1990, 9_1 for the PKNaMg

all_year_ul[all_year_ul$plot == '9',][,5] = '9_limed'
all_year_ul[all_year_ul$plot == '9L',][,5] = '9_limed'
all_year_ul[all_year_ul$plot == '9c',][,5] = '9_limed'
all_year_ul[all_year_ul$plot == '9_2c',][,5] = '9_limed' # #since 1990, 9_1 for the PKNaMg

all_year_ul[all_year_ul$plot == '18',][c(4,5),4] = '18_ulimed'# #c(1,5) since 1905 fit
all_year_ul[all_year_ul$plot == '18_1',][,4] = '18_ulimed'
all_year_ul[all_year_ul$plot == '18d',][,4] = '18_ulimed'

all_year_ul[all_year_ul$plot == '18',][c(4,5),5] = '18_limed'# #c(1,5) since 1905 fit
all_year_ul[all_year_ul$plot == '18_3',][,5] = '18_limed'
all_year_ul[all_year_ul$plot == '18b',][,5] = '18_limed'

all_year_ul[all_year_ul$plot == '18_2',][,4] = '18_2' # #since 1905 fit

all_year_ul[all_year_ul$plot == '11_1U',][,4] = '11_1_ulimed'
all_year_ul[all_year_ul$plot == '11_1d',][,4] = '11_1_ulimed'

all_year_ul[all_year_ul$plot == '11_1L',][,5] = '11_1_limed'
all_year_ul[all_year_ul$plot == '11_1c',][,5] = '11_1_limed'

all_year_ul[all_year_ul$plot == '11_2U',][,4] = '11_2_ulimed'
all_year_ul[all_year_ul$plot == '11_2d',][,4] = '11_2_ulimed'

all_year_ul[all_year_ul$plot == '11_2L',][,5] = '11_2_limed'
all_year_ul[all_year_ul$plot == '11_2c',][,5] = '11_2_limed'

all_year_ul[all_year_ul$plot == '12',][,4] = '12_ulimed'
all_year_ul[all_year_ul$plot == '12d',][,4] = '12_ulimed'

all_year_ul[all_year_ul$plot == '12',][,5] = '12_limed'
all_year_ul[all_year_ul$plot == '12c',][,5] = '12_limed'

all_year_ul[all_year_ul$plot == '16',][,4] = '16_ulimed'
all_year_ul[all_year_ul$plot == '16U',][,4] = '16_ulimed'
all_year_ul[all_year_ul$plot == '16d',][,4] = '16_ulimed'

all_year_ul[all_year_ul$plot == '16',][,5] = '16_limed'
all_year_ul[all_year_ul$plot == '16L',][,5] = '16_limed'
all_year_ul[all_year_ul$plot == '16a',][,5] = '16_limed'

all_year_ul[all_year_ul$plot == '17',][,4] = '17_ulimed'
all_year_ul[all_year_ul$plot == '17U',][,4] = '17_ulimed'
all_year_ul[all_year_ul$plot == '17d',][,4] = '17_ulimed'

all_year_ul[all_year_ul$plot == '17',][,5] = '17_limed'
all_year_ul[all_year_ul$plot == '17L',][,5] = '17_limed'
all_year_ul[all_year_ul$plot == '17b',][,5] = '17_limed'

all_year_ul[all_year_ul$plot == '2',][,4] = '2_ulimed'
all_year_ul[all_year_ul$plot == '2U',][,4] = '2_ulimed'
all_year_ul[all_year_ul$plot == '2_2d',][,4] = '2_ulimed'

all_year_ul[all_year_ul$plot == '2',][,5] = '2_limed'
all_year_ul[all_year_ul$plot == '2L',][,5] = '2_limed'
all_year_ul[all_year_ul$plot == '2_2a',][,5] = '2_limed'

all_year_ul[all_year_ul$plot == '3',][,4] = '3_ulimed'
all_year_ul[all_year_ul$plot == '3U',][,4] = '3_ulimed'
all_year_ul[all_year_ul$plot == '3d',][,4] = '3_ulimed'

all_year_ul[all_year_ul$plot == '3',][,5] = '3_limed'
all_year_ul[all_year_ul$plot == '3L',][,5] = '3_limed'
all_year_ul[all_year_ul$plot == '3b',][,5] = '3_limed'

all_year_ul[all_year_ul$plot == '4_1',][,4] = '4_1_ulimed'
all_year_ul[all_year_ul$plot == '4_1U',][,4] = '4_1_ulimed'
all_year_ul[all_year_ul$plot == '4_1d',][,4] = '4_1_ulimed'

all_year_ul[all_year_ul$plot == '4_1',][,5] = '4_1_limed'
all_year_ul[all_year_ul$plot == '4_1L',][,5] = '4_1_limed'
all_year_ul[all_year_ul$plot == '4_1b',][,5] = '4_1_limed'

all_year_ul[all_year_ul$plot == '4_2',][,4] = '4_2_ulimed'
all_year_ul[all_year_ul$plot == '4_2U',][,4] = '4_2_ulimed'
all_year_ul[all_year_ul$plot == '4_2d',][,4] = '4_2_ulimed'

all_year_ul[all_year_ul$plot == '4_2',][,5] = '4_2_limed'
all_year_ul[all_year_ul$plot == '4_2L',][,5] = '4_2_limed'
all_year_ul[all_year_ul$plot == '4_2c',][,5] = '4_2_limed'

all_year_ul[all_year_ul$plot == '7',][,4] = '7_ulimed'
all_year_ul[all_year_ul$plot == '7U',][,4] = '7_ulimed'
all_year_ul[all_year_ul$plot == '7d',][,4] = '7_ulimed'

all_year_ul[all_year_ul$plot == '7',][,5] = '7_limed'
all_year_ul[all_year_ul$plot == '7L',][,5] = '7_limed'
all_year_ul[all_year_ul$plot == '7b',][,5] = '7_limed'

all_year_ul[all_year_ul$plot == '8',][,4] = '8_ulimed'
all_year_ul[all_year_ul$plot == '8U',][,4] = '8_ulimed'
all_year_ul[all_year_ul$plot == '8d',][,4] = '8_ulimed'

all_year_ul[all_year_ul$plot == '8',][,5] = '8_limed'
all_year_ul[all_year_ul$plot == '8L',][,5] = '8_limed'
all_year_ul[all_year_ul$plot == '8b',][,5] = '8_limed'

all_year_ul[all_year_ul$plot == '14',][,4] = '14_ulimed'
all_year_ul[all_year_ul$plot == '14U',][,4] = '14_ulimed'
all_year_ul[all_year_ul$plot == '14_2d',][,4] = '14_ulimed'

all_year_ul[all_year_ul$plot == '14',][,5] = '14_limed'
all_year_ul[all_year_ul$plot == '14L',][,5] = '14_limed'
all_year_ul[all_year_ul$plot == '14_2b',][,5] = '14_limed'

all_year_ul[all_year_ul$plot == '10',][,4] = '10_ulimed'
all_year_ul[all_year_ul$plot == '10U',][,4] = '10_ulimed'
all_year_ul[all_year_ul$plot == '10d',][,4] = '10_ulimed'

all_year_ul[all_year_ul$plot == '10',][,5] = '10_limed'
all_year_ul[all_year_ul$plot == '10L',][,5] = '10_limed'
all_year_ul[all_year_ul$plot == '10c',][,5] = '10_limed'

write.csv(all_year_ul, 'all_year_ul.csv')


