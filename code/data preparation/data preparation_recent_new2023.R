### sperate family entirely for abcd
rm(list = ls())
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

source('D:/R projects/Park Grass/data preparation/PG background data.R') ### Family and Functional group 
source('D:/R projects/Park Grass/data preparation/fit_prepare_pg.R')
source('D:/R projects/Park Grass/data preparation/code/function/data collation_function.R')
all_year_since = all_year_since %>% filter(!(plot %in% c("2_1a", "2_1b", "2_1c", "2_1d")))
plot_d = unique(all_year_since$plot)
yield_PG = read.csv('D:/R projects/Park Grass/data preparation/yield_PG.csv',
                    header = T)
coln_1 = gsub('[.]', '_',colnames(yield_PG))
coln_2 = gsub('X', '',coln_1)
colnames(yield_PG) = coln_2
yield_PG = yield_PG[,-c(26,27)]

yield_PG_correct_1 = (yield_PG[105:nrow(yield_PG),]^1.662)*0.2743
yield_PG_correct_2 = rbind(yield_PG[1:104,],
                           yield_PG_correct_1)
yield_PG_correct_2$Year = yield_PG$Year
colnames(yield_PG_correct_2)[c(28:31)] = c('7a', '7b', '7c', '7d')

yield_cut1 = matrix(data = 100, ncol = length(plot_d), nrow = 10)
for (i in 1:length(plot_d)) {
  for (j in 1:10) {
    col = yield_PG_correct_2 %>% dplyr::select(plot_d[i])
    yield_cut1[j,i] = col[135+j,]
  }
  
}
colnames(yield_cut1) = plot_d[1:length(plot_d)]

yield_cut1_all = colMeans(yield_cut1)
yield_cut1_all = as.data.frame(yield_cut1_all)
yield_cut1_all$plot = rownames(yield_cut1_all)
yield_cut1_all = arrange(yield_cut1_all,
                         plot)

plot_d = sort(plot_d)
abcd_background = data.frame(plot = plot_d,
                             dim = c(rep(4,4),
                                     rep(5,4),
                                     rep(6,4),
                                     rep(0,4),
                                     rep(4,4),
                                     rep(5,4),
                                     rep(4,4),
                                     rep(5,4),
                                     rep(1,4),
                                     rep(4,4),
                                     rep(4,1),
                                     rep(1,4),
                                     rep(0,4),
                                     rep(0,4),
                                     rep(1,4),
                                     rep(2,4),
                                     rep(5,2),
                                     rep(4,4),
                                     rep(3,4),
                                     rep(4,4),
                                     rep(5,4)),
                             ph = c(6.7,
                                    5.6,
                                    4.633333333,
                                    3.633333333,
                                    5.966666667,
                                    5.966666667,
                                    4.633333333,
                                    3.466666667,
                                    6.4,
                                    5.566666667,
                                    4.666666667,
                                    3.666666667,
                                    7,
                                    6.333333333,
                                    5.1,
                                    5.066666667,
                                    6.766666667,
                                    6.333333333,
                                    5.733333333,
                                    5.666666667,
                                    6.833333333,
                                    6.566666667,
                                    6.066666667,
                                    5.866666667,
                                    6.7,
                                    6.05,
                                    4.85,
                                    4.8,
                                    6.75,
                                    6.4,
                                    5.4,
                                    5.3,
                                    7,
                                    6.6,
                                    5.733333333,
                                    5.733333333,
                                    7,
                                    6.65,
                                    6.05,
                                    4.55,
                                    3.7,
                                    6.833333333,
                                    6.033333333,
                                    5.133333333,
                                    3.933333333,
                                    6.766666667,
                                    6.066666667,
                                    5.166666667,
                                    5,
                                    6.866666667,
                                    6.466666667,
                                    5.233333333,
                                    5.066666667,
                                    6.65,
                                    6.2,
                                    5.2,
                                    5.1,
                                    6.55,
                                    5.75,
                                    5.05,
                                    3.6,
                                    6.65,
                                    5.75,
                                    6.733333333,
                                    6.033333333,
                                    5.1,
                                    4.833333333,
                                    6.8,
                                    6.25,
                                    5.15,
                                    5,
                                    6.233333333,
                                    5.733333333,
                                    4.6,
                                    3.933333333,
                                    6.014285714,
                                    5.64,
                                    4.4,
                                    3.7
                             ),
                             treat = c(
                               rep('N2PNaMg',4),rep('N3PKNaMg',4),
                               rep('N3PKNaMgSi',4),rep('Nil',4),rep('PKNaMg',4),
                               rep('N*2PKNaMg',4),rep('PKNaMg',4),
                               rep('N*1PKNaMg',4),rep('N*1',4),rep('N2KNaMg',4),
                               rep('N2KNaMg',1),
                               rep('N1',4), rep('Nil',4),rep('Nil',4),
                               rep('P',4),rep('N2P',4),rep('N1PKNaMg',2),
                               rep('PKNaMg',4),rep('PNaMg',4),rep('PKNaMg',4),
                               rep('N2PKNaMg',4)),
                             yield_cut1 = yield_cut1_all$yield_cut1_all)

abcd_background[abcd_background$plot == '18_2', ]$plot = '18_2_r'


all_year_since_plot = split(all_year_since, all_year_since$plot)

fit_pg_recent = lapply(all_year_since_plot, fit_prepa_pg, 
                       keycol = 6, fit_per = 0.3, rare_merge = T,
                       split_fg = T)
require(data.table)
sr_abcd = as.data.frame(rbindlist(lapply(fit_pg_recent, function(x){z = x$sr_1})))
abcd_background = abcd_background %>% left_join(sr_abcd, by = 'plot')

ra_abcd_meany = lapply(fit_pg_recent, function(x){z = x$ra_abcd_meany_1})
ra0_abcd_meany = lapply(fit_pg_recent, function(x){z = x$ra0_abcd_meany_1})
ra_abcd_endy = lapply(fit_pg_recent, function(x){z = x$ra_abcd_endy_1})
ra0_abcd_endy = lapply(fit_pg_recent, function(x){z = x$ra0_abcd_endy_1})
  