### sperate family entirely for longul
#rm(list = ls())
setwd("D:/R projects/Park Grass/data preparation")
all_year_ul = read.csv("all_year_ul.csv", header = T)
all_year_ul = all_year_ul[,-1]
d1 = all_year_ul[,c(1:5)]
d2 = all_year_ul[,c(6:ncol(all_year_ul))]
d3 = 8*d2
all_year_ul = cbind(d1,d3)
#sort(unique(all_year_ul$year))

source('D:/R projects/Park Grass/data preparation/PG background data.R') ### Family and Functional group 
source('D:/R projects/Park Grass/data preparation/fit_prepare_pg.R')
source('D:/R projects/Park Grass/data preparation/code/function/data collation_function.R')

#### long unlimed
longu_p = na.omit(unique(all_year_ul$fakeplot_u))
longu_background = data.frame(plot = longu_p,
                        treat = c(
                                'N1',
                                'N2PNaMg',
                                'N3PKNaMg',
                                'N3PKNaMgSi',
                                'nil',
                                'N*2PKNaMg',
                                'PKNaMg',
                                'N*1PKNaMg',
                                'N*1',
                                'N2KNaMg',
                                'N2KNaMg',
                                'nil',
                                'nil',
                                'P',
                                'N2P',
                                'PKNaMg',
                                'PNaMg',
                                'N2PKNaMg'),
                              dim = c(
                                1,4,5,6,0,5,4,
                                5,1,4,4,0,0,1,
                                2,4,3,5
                              ),
                              ph = c(
                                4.177777778,
                                3.875,
                                3.65,
                                3.7625,
                                5.177777778,
                                5.925,
                                5.028571429,
                                5.414285714,
                                5.75,
                                4.128571429,
                                6.75,
                                5.2375,
                                5.2,
                                5.242857143,
                                3.842857143,
                                4.9625,
                                5.2,
                                3.8875),
                              yield_cut1 = c(
                                1.66,
                                2.70,
                                4.05,
                                4.84,
                                1.39,
                                4.82,
                                2.51,
                                3.62,
                                2.19,
                                1.77,
                                2.55,
                                1.54,
                                1.18,
                                1.62,
                                2.05,
                                2.71,
                                1.96,
                                3.80
                              ))

longu_background[longu_background$plot == '18_2', ]$plot = '18_2_ul'

all_year_u_plot = split(all_year_ul, all_year_ul$fakeplot_u)

fit_pg_longu = lapply(all_year_u_plot, fit_prepa_pg, 
                       keycol = 6, fit_per = 0.1, rare_merge = T,
                       split_fg = T)
require(data.table)
sr_longu = as.data.frame(rbindlist(lapply(fit_pg_longu, function(x){z = x$sr_1})))
longu_background = longu_background %>% left_join(sr_longu, by = 'plot')

ra_longu_meany = lapply(fit_pg_longu, function(x){z = x$ra_abcd_meany_1})
ra0_longu_meany = lapply(fit_pg_longu, function(x){z = x$ra0_abcd_meany_1})
ra_longu_endy = lapply(fit_pg_longu, function(x){z = x$ra_abcd_endy_1})
ra0_longu_endy = lapply(fit_pg_longu, function(x){z = x$ra0_abcd_endy_1})


### long limed
longl_p = na.omit(unique(all_year_ul$fakeplot_l))
longl_background = data.frame(plot = longl_p,
                              treat = c(
                                'N1',
                                'N2PNaMg',
                                'N3PKNaMg',
                                'N3PKNaMgSi',
                                'nil',
                                'N*2PKNaMg',
                                'PKNaMg',
                                'N*1PKNaMg',
                                'N*1',
                                'N2KNaMg',
                                'nil',
                                'nil',
                                'P',
                                'N2P',
                                'PKNaMg',
                                'PNaMg',
                                'N2PKNaMg'),
                              dim = c(
                                1,4,5,6,0,5,4,
                                5,1,4,0,0,1,
                                2,4,3,5
                              ),
                              ph = c(
                                6.0854 ,
                                4.7244,
                                4.4950,
                                4.5953,
                                5.1000,
                                6.4846,
                                6.1258,
                                6.8200,
                                6.4846,
                                6.0150,
                                6.9579,
                                6.3431,
                                6.2750,
                                4.7600,
                                6.1538,
                                6.3200,
                                4.6422
                              ),
                              yield_cut1 = c(
                                2.14,
                                3.49,
                                5.22,
                                5.57,
                                NA,
                                4.82,
                                3.09,
                                3.89,
                                2.34,
                                2.44,
                                1.80,
                                1.43,
                                1.69,
                                2.81,
                                3.55,
                                1.85,
                                4.57))

all_year_l_plot = split(all_year_ul, all_year_ul$fakeplot_l)

fit_pg_longl = lapply(all_year_l_plot, fit_prepa_pg, 
                      keycol = 6, fit_per = 0.3, rare_merge = T,
                      split_fg = T)
require(data.table)
sr_longl = as.data.frame(rbindlist(lapply(fit_pg_longl, function(x){z = x$sr_1})))
longl_background = longl_background %>% left_join(sr_longl, by = 'plot')

ra_longl_meany = lapply(fit_pg_longl, function(x){z = x$ra_abcd_meany_1})
ra0_longl_meany = lapply(fit_pg_longl, function(x){z = x$ra0_abcd_meany_1})
ra_longl_endy = lapply(fit_pg_longl, function(x){z = x$ra_abcd_endy_1})
ra0_longl_endy = lapply(fit_pg_longl, function(x){z = x$ra0_abcd_endy_1})

