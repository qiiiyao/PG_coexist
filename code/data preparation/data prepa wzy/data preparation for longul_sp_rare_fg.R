### fast start for longu fit
# setwd("F:/Park Grass/data preparation")
setwd("D:/R projects/Park_grass_new_clear/code/data preparation/data prepa wzy")
all_year_ul = read.csv("all_year_ul.csv", header = T)
all_year_ul = all_year_ul[,-1]
d1 = all_year_ul[,c(1:5)]
d2 = all_year_ul[,c(6:ncol(all_year_ul))]
d3 = 8*d2
all_year_ul = cbind(d1,d3)
#sort(unique(all_year_ul$year))

### species filter
## long unlimed
source('PG background data.R') ### Family and Functional group 

library('dplyr')
thirtyperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp_sum)-nrow(plo_sp_sum)*0.3
}

fortyperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp_sum)-nrow(plo_sp_sum)*0.4
}

halfperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp_sum)-nrow(plo_sp_sum)*0.5
}

seventyperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp_sum)-nrow(plo_sp_sum)*0.7
}

allZeroes = function(col) {
  sum(col == 0) != nrow(plo_sp)
}

allZeroes_rec = function(col) {
  sum(col == 0) != nrow(plo_sp_recent)
}

allZeroes_sum = function(col) {
  sum(col == 0) != nrow(plo_sp_sum)
}

all_longu_sp = list()
all0_longu_sp = list() ## get the just no zero data
longu_p = na.omit(unique(all_year_ul$fakeplot_u))
sr_longu = data.frame()

for (i in 1:length(longu_p)) {
  # i = 6
  plo_sp_all = all_year_ul %>%
    filter(fakeplot_u == longu_p[i])
  plo_sp_all = arrange(plo_sp_all,
                       plo_sp_all$rep,
                       plo_sp_all$year,
                       plo_sp_all$plot)
  plo_sp_all_sum = plo_sp_all %>%  
    group_by(plot, year) %>%
    summarise_at(colnames(plo_sp_all)[6:ncol(plo_sp_all)], mean)
  
  plo_sp_all_sum = arrange(plo_sp_all_sum,
                           plo_sp_all_sum$year,
                           plo_sp_all_sum$plot)
  
  plo_sp_all_sum = cbind(plo_sp_all_sum[,c(1:2)],
                         plo_sp_all[1:nrow(plo_sp_all_sum),3:5],
                         plo_sp_all_sum[,3:ncol(plo_sp_all_sum)])
  
  plo_sp_all_recent = plo_sp_all %>% filter(year %in% c(1991:2000))
  plo_sp_recent = plo_sp_all_recent[,c(6:ncol(plo_sp_all_recent))]
  plo_sp = plo_sp_all[,c(6:ncol(plo_sp_all))]
  plo_sp_sum = plo_sp_all_sum[,c(6:ncol(plo_sp_all_sum))]
  #plo_sp = data.frame(rep(NA,nrow(plo_sp)))
  
  plo_sp_end = data.frame(plo_sp)
  plo_sp_sum_end = data.frame(plo_sp_sum)
  
  plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end,
                                                        2,
                                                        halfperZeroes)])
  if (longu_p[i] %in% c('1_ulimed','18_ulimed', '11_1_ulimed', '9_ulimed',
                        '10_ulimed')){
    plo_sp_end_count = select(plo_sp_sum_end, colnames(plo_sp_end_count_1))
    plo_sp_all = data.frame(plo_sp_all_sum)
    plo_sp_end = data.frame(plo_sp_sum)
    plo_sp_0count = data.frame(plo_sp_sum[,apply(plo_sp_sum, 2, allZeroes_sum)])
  } else {
    plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
    plo_sp_0count = data.frame(plo_sp[,apply(plo_sp, 2, allZeroes)])
  }
  
  all0_longu_sp[[i]] = cbind(plo_sp_all[,c(1:4)], plo_sp_0count)
  
  plo_sp_recent_0count = data.frame(plo_sp_recent[,apply(plo_sp_recent,
                                                         2,
                                                         allZeroes_rec)])
  sr_recent = ncol(plo_sp_recent_0count)
  sp_recent = paste(colnames(plo_sp_recent_0count), collapse = ',')
  sr_all = ncol(plo_sp_0count)
  fit_all = paste(colnames(plo_sp_0count), collapse = ',')
  
  sr_fit = ncol(plo_sp_end_count)
  fit_sp = paste(colnames(plo_sp_end_count), collapse = ',')
  bio_fit = sum(plo_sp_end_count)
  
  sr_rare = sr_all-sr_fit
  fit_rare = paste(colnames(plo_sp_0count)[!(colnames(plo_sp_0count) %in% colnames(plo_sp_end_count))],
                   collapse = ',')
  bio_rare = sum(plo_sp_0count)-bio_fit
  rare_propotion = (bio_rare/(bio_fit+bio_rare))
  filter = 0.5
  if (sr_fit < 10 & longu_p[i] %in% c('1_ulimed')) {
    plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end,
                                                          2,
                                                          fortyperZeroes)]) # 40% 
    plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
    filter = 0.4
  } 
  
  if (sr_fit < 10 & longu_p[i] %in% c('4_2_ulimed',
                                      '11_2_ulimed')) {
    plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end,
                                                          2,
                                                          thirtyperZeroes)]) # 30% 
    plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
    filter = 0.3
  } else if (sr_fit > 20 & rare_propotion < 0.05) {
    plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end,
                                                          2,
                                                          seventyperZeroes)]) # 70% 
    plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
    filter = 0.7
  } 
  
  sr_fit = ncol(plo_sp_end_count)
  fit_sp = paste(colnames(plo_sp_end_count), collapse = ',')
  bio_fit = sum(plo_sp_end_count)
  
  sr_rare = sr_all-sr_fit
  fit_rare = paste(colnames(plo_sp_0count)[!(colnames(plo_sp_0count) %in% colnames(plo_sp_end_count))],
                   collapse = ',')
  bio_rare = sum(plo_sp_0count)-bio_fit
  rare_propotion = (bio_rare/(bio_fit+bio_rare))
  sr_1 = data.frame(plot = longu_p[i], sr_recent = sr_recent,
                    sp_recent = sp_recent, sr_all = sr_all,
                    fit_sp = fit_sp, fit_rare = fit_rare,
                    sr_fit = sr_fit, sr_rare = sr_rare,
                    bio_fit = bio_fit, bio_rare = bio_rare,
                    rare_propotion = rare_propotion,
                    filter = filter)
  
  sr_longu = rbind(sr_longu, sr_1)
  
  if (ncol(plo_sp_end_count) < 2) {# if just one rare species
    plo_sp_end_rare = apply(select(plo_sp_end, setdiff(colnames(plo_sp_end),
                                                       'Hol.lan')),
                            1,sum,na.rm=T)
    colnames(plo_sp_end_count) = 'Hol.lan'
    all_longu_sp[[i]] = cbind(plo_sp_all[,c(1:4)],
                              plo_sp_end_count,
                              Grass.rare = plo_sp_end_rare)
    
  } else if (sum(apply(select(plo_sp_end,
                              setdiff(colnames(plo_sp_end),
                                      colnames(plo_sp_end_count))),
                       1,sum,na.rm=T)) == 0)  { # if no rare species
    all_longu_sp[[i]] = cbind(plo_sp_all[,c(1:4)],
                              plo_sp_end_count)} 
  else { # if more than one rare species
    rare_name = setdiff(colnames(plo_sp_end),
                        colnames(plo_sp_end_count))
    Grass_rare_name = rare_name[rare_name %in% Grass]
    Forb_rare_name = rare_name[rare_name %in% Forb]
    Legume_rare_name = rare_name[rare_name %in% Legume]
    eff_sample_num = nrow(plo_sp_end) * 0.3 # using the stable data point
                                            # proportion
    
    # Are Grass rares meet the fit condition? 
    if (length(Grass_rare_name) > 0) {
      Grass_rare_1 = rowSums(select(plo_sp_end, Grass_rare_name))
      positive_num = length(Grass_rare_1[Grass_rare_1 > 0])
      
      if (positive_num < eff_sample_num) {
        all_end_1 = cbind(plo_sp_all[,c(1:4)],
                          plo_sp_end_count)
      } else {
        all_end_1 = cbind(plo_sp_all[,c(1:4)],
                          plo_sp_end_count,
                          Grass.rare = Grass_rare_1)
      } 
    } else {
      all_end_1 = cbind(plo_sp_all[,c(1:4)],
                        plo_sp_end_count)
    }
    
    # Are Forb rares meet the fit condition? 
    if (length(Forb_rare_name) > 0) {
      Forb_rare_1 = rowSums(select(plo_sp_end, Forb_rare_name))
      positive_num = length(Forb_rare_1[Forb_rare_1 > 0])
      
      if (positive_num < eff_sample_num) {
        all_end_2 = all_end_1
      } else {
        all_end_2 = cbind(all_end_1,
                          Forb.rare = Forb_rare_1)
      } 
    } else {
      all_end_2 = all_end_1
    }
    
    # Are Legume rares meet the fit condition? 
    if (length(Legume_rare_name) > 0) {
      Legume_rare_1 = rowSums(select(plo_sp_end, Legume_rare_name))
      positive_num = length(Legume_rare_1[Legume_rare_1 > 0])
      
      if (positive_num < eff_sample_num) {
        all_end_3 = all_end_2
      } else {
        all_end_3 = cbind(all_end_2,
                          Legume.rare = Legume_rare_1)
      } 
    } else {
      all_end_3 = all_end_2
    }
    
    # Output the result: all_end_3      
    all_longu_sp[[i]] = all_end_3
  }
  
  
}

# delete the zero data
for (i in 1:length(longu_p)) {
  if (sum(all_longu_sp[[i]][,ncol(all_longu_sp[[i]])]) == 0){
    
    all_longu_sp[[i]] = all_longu_sp[[i]][,-ncol(all_longu_sp[[i]])]
    
  }
}

# export the background data

## calculate the sp's RA for each plot
ra_longu_endy = list()
ra_longu_meany = list()
for (i in c(1:length(all_longu_sp))) {
  # i = 1
  plo_abs = all_longu_sp[[i]]
  plo_abs[plo_abs == 0] = 0.01
  plo_ra = cbind(plo_abs[,1:4], plo_abs[,5:ncol(plo_abs)]/rowSums(plo_abs[,5:ncol(plo_abs)]))
  plo_ra_y = plo_ra %>% group_by(fakeplot_u, year) %>% summarise_at(vars(colnames(plo_abs)[5]:colnames(plo_abs)[ncol(plo_abs)]), mean, na.rm = T)
  year = sort(plo_ra_y$year)
  ra_longu_endy[[i]] = plo_ra_y %>% filter(year == year[length(year)])
  ra_longu_meany[[i]] = cbind(plo_ra_y[1,1], t(data.frame(colMeans(plo_ra_y[,3:ncol(plo_ra_y)]))))
}

## calculate the sp's biomass for each plot
ab_longu_endy = list()
ab_longu_meany = list()
for (i in c(1:length(all_longu_sp))) {
  plo_ab = all_longu_sp[[i]]
  plo_ab[plo_ab == 0] = 0.01
  plo_ab_y = plo_ab %>% group_by(fakeplot_u, year) %>% summarise_at(vars(colnames(plo_ab)[5]:colnames(plo_ab)[ncol(plo_ab)]), mean, na.rm = T)
  year = sort(plo_ab_y$year)
  ab_longu_endy[[i]] = plo_ab_y %>% filter(year == year[length(year)])
  ab_longu_meany[[i]] = cbind(plo_ab_y[1,1], t(data.frame(colMeans(plo_ab_y[,3:ncol(plo_ab_y)]))))
}

### no rare 
ra0_longu_endy = list()
ra0_longu_meany = list()
for (i in c(1:length(all_longu_sp))) {
  plo_abs = all0_longu_sp[[i]]
  plo_abs[plo_abs == 0] = 0.01
  plo_ra = cbind(plo_abs[,1:4], plo_abs[,5:ncol(plo_abs)]/rowSums(plo_abs[,5:ncol(plo_abs)]))
  plo_ra_y = plo_ra %>% group_by(fakeplot_u, year) %>% summarise_at(vars(colnames(plo_abs)[5]:colnames(plo_abs)[ncol(plo_abs)]), mean, na.rm = T)
  year = sort(plo_ra_y$year)
  ra0_longu_endy[[i]] = plo_ra_y %>% filter(year == year[length(year)])
  ra0_longu_meany[[i]] = cbind(plo_ra_y[1,1], t(data.frame(colMeans(plo_ra_y[,3:ncol(plo_ra_y)]))))
}

## calculate the sp's biomass for each plot
ab0_longu_endy = list()
ab0_longu_meany = list()
for (i in c(1:length(all_longu_sp))) {
  plo_ab = all0_longu_sp[[i]]
  plo_ab[plo_ab == 0] = 0.01
  plo_ab_y = plo_ab %>% group_by(fakeplot_u, year) %>% summarise_at(vars(colnames(plo_ab)[5]:colnames(plo_ab)[ncol(plo_ab)]), mean, na.rm = T)
  year = sort(plo_ab_y$year)
  ab0_longu_endy[[i]] = plo_ab_y %>% filter(year == year[length(year)])
  ab0_longu_meany[[i]] = cbind(plo_ab_y[1,1], t(data.frame(colMeans(plo_ab_y[,3:ncol(plo_ab_y)]))))
}


longu_background = data.frame(sr_longu,
                              treat = c(
                                'N1',
                                'N2PNaMg',
                                'N3PKNaMg',
                                'N3PKNaMgSi',
                                'nil',
                                'FYM/PM',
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
                                1,4,5,6,0,'unknown', 5,4,
                                5,1,4,4,0,0,1,
                                2,4,3,5
                              ),
                              ph = c(
                                4.177777778,
                                3.875,
                                3.65,
                                3.7625,
                                5.177777778,
                                4.9076,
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
                                'unknown',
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
#saveRDS(longu_background, 'longu_background_fym.RDS')

## long limed
library('dplyr')

all_longl_sp = list()
all0_longl_sp = list()
longl_p = na.omit(unique(all_year_ul$fakeplot_l))
sr_longl = data.frame()
for (i in 1:length(longl_p)) {
  #i = 1
  plo_sp_all = all_year_ul %>%
    filter(fakeplot_l == longl_p[i])
  
  plo_sp_all_sum = plo_sp_all %>%  
    group_by(plot, year) %>%
    summarise_at(colnames(plo_sp_all)[6:ncol(plo_sp_all)], sum)
  
  plo_sp = plo_sp_all[,c(6:ncol(plo_sp_all))]
  plo_sp_all_recent = plo_sp_all %>% filter(year %in% c(1991:2000))
  plo_sp_recent = plo_sp_all_recent[,c(6:ncol(plo_sp_all_recent))]
  plo_sp_sum = plo_sp_all_sum[,c(3:ncol(plo_sp_all_sum))]
  
  plo_sp_end = data.frame(plo_sp)
  plo_sp_sum_end = data.frame(plo_sp_sum)
  
  plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end, 2, halfperZeroes)])
  plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
  
  plo_sp_0count = data.frame(plo_sp[,apply(plo_sp, 2, allZeroes)])
  plo_sp_recent_0count = data.frame(plo_sp_recent[,apply(plo_sp_recent, 2, allZeroes_rec)])
  
  all0_longl_sp[[i]] = cbind(plo_sp_all[,c(1:5)], plo_sp_0count)
  
  sr_recent = ncol(plo_sp_recent_0count)
  sp_recent = paste(colnames(plo_sp_recent_0count), collapse = ',')
  
  sr_all = ncol(plo_sp_0count)
  fit_all = paste(colnames(plo_sp_0count), collapse = ',')
  
  sr_fit = ncol(plo_sp_end_count)
  fit_sp = paste(colnames(plo_sp_end_count), collapse = ',')
  bio_fit = sum(plo_sp_end_count)
  
  sr_rare = sr_all-sr_fit
  fit_rare = paste(colnames(plo_sp_0count)[!(colnames(plo_sp_0count) %in% colnames(plo_sp_end_count))],
                   collapse = ',')
  bio_rare = sum(plo_sp_0count)-bio_fit
  rare_propotion = (bio_rare/(bio_fit+bio_rare))
  filter = 0.5
  if (sr_fit < 10 & longl_p[i] != '4_2_limed') {
    plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end,
                                                          2,
                                                          thirtyperZeroes)]) # 30% 
    plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
    filter = 0.3
  } else if (sr_fit > 20 & rare_propotion < 0.05) {
    plo_sp_end_count_1 = data.frame(plo_sp_sum_end[,apply(plo_sp_sum_end,
                                                          2,
                                                          seventyperZeroes)]) # 70% 
    plo_sp_end_count = select(plo_sp_end, colnames(plo_sp_end_count_1))
    filter = 0.7
  }
  
  sr_fit = ncol(plo_sp_end_count)
  fit_sp = paste(colnames(plo_sp_end_count), collapse = ',')
  bio_fit = sum(plo_sp_end_count)
  
  sr_rare = sr_all-sr_fit
  fit_rare = paste(colnames(plo_sp_0count)[!(colnames(plo_sp_0count) %in% colnames(plo_sp_end_count))],
                   collapse = ',')
  bio_rare = sum(plo_sp_0count)-bio_fit
  rare_propotion = (bio_rare/(bio_fit+bio_rare))
  sr_1 = data.frame(plot = longl_p[i], sr_recent = sr_recent,
                    sp_recent = sp_recent,
                    sr_all = sr_all,
                    fit_sp = fit_sp, fit_rare = fit_rare,
                    sr_fit = sr_fit, sr_rare = sr_rare,
                    bio_fit = bio_fit, bio_rare = bio_rare,
                    rare_propotion = rare_propotion,
                    filter = filter)
  
  sr_longl = rbind(sr_longl, sr_1)
  
  if (ncol(plo_sp_end_count) < 2) {
    plo_sp_end_rare = apply(select(plo_sp_end, setdiff(colnames(plo_sp_end),
                                                       'Hol.lan')),
                            1,sum,na.rm=T)
    colnames(plo_sp_end_count) = 'Hol.lan'
    all_longl_sp[[i]] = cbind(plo_sp_all[,c(1:5)],
                              plo_sp_end_count,
                              rare = plo_sp_end_rare)
    
  } else if (sum(apply(select(plo_sp_end,
                              setdiff(colnames(plo_sp_end),
                                      colnames(plo_sp_end_count))),
                       1,sum,na.rm=T)) == 0)  { 
    all_longl_sp[[i]] = cbind(plo_sp_all[,c(1:5)],
                              plo_sp_end_count)} 
  else {
    # if more than one rare species
    rare_name = setdiff(colnames(plo_sp_end),
                        colnames(plo_sp_end_count))
    Grass_rare_name = rare_name[rare_name %in% Grass]
    Forb_rare_name = rare_name[rare_name %in% Forb]
    Legume_rare_name = rare_name[rare_name %in% Legume]
    eff_sample_num = nrow(plo_sp_end) * 0.3 # using the stable data point
    # proportion
    
    # Are Grass rares meet the fit condition? 
    if (length(Grass_rare_name) > 0) {
      Grass_rare_1 = rowSums(select(plo_sp_end, Grass_rare_name))
      positive_num = length(Grass_rare_1[Grass_rare_1 > 0])
      
      if (positive_num < eff_sample_num) {
        all_end_1 = cbind(plo_sp_all[,c(1:5)],
                          plo_sp_end_count)
      } else {
        all_end_1 = cbind(plo_sp_all[,c(1:5)],
                          plo_sp_end_count,
                          Grass.rare = Grass_rare_1)
      } 
    } else {
      all_end_1 = cbind(plo_sp_all[,c(1:5)],
                        plo_sp_end_count)
    }
    
    # Are Forb rares meet the fit condition? 
    if (length(Forb_rare_name) > 0) {
      Forb_rare_1 = rowSums(select(plo_sp_end, Forb_rare_name))
      positive_num = length(Forb_rare_1[Forb_rare_1 > 0])
      
      if (positive_num < eff_sample_num) {
        all_end_2 = all_end_1
      } else {
        all_end_2 = cbind(all_end_1,
                          Forb.rare = Forb_rare_1)
      } 
    } else {
      all_end_2 = all_end_1
    }
    
    # Are Legume rares meet the fit condition? 
    if (length(Legume_rare_name) > 0) {
      Legume_rare_1 = rowSums(select(plo_sp_end, Legume_rare_name))
      positive_num = length(Legume_rare_1[Legume_rare_1 > 0])
      
      if (positive_num < eff_sample_num) {
        all_end_3 = all_end_2
      } else {
        all_end_3 = cbind(all_end_2,
                          Legume.rare = Legume_rare_1)
      } 
    } else {
      all_end_3 = all_end_2
    }
    
    # Output the result: all_end_3      
    all_longl_sp[[i]] = all_end_3
  }
  
  
}

# delete the zero data
for (i in 1:length(longl_p)) {
  if (sum(all_longl_sp[[i]][,ncol(all_longl_sp[[i]])]) == 0){
    
    all_longl_sp[[i]] = all_longl_sp[[i]][,-ncol(all_longl_sp[[i]])]
    
  }
}

# export the background data
## calculate the sp's RA for each plot
ra_longl_endy = list()
ra_longl_meany = list()
for (i in c(1:length(all_longl_sp))) {
  plo_abs = all_longl_sp[[i]]
  plo_abs[plo_abs == 0] = 0.01
  plo_ra = cbind(plo_abs[,1:5], plo_abs[,6:ncol(plo_abs)]/rowSums(plo_abs[,6:ncol(plo_abs)]))
  plo_ra_y = plo_ra %>% group_by(fakeplot_l, year) %>% summarise_at(vars(colnames(plo_abs)[6]:colnames(plo_abs)[ncol(plo_abs)]), mean, na.rm = T)
  year = sort(plo_ra_y$year)
  ra_longl_endy[[i]] = plo_ra_y %>% filter(year == year[length(year)])
  ra_longl_meany[[i]] = cbind(plo_ra_y[1,1], t(data.frame(colMeans(plo_ra_y[,3:ncol(plo_ra_y)]))))
}

## calculate the sp's ab for each plot
ab_longl_endy = list()
ab_longl_meany = list()
for (i in c(1:length(all_longl_sp))) {
  plo_ab = all_longl_sp[[i]]
  plo_ab[plo_ab == 0] = 0.01
  plo_ab_y = plo_ab %>% group_by(fakeplot_l, year) %>% summarise_at(vars(colnames(plo_ab)[6]:colnames(plo_ab)[ncol(plo_ab)]), mean, na.rm = T)
  year = sort(plo_ab_y$year)
  ab_longl_endy[[i]] = plo_ab_y %>% filter(year == year[length(year)])
  ab_longl_meany[[i]] = cbind(plo_ab_y[1,1], t(data.frame(colMeans(plo_ab_y[,3:ncol(plo_ab_y)]))))
}

### no rare
ra0_longl_endy = list()
ra0_longl_meany = list()
for (i in c(1:length(all_longl_sp))) {
  plo_abs = all0_longl_sp[[i]]
  plo_abs[plo_abs == 0] = 0.01
  plo_ra = cbind(plo_abs[,1:5], plo_abs[,6:ncol(plo_abs)]/rowSums(plo_abs[,6:ncol(plo_abs)]))
  plo_ra_y = plo_ra %>% group_by(fakeplot_l, year) %>% summarise_at(vars(colnames(plo_abs)[6]:colnames(plo_abs)[ncol(plo_abs)]), mean, na.rm = T)
  year = sort(plo_ra_y$year)
  ra0_longl_endy[[i]] = plo_ra_y %>% filter(year == year[length(year)])
  ra0_longl_meany[[i]] = cbind(plo_ra_y[1,1], t(data.frame(colMeans(plo_ra_y[,3:ncol(plo_ra_y)]))))
}

## calculate the sp's ab for each plot
ab0_longl_endy = list()
ab0_longl_meany = list()
for (i in c(1:1:length(all_longl_sp))) {
  plo_ab = all0_longl_sp[[i]]
  plo_ab[plo_ab == 0] = 0.01
  plo_ab_y = plo_ab %>% group_by(fakeplot_l, year) %>% summarise_at(vars(colnames(plo_ab)[6]:colnames(plo_ab)[ncol(plo_ab)]), mean, na.rm = T)
  year = sort(plo_ab_y$year)
  ab0_longl_endy[[i]] = plo_ab_y %>% filter(year == year[length(year)])
  ab0_longl_meany[[i]] = cbind(plo_ab_y[1,1], t(data.frame(colMeans(plo_ab_y[,3:ncol(plo_ab_y)]))))
}


longl_background = data.frame(sr_longl,
                              treat = c(
                                'N1',
                                'N2PNaMg',
                                'N3PKNaMg',
                                'N3PKNaMgSi',
                                'nil',
                                'FYM/PM',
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
                                1,4,5,6,0,'unknown',5,4,
                                5,1,4,0,0,1,
                                2,4,3,5
                              ),
                              ph = c(
                                6.0854 ,
                                4.7244,
                                4.4950,
                                4.5953,
                                5.1000,
                                6.66,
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
                                'unknown',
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
#saveRDS(longl_background, 'longl_background_fym.RDS')

#saveRDS(all_longu_sp, 'all_longu_sp_withfym.RDS')
#saveRDS(all_longl_sp, 'all_longl_sp_withfym.RDS')
