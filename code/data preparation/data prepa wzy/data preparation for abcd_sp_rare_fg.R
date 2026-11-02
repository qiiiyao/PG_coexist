### sperate family entirely for abcd
setwd("D:/R projects/Park_grass_new_clear")
library(dplyr)
#all_year_ul = read.csv("all_year_ul.csv", header = T)
#all_year_ul = all_year_ul[,-1]
#library('dplyr')
#all_year_since = all_year_ul %>%
 #               filter(year %in% c(1964:2000)) ### add the data points before 1991

#all_year_since[all_year_since$plot == '9a',][,1] = '9_2a'### same name for same treatment
#all_year_since[all_year_since$plot == '9b',][,1] = '9_2b'
#all_year_since[all_year_since$plot == '9c',][,1] = '9_2c'
#all_year_since[all_year_since$plot == '9d',][,1] = '9_2d'

#write.csv(all_year_since, 'all_year_since.csv')

### fast start
rm(list = ls())
setwd("code/data preparation/data prepa wzy")
all_year_since = read.csv('all_year_since.csv',
                          header = T)
all_year_since = all_year_since[,-1]

### correct the biomass from xx g/0.125m2 to xx g/m2
d1 = all_year_since[,c(1:5)]
d2 = all_year_since[,c(6:ncol(all_year_since))]
d3 = 8*d2
all_year_since = cbind(d1,d3)

source('PG background data.R') ### Family and Functional group 

### species filter
all_abcd_sp = list()
all0_abcd_sp = list()
plot_d = unique(all_year_since$plot)
sr_abcd = data.frame()

allZeroes = function(col) {
  sum(col == 0) != nrow(plo_sp)
}

thirtyperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp)-nrow(plo_sp)*0.3
}

halfperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp)-nrow(plo_sp)*0.5
}

sixtyperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp)-nrow(plo_sp)*0.6
}

seventyperZeroes = function(col) {
  sum(col == 0) <=  nrow(plo_sp)-nrow(plo_sp)*0.7
}

# 2_1 have just 5 years data, so increase the filter level but abandon them in the end.
# "13_1a", "13_1b", "13_1c", "13_1d" stop fym at 1995, abandon them
plot_d = plot_d[!(plot_d %in% c("2_1a", "2_1b", "2_1c", "2_1d","13_1a", "13_1b", "13_1c", "13_1d"))] 

for (i in 1:length(plot_d)) {
  # i = 1
  plo_sp_all = all_year_since %>%
    filter(plot == plot_d[i])
  
  plo_sp_all = arrange(plo_sp_all, 
                       plo_sp_all$rep,
                       plo_sp_all$year)
  
  if(nrow(plo_sp_all) > 60) {
    plo_sp_all = plo_sp_all[-c(1:c(nrow(plo_sp_all)-60)),]
  } 
  
  time = unique(plo_sp_all$year)
  plo_sp = plo_sp_all[,c(6:ncol(plo_sp_all))]
  
  plo_sp_0count = data.frame(plo_sp[,apply(plo_sp, 2, allZeroes)])
  
  all0_abcd_sp[[i]] = cbind(plo_sp_all[,c(1:5)], plo_sp_0count)
  
  sr_1 = data.frame(plot = plot_d[i], sr = ncol(plo_sp_0count)) 
  
  sr_abcd = rbind(sr_abcd, sr_1) ## species richness (occur at even one time)
  
  
  plo_sp_end = data.frame(plo_sp)
  
  plo_sp_end_count = data.frame(plo_sp_end[,apply(plo_sp_end,
                                                  2,
                                                  thirtyperZeroes)])
  
  #if (plot_d[i] %in% c('2_1a', '2_1c', '2_1d')){
   # plo_sp_end_count = data.frame(plo_sp_end[, apply(plo_sp_end,2,
  #halfperZeroes)])
    
  #} else if (plot_d[i] %in% c('2_1b')) {
  #  plo_sp_end_count = data.frame(plo_sp_end[,
   #                                          apply(plo_sp_end,
   #                                                2, sixtyperZeroes)])
  #} ##
  
  if (ncol(plo_sp_end_count) < 2) { # if just one rare
                                    # species: Hol.lan (Grass_rare)
                  plo_sp_end_rare = apply(dplyr::select(plo_sp_end,
                                                 setdiff(colnames(plo_sp_end),
                                                       'Hol.lan')),
                                                 1,sum,na.rm=T)
                  colnames(plo_sp_end_count) = 'Hol.lan'
                  all_abcd_sp[[i]] = cbind(plo_sp_all[,c(1:5)],
                                           plo_sp_end_count,
                                           Grass.rare = plo_sp_end_rare)
    
  } else if (sum(apply(dplyr::select(plo_sp_end,
                              setdiff(colnames(plo_sp_end),
                                      colnames(plo_sp_end_count))),
                       1,sum,na.rm=T)) == 0)  { # if no rare species
             all_abcd_sp[[i]] = cbind(plo_sp_all[,c(1:5)],
                                      plo_sp_end_count)
    
    } else { # if have more than one rare species
      rare_name = setdiff(colnames(plo_sp_end),
                          colnames(plo_sp_end_count))
      Grass_rare_name = rare_name[rare_name %in% Grass]
      Forb_rare_name = rare_name[rare_name %in% Forb]
      Legume_rare_name = rare_name[rare_name %in% Legume]
      eff_sample_num = nrow(plo_sp_end) * 0.3
      
      # Are Grass rares meet the fit condition? 
      if (length(Grass_rare_name) > 0) {
        Grass_rare_1 = rowSums(dplyr::select(plo_sp_end, Grass_rare_name))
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
        Forb_rare_1 = rowSums(dplyr::select(plo_sp_end, Forb_rare_name))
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
        Legume_rare_1 = rowSums(dplyr::select(plo_sp_end, Legume_rare_name))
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
      all_abcd_sp[[i]] = all_end_3
      }
  
}

sr_abcd$sr = as.numeric(sr_abcd$sr)

### filter the data
for (i in 1:length(plot_d)) {
  
  if (sum(all_abcd_sp[[i]][,ncol(all_abcd_sp[[i]])]) == 0){
    all_abcd_sp[[i]] = all_abcd_sp[[i]][,-ncol(all_abcd_sp[[i]])]
    
  }
}

for (i in 1:length(plot_d)) {
  
  all_year = all_abcd_sp[[i]][,c(2, 6:ncol(all_abcd_sp[[i]]))] %>%
    group_by(year) %>%
    summarise_all(mean)
  
  if (sum(all_year[,ncol(all_year)] != 0) < 2){
    all_abcd_sp[[i]] = all_abcd_sp[[i]][,-ncol(all_abcd_sp[[i]])]
    
  }
}

for (i in 1:length(plot_d)) {
  
  if (ncol(all_abcd_sp[[i]]) < 7) {
    all_abcd_sp[[i]] = NA
    
  }
}
#saveRDS(all_abcd_sp, 'all_abcd_sp_withfym.RDS')
all_abcd_sp_withfym  = readRDS("all_abcd_sp_withfym.RDS")
### data for background
## calculate the sp's RA for each plot
ra_abcd_endy = list()
ra_abcd_meany = list()
for (i in 1:length(plot_d)) {
  plo_abs = all_abcd_sp[[i]]
  plo_abs[plo_abs == 0] = 0.01
  plo_ra = cbind(plo_abs[,1:5], plo_abs[,6:ncol(plo_abs)]/rowSums(plo_abs[,6:ncol(plo_abs)]))
  plo_ra_y = plo_ra %>% group_by(plot, year) %>% summarise_at(vars(colnames(plo_abs)[6]:colnames(plo_abs)[ncol(plo_abs)]), mean, na.rm = T)
  year = sort(plo_ra_y$year)
  ra_abcd_endy[[i]] = plo_ra_y %>% filter(year == year[length(year)])
  ra_abcd_meany[[i]] = cbind(plo_ra_y[1,1], t(data.frame(colMeans(plo_ra_y[,3:ncol(plo_ra_y)]))))
}

ab_abcd_endy = list()
ab_abcd_meany = list()
for (i in 1:length(plot_d)) {
  plo_ab = all_abcd_sp[[i]]
  plo_ab[plo_ab == 0] = 0.01
  plo_ab_y = plo_ab %>% group_by(plot, year) %>% summarise_at(vars(colnames(plo_ab)[6]:colnames(plo_ab)[ncol(plo_ab)]), mean, na.rm = T)
  year = sort(plo_ab_y$year)
  ab_abcd_endy[[i]] = plo_ab_y %>% filter(year == year[length(year)])
  ab_abcd_meany[[i]] = cbind(plo_ab_y[1,1], t(data.frame(colMeans(plo_ab_y[,3:ncol(plo_ab_y)]))))
}

ra0_abcd_endy = list()
ra0_abcd_meany = list()
for (i in 1:length(plot_d)) {
  plo_abs = all0_abcd_sp[[i]]
  plo_abs[plo_abs == 0] = 0.01
  plo_ra = cbind(plo_abs[,1:5], plo_abs[,6:ncol(plo_abs)]/rowSums(plo_abs[,6:ncol(plo_abs)]))
  plo_ra_y = plo_ra %>% group_by(plot, year) %>% summarise_at(vars(colnames(plo_abs)[6]:colnames(plo_abs)[ncol(plo_abs)]), mean, na.rm = T)
  year = sort(plo_ra_y$year)
  ra0_abcd_endy[[i]] = plo_ra_y %>% filter(year == year[length(year)])
  ra0_abcd_meany[[i]] = cbind(plo_ra_y[1,1], t(data.frame(colMeans(plo_ra_y[,3:ncol(plo_ra_y)]))))
}

ab0_abcd_endy = list()
ab0_abcd_meany = list()
for (i in 1:length(plot_d)) {
  plo_ab = all0_abcd_sp[[i]]
  plo_ab[plo_ab == 0] = 0.01
  plo_ab_y = plo_ab %>% group_by(plot, year) %>% summarise_at(vars(colnames(plo_ab)[6]:colnames(plo_ab)[ncol(plo_ab)]), mean, na.rm = T)
  year = sort(plo_ab_y$year)
  ab0_abcd_endy[[i]] = plo_ab_y %>% filter(year == year[length(year)])
  ab0_abcd_meany[[i]] = cbind(plo_ab_y[1,1], t(data.frame(colMeans(plo_ab_y[,3:ncol(plo_ab_y)]))))
}

yield_PG = read.csv('yield_PG.csv',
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
sr_abcd$sr = as.numeric(sr_abcd$sr)
yield_cut1_all = colMeans(yield_cut1)
yield_cut1_all = as.data.frame(yield_cut1_all)
yield_cut1_all$plot = rownames(yield_cut1_all)
yield_cut1_all = arrange(yield_cut1_all,
                         plot)
sr_abcd = arrange(sr_abcd, sr_abcd$plot)
first_elements <- sapply(all_abcd_sp_withfym, function(df) df[1, 1])
fym_plot <- first_elements[c(17:20,46:48,53:55)]
abcd_background_fym = data.frame(plot = fym_plot,
                             dim = c(rep('unknown',10)),
                             ph = c(6.85,6.09,5.18,5.01,
                                    5.28,6.11,5.74,
                                    5.58,6.25,5.81
                             ),
                             treat = c(rep('FYM/PM',4),rep('FYM',3),
                               rep('FYMN*PK',3)),
                             sr = c(sr_abcd$sr[c(17:20,46:48,53:55)]),
                             yield_cut1 = yield_cut1_all$yield_cut1_all[c(17:20,46:48,53:55)])

plot_d = plot_d[!(plot_d %in% c("2_1a", "2_1b", "2_1c", "2_1d"))] 
plot_d = plot_d[which(!(plot_d %in% fym_plot))]
plot_d = sort(plot_d)
abcd_background_0.1 = data.frame(plot = plot_d,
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
                                   rep('N1',4),rep('Nil',4),rep('Nil',4),
                                   rep('P',4),rep('N2P',4),rep('N1PKNaMg',2),
                                   rep('PKNaMg',4),rep('PNaMg',4),rep('PKNaMg',4),
                                   rep('N2PKNaMg',4)))

abcd_background_0.1[abcd_background_0.1$plot == '18_2', ]$plot = '18_2_r'

abcd_background_all = rbind(abcd_background_0.1, 
                            abcd_background_fym[,1:4])

save(abcd_background_all,
     file = 'code/data preparation/data prepa wzy/abcd_background_all.Rdata')
# write.csv(abcd_background_fym, 'abcd_background_fym.csv')

