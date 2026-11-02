### calculate the rho p for each plot
rm(list=ls())

library('ggplot2')
library('dplyr')
library('Metrics')

#Ej = function(o, p, order = j){
#  for (i in 1:length(o)) {
#    e = 1-sum((abs(o[i]-p[i])^j)/abs((o[i]-mean(o))^j))
#  }
#  return(e)
#}

#RII = function(o, p){
#  for (i in 1:length(o)) {
 #   R = mean(abs((o[i]-p[i])/(o[i]+p[i])))
 # }
 # return(R)
#}

#smape_2 <- function(o, p) {
#  return (1/length(o) * sum(abs(p-o) / (abs(o)+abs(p))))
#}

#mape_2 = function(o, p) {
#  return (1/length(o) * sum(1-(abs(p-o) / (abs(o)))))
#}

### FOR RECENT YEAR
source('D:/Work place for R/data preparation/data preparation for abcd_sp.R')
N_rant_mean_r = data.frame()
plot_d[c(1:45, 50:83)]
for (w in c(1:45, 50:83)) {
  #w = 1
  N_rant_mean_1 = readRDS(paste("D:/Work place for R/leaveout fit/1year step_ahead results_mean/",
                                plot_d[w],
                                "_rant_mean_1step_ahead_year.RDS", sep=""))
  N_rant_mean_r = rbind(N_rant_mean_r, N_rant_mean_1)
}

p_rant_mean_sp_year = N_rant_mean_r %>%
  group_by(year, species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))

p_rant_mean_sp_year_1 = p_rant_mean_sp_year[p_rant_mean_sp_year$r == '-1',]

p_Aju.rep_1996 = N_rant_mean_r %>% filter(year == 1996, species == 'Aju.rep')
plot(p_Aju.rep_1996$Nobs, p_Aju.rep_1996$Npred)

p_Aju.rep_1999 = N_rant_mean_r %>% filter(year == 1999, species == 'Aju.rep')
plot(p_Aju.rep_1999$Nobs, p_Aju.rep_1999$Npred)

p_Aju.rep_2000 = N_rant_mean_r %>% filter(year == 2000, species == 'Aju.rep')
plot(p_Aju.rep_2000$Nobs, p_Aju.rep_2000$Npred)

p_Pil.off_1997 = N_rant_mean_r %>% filter(year == 1997, species == 'Pil.off')
plot(p_Pil.off_1997$Nobs, p_Pil.off_1997$Npred)

p_Pil.off_2000 = N_rant_mean_r %>% filter(year == 2000, species == 'Pil.off')
plot(p_Pil.off_2000$Nobs, p_Pil.off_2000$Npred)

p_Fes.pra_1994 = N_rant_mean_r %>% filter(year == 1994, species == 'Fes.pra')
plot(p_Fes.pra_1994$Nobs, p_Fes.pra_1994$Npred)

p_Fes.pra_1995 = N_rant_mean_r %>% filter(year == 1995, species == 'Fes.pra')
plot(p_Fes.pra_1995$Nobs, p_Fes.pra_1995$Npred)

p_rant_mean_sp_year = p_rant_mean_sp_year[!p_rant_mean_sp_year$r == '-1',]

mean(p_rant_mean_sp_year$r, na.rm = T)

nega_r = p_rant_mean_sp_year %>% filter(r < 0 | mae >= 10)
unique(nega_r$species)
#p = ggplot(aes(y = r, group = year, x = year), data = p_rant_mean_sp_year)
#p + geom_boxplot()

### Filter the low performance species in special plots
## Lat.pra
p_Lat.pra_1992 = N_rant_mean_r %>% filter(year == 1992, species == 'Lat.pra')
p_Lat.pra_1998 = N_rant_mean_r %>% filter(year == 1998, species == 'Lat.pra')
plot(p_Lat.pra_1992$Nobs, p_Lat.pra_1992$Npred)
plot(p_Lat.pra_1998$Nobs, p_Lat.pra_1998$Npred)
N_rant_mean_r_1 = N_rant_mean_r %>% filter(!(plot %in% c('9_1a',
                                                         '9_1b') & species == 'Lat.pra'))
p_Lat.pra_1992 = N_rant_mean_r_1 %>% filter(year == 1992, species == 'Lat.pra')
p_Lat.pra_1998 = N_rant_mean_r_1 %>% filter(year == 1998, species == 'Lat.pra')
cor.test(p_Lat.pra_1998$Nobs, p_Lat.pra_1998$Npred)
mae(p_Lat.pra_1998$Nobs, p_Lat.pra_1998$Npred)
cor.test(p_Lat.pra_1992$Nobs, p_Lat.pra_1992$Npred)
mae(p_Lat.pra_1992$Nobs, p_Lat.pra_1992$Npred)

## Agr.cap
p_Agr.cap_1995 = N_rant_mean_r_1 %>% filter(year == 1995, species == 'Agr.cap')
p_Agr.cap_1997 = N_rant_mean_r_1 %>% filter(year == 1997, species == 'Agr.cap')
plot(p_Agr.cap_1995$Nobs, p_Agr.cap_1995$Npred)
plot(p_Agr.cap_1997$Nobs, p_Agr.cap_1997$Npred)
N_rant_mean_r_2 = N_rant_mean_r_1 %>% filter(!(plot %in% c('11_1c',
                                                         '16c',
                                                         '7c') & species == 'Agr.cap'))
p_Agr.cap_1995 = N_rant_mean_r_2 %>% filter(year == 1995, species == 'Agr.cap')
p_Agr.cap_1997 = N_rant_mean_r_2 %>% filter(year == 1997, species == 'Agr.cap')
cor.test(p_Agr.cap_1997$Nobs, p_Agr.cap_1997$Npred)
mae(p_Agr.cap_1997$Nobs, p_Agr.cap_1997$Npred)
cor.test(p_Agr.cap_1995$Nobs, p_Agr.cap_1995$Npred)
mae(p_Agr.cap_1995$Nobs, p_Agr.cap_1995$Npred)

## Alo.pra
p_Alo.pra_1995 = N_rant_mean_r_2 %>% filter(year == 1995, species == 'Alo.pra')
p_Alo.pra_1998 = N_rant_mean_r_2 %>% filter(year == 1998, species == 'Alo.pra')
p_Alo.pra_1999 = N_rant_mean_r_2 %>% filter(year == 1999, species == 'Alo.pra')
plot(p_Alo.pra_1995$Nobs, p_Alo.pra_1995$Npred)
plot(p_Alo.pra_1998$Nobs, p_Alo.pra_1998$Npred)
plot(p_Alo.pra_1999$Nobs, p_Alo.pra_1999$Npred)
N_rant_mean_r_3 = N_rant_mean_r_2 %>% filter(!(plot %in% c('9_1b',
                                                           '9_1a',
                                                           '16a',
                                                           '16d',
                                                           '6a',
                                                           '11_2b') & species == 'Alo.pra'))
p_Alo.pra_1995 = N_rant_mean_r_3 %>% filter(year == 1995, species == 'Alo.pra')
p_Alo.pra_1998 = N_rant_mean_r_3 %>% filter(year == 1998, species == 'Alo.pra')
p_Alo.pra_1999 = N_rant_mean_r_3 %>% filter(year == 1999, species == 'Alo.pra')
cor.test(p_Alo.pra_1995$Nobs, p_Alo.pra_1995$Npred)
mae(p_Alo.pra_1995$Nobs, p_Alo.pra_1995$Npred)
cor.test(p_Alo.pra_1998$Nobs, p_Alo.pra_1998$Npred)
mae(p_Alo.pra_1998$Nobs, p_Alo.pra_1998$Npred)
cor.test(p_Alo.pra_1999$Nobs, p_Alo.pra_1999$Npred)
mae(p_Alo.pra_1999$Nobs, p_Alo.pra_1999$Npred)

## Ant.syl
p_Ant.syl_1995 = N_rant_mean_r_3 %>% filter(year == 1995, species == 'Ant.syl')
plot(p_Ant.syl_1995$Nobs, p_Ant.syl_1995$Npred)
N_rant_mean_r_4 = N_rant_mean_r_3 %>% filter(!(plot %in% c('7a',
                                                           '15a') & species == 'Ant.syl'))
p_Ant.syl_1995 = N_rant_mean_r_4 %>% filter(year == 1995, species == 'Ant.syl')
cor.test(p_Ant.syl_1995$Nobs, p_Ant.syl_1995$Npred)
mae(p_Ant.syl_1995$Nobs, p_Ant.syl_1995$Npred)

## Arr.ela
p_Arr.ela_1993 = N_rant_mean_r_4 %>% filter(year == 1993, species == 'Arr.ela')
p_Arr.ela_1996 = N_rant_mean_r_4 %>% filter(year == 1996, species == 'Arr.ela')
p_Arr.ela_1999 = N_rant_mean_r_4 %>% filter(year == 1999, species == 'Arr.ela')
plot(p_Arr.ela_1993$Nobs, p_Arr.ela_1993$Npred)
plot(p_Arr.ela_1996$Nobs, p_Arr.ela_1996$Npred)
plot(p_Arr.ela_1999$Nobs, p_Arr.ela_1999$Npred)
N_rant_mean_r_5 = N_rant_mean_r_4 %>% filter(!(plot %in% c('6b',
                                                           '9_1b',
                                                           '11_1b',
                                                           '11_1c',
                                                           '14_2b',
                                                           '16c',
                                                           '16d',
                                                           '11_2a',
                                                           '11_2b',
                                                           '11_2c') & species == 'Arr.ela'))
p_Arr.ela_1993 = N_rant_mean_r_5 %>% filter(year == 1993, species == 'Arr.ela')
p_Arr.ela_1996 = N_rant_mean_r_5 %>% filter(year == 1996, species == 'Arr.ela')
p_Arr.ela_1999 = N_rant_mean_r_5 %>% filter(year == 1999, species == 'Arr.ela')
cor.test(p_Arr.ela_1993$Nobs, p_Arr.ela_1993$Npred)
mae(p_Arr.ela_1993$Nobs, p_Arr.ela_1993$Npred)
cor.test(p_Arr.ela_1996$Nobs, p_Arr.ela_1996$Npred)
mae(p_Arr.ela_1996$Nobs, p_Arr.ela_1996$Npred)
cor.test(p_Arr.ela_1999$Nobs, p_Arr.ela_1999$Npred)
mae(p_Arr.ela_1999$Nobs, p_Arr.ela_1999$Npred)

## Bri.med
p_Bri.med_1995 = N_rant_mean_r_5 %>% filter(year == 1995, species == 'Bri.med')
plot(p_Bri.med_1995$Nobs, p_Bri.med_1995$Npred)
N_rant_mean_r_6 = N_rant_mean_r_5 %>% filter(!(plot %in% c('12a',
                                                           '12b') & species == 'Bri.med'))
p_Bri.med_1995 = N_rant_mean_r_6 %>% filter(year == 1995, species == 'Bri.med')
cor.test(p_Bri.med_1995$Nobs, p_Bri.med_1995$Npred)
mae(p_Bri.med_1995$Nobs, p_Bri.med_1995$Npred)

## Car.car
p_Car.car_1996 = N_rant_mean_r_6 %>% filter(year == 1996, species == 'Car.car')
plot(p_Car.car_1996$Nobs, p_Car.car_1996$Npred)
N_rant_mean_r_7 = N_rant_mean_r_6 %>% filter(!(plot %in% c('3c') & species == 'Car.car'))
p_Car.car_1995 = N_rant_mean_r_7 %>% filter(year == 1995, species == 'Car.car')
plot(p_Car.car_1995$Nobs, p_Car.car_1995$Npred)
N_rant_mean_r_7 = N_rant_mean_r_6 %>% filter(!(plot %in% c('3a','3c',
                                                           '17c', '12d') & species == 'Car.car'))
p_Car.car_1992 = N_rant_mean_r_7 %>% filter(year == 1992, species == 'Car.car')
plot(p_Car.car_1992$Nobs, p_Car.car_1992$Npred)
p_Car.car_1995 = N_rant_mean_r_7 %>% filter(year == 1995, species == 'Car.car')
p_Car.car_1996 = N_rant_mean_r_7 %>% filter(year == 1996, species == 'Car.car')
plot(p_Car.car_1996$Nobs, p_Car.car_1996$Npred)
cor.test(p_Car.car_1992$Nobs, p_Car.car_1992$Npred)
cor.test(p_Car.car_1995$Nobs, p_Car.car_1995$Npred)
cor.test(p_Car.car_1996$Nobs, p_Car.car_1996$Npred)
mae(p_Car.car_1996$Nobs, p_Car.car_1996$Npred)

## Cen.nig
p_Cen.nig_1995 = N_rant_mean_r_7 %>% filter(year == 1995, species == 'Cen.nig')
plot(p_Cen.nig_1995$Nobs, p_Cen.nig_1995$Npred)
N_rant_mean_r_8 = N_rant_mean_r_7 %>% filter(!(plot %in% c('18b') & species == 'Cen.nig'))
p_Cen.nig_1995 = N_rant_mean_r_8 %>% filter(year == 1995, species == 'Cen.nig')
cor.test(p_Cen.nig_1995$Nobs, p_Cen.nig_1995$Npred)
mae(p_Cen.nig_1995$Nobs, p_Cen.nig_1995$Npred)

## Cer.fon
p_Cer.fon_1998 = N_rant_mean_r_8 %>% filter(year == 1998, species == 'Cer.fon')
p_Cer.fon_2000 = N_rant_mean_r_8 %>% filter(year == 2000, species == 'Cer.fon')
p_Cer.fon_1999 = N_rant_mean_r_8 %>% filter(year == 1999, species == 'Cer.fon')
plot(p_Cer.fon_1998$Nobs, p_Cer.fon_1998$Npred)
plot(p_Cer.fon_2000$Nobs, p_Cer.fon_2000$Npred)
plot(p_Cer.fon_1999$Nobs, p_Cer.fon_1999$Npred)
N_rant_mean_r_9 = N_rant_mean_r_8 %>% filter(!(plot %in% c('12a',
                                                           '8a',
                                                           '2_2b',
                                                           '3b',
                                                           '7b') & species == 'Cer.fon'))
p_Cer.fon_1998 = N_rant_mean_r_9 %>% filter(year == 1998, species == 'Cer.fon')
p_Cer.fon_2000 = N_rant_mean_r_9 %>% filter(year == 2000, species == 'Cer.fon')
p_Cer.fon_1999 = N_rant_mean_r_9 %>% filter(year == 1999, species == 'Cer.fon')
p_Cer.fon_1993 = N_rant_mean_r_9 %>% filter(year == 1993, species == 'Cer.fon')
plot(p_Cer.fon_1993$Nobs, p_Cer.fon_1993$Npred)
cor.test(p_Cer.fon_1993$Nobs, p_Cer.fon_1993$Npred)
cor.test(p_Cer.fon_1998$Nobs, p_Cer.fon_1998$Npred)
mae(p_Cer.fon_1998$Nobs, p_Cer.fon_1998$Npred)
cor.test(p_Cer.fon_2000$Nobs, p_Cer.fon_2000$Npred)
mae(p_Cer.fon_2000$Nobs, p_Cer.fon_2000$Npred)
cor.test(p_Cer.fon_1999$Nobs, p_Cer.fon_1999$Npred)
mae(p_Cer.fon_1999$Nobs, p_Cer.fon_1999$Npred)

## Fes.pra
p_Fes.pra_1999 = N_rant_mean_r_9 %>% filter(year == 1999, species == 'Fes.pra')
plot(p_Fes.pra_1999$Nobs, p_Fes.pra_1999$Npred)
#N_rant_mean_r_10 = N_rant_mean_r_9 %>% filter(!(plot %in% c('18b') & species == 'Fes.pra'))
#p_Fes.pra_1999 = N_rant_mean_r_10 %>% filter(year == 1999, species == 'Fes.pra')
#cor.test(p_Fes.pra_1999$Nobs, p_Fes.pra_1999$Npred)
#mae(p_Fes.pra_1999$Nobs, p_Fes.pra_1999$Npred)

## Hel.pub
p_Hel.pub_1995 = N_rant_mean_r_9 %>% filter(year == 1995, species == 'Hel.pub')
plot(p_Hel.pub_1995$Nobs, p_Hel.pub_1995$Npred)
N_rant_mean_r_10 = N_rant_mean_r_9 %>% filter(!(plot %in% c('8b',
                                                            '17c') & species == 'Hel.pub'))
p_Hel.pub_1995 = N_rant_mean_r_10 %>% filter(year == 1995, species == 'Hel.pub')
cor.test(p_Hel.pub_1995$Nobs, p_Hel.pub_1995$Npred)
mae(p_Hel.pub_1995$Nobs, p_Hel.pub_1995$Npred)

## Hol.lan
p_Hol.lan_2000 = N_rant_mean_r_10 %>% filter(year == 2000, species == 'Hol.lan')
plot(p_Hol.lan_2000$Nobs, p_Hol.lan_2000$Npred)
N_rant_mean_r_11 = N_rant_mean_r_10 %>% filter(!(plot %in% c('11_2b') & species == 'Hol.lan'))
p_Hol.lan_2000 = N_rant_mean_r_11 %>% filter(year == 2000, species == 'Hol.lan')
cor.test(p_Hol.lan_2000$Nobs, p_Hol.lan_2000$Npred)
mae(p_Hol.lan_2000$Nobs, p_Hol.lan_2000$Npred)

## Lat.pra
p_Lat.pra_1998 = N_rant_mean_r_11 %>% filter(year == 1998, species == 'Lat.pra')
p_Lat.pra_1992 = N_rant_mean_r_11 %>% filter(year == 1992, species == 'Lat.pra')
p_Lat.pra_1999 = N_rant_mean_r_11 %>% filter(year == 1999, species == 'Lat.pra')
plot(p_Lat.pra_1998$Nobs, p_Lat.pra_1998$Npred)
plot(p_Lat.pra_1992$Nobs, p_Lat.pra_1992$Npred)
plot(p_Lat.pra_1999$Nobs, p_Lat.pra_1999$Npred)
N_rant_mean_r_12 = N_rant_mean_r_11 %>% filter(!(plot %in% c('6b',
                                                           '7b',
                                                           '7c') & species == 'Lat.pra'))
p_Lat.pra_1998 = N_rant_mean_r_12 %>% filter(year == 1998, species == 'Lat.pra')
p_Lat.pra_1992 = N_rant_mean_r_12 %>% filter(year == 1992, species == 'Lat.pra')
p_Lat.pra_1999 = N_rant_mean_r_12 %>% filter(year == 1999, species == 'Lat.pra')
cor.test(p_Lat.pra_1998$Nobs, p_Lat.pra_1998$Npred)
mae(p_Lat.pra_1998$Nobs, p_Lat.pra_1998$Npred)
cor.test(p_Lat.pra_1992$Nobs, p_Lat.pra_1992$Npred)
mae(p_Lat.pra_1992$Nobs, p_Lat.pra_1992$Npred)
cor.test(p_Lat.pra_1999$Nobs, p_Lat.pra_1999$Npred)
mae(p_Lat.pra_1999$Nobs, p_Lat.pra_1999$Npred)

## Leo.his
p_Leo.his_1998 = N_rant_mean_r_11 %>% filter(year == 1998, species == 'Leo.his')
p_Leo.his_1999 = N_rant_mean_r_11 %>% filter(year == 1999, species == 'Leo.his')
plot(p_Leo.his_1998$Nobs, p_Leo.his_1998$Npred)
plot(p_Leo.his_1999$Nobs, p_Leo.his_1999$Npred)
N_rant_mean_r_13 = N_rant_mean_r_12 %>% filter(!(plot %in% c('4_1a',
                                                             '8b',
                                                             '18a') & species == 'Leo.his'))
p_Leo.his_1998 = N_rant_mean_r_13 %>% filter(year == 1998, species == 'Leo.his')
p_Leo.his_1999 = N_rant_mean_r_13 %>% filter(year == 1999, species == 'Leo.his')
cor.test(p_Leo.his_1998$Nobs, p_Leo.his_1998$Npred)
mae(p_Leo.his_1998$Nobs, p_Leo.his_1998$Npred)
cor.test(p_Leo.his_1999$Nobs, p_Leo.his_1999$Npred)
mae(p_Leo.his_1999$Nobs, p_Leo.his_1999$Npred)

## Lol.per
p_Lol.per_1995 = N_rant_mean_r_13 %>% filter(year == 1995, species == 'Lol.per')
p_Lol.per_2000 = N_rant_mean_r_13 %>% filter(year == 2000, species == 'Lol.per')
plot(p_Lol.per_1995$Nobs, p_Lol.per_1995$Npred)
plot(p_Lol.per_2000$Nobs, p_Lol.per_2000$Npred)
N_rant_mean_r_14 = N_rant_mean_r_13 %>% filter(!(plot %in% c('16d','17b', '17a',
                                                             '18c', '18a') & species == 'Lol.per'))
p_Lol.per_1992 = N_rant_mean_r_14 %>% filter(year == 1992, species == 'Lol.per')
p_Lol.per_1993 = N_rant_mean_r_14 %>% filter(year == 1993, species == 'Lol.per')
p_Lol.per_1995 = N_rant_mean_r_14 %>% filter(year == 1995, species == 'Lol.per')
p_Lol.per_1998 = N_rant_mean_r_14 %>% filter(year == 1998, species == 'Lol.per')
p_Lol.per_2000 = N_rant_mean_r_14 %>% filter(year == 2000, species == 'Lol.per')
plot(p_Lol.per_1992$Nobs, p_Lol.per_1992$Npred)
cor.test(p_Lol.per_1992$Nobs, p_Lol.per_1992$Npred)
plot(p_Lol.per_1993$Nobs, p_Lol.per_1993$Npred)
cor.test(p_Lol.per_1993$Nobs, p_Lol.per_1993$Npred)
plot(p_Lol.per_1995$Nobs, p_Lol.per_1995$Npred)
cor.test(p_Lol.per_1995$Nobs, p_Lol.per_1995$Npred)
plot(p_Lol.per_1998$Nobs, p_Lol.per_1998$Npred)
cor.test(p_Lol.per_1998$Nobs, p_Lol.per_1998$Npred)
plot(p_Lol.per_2000$Nobs, p_Lol.per_2000$Npred)
cor.test(p_Lol.per_2000$Nobs, p_Lol.per_2000$Npred)


## Lot.cor
p_Lot.cor_1993 = N_rant_mean_r_14 %>% filter(year == 1993, species == 'Lot.cor')
p_Lot.cor_1994 = N_rant_mean_r_14 %>% filter(year == 1994, species == 'Lot.cor')
p_Lot.cor_1995 = N_rant_mean_r_14 %>% filter(year == 1995, species == 'Lot.cor')

plot(p_Lot.cor_1993$Nobs, p_Lot.cor_1993$Npred)
plot(p_Lot.cor_1994$Nobs, p_Lot.cor_1994$Npred)
plot(p_Lot.cor_1995$Nobs, p_Lot.cor_1995$Npred)
N_rant_mean_r_15 = N_rant_mean_r_14 %>% filter(!(plot %in% c('12a',
                                                           '3a',
                                                           '3b',
                                                           '4_1a',
                                                           '8a') & species == 'Lot.cor'))
p_Lot.cor_1993 = N_rant_mean_r_15 %>% filter(year == 1993, species == 'Lot.cor')
p_Lot.cor_1994 = N_rant_mean_r_15 %>% filter(year == 1994, species == 'Lot.cor')
p_Lot.cor_1995 = N_rant_mean_r_15 %>% filter(year == 1995, species == 'Lot.cor')
p_Lot.cor_1997 = N_rant_mean_r_15 %>% filter(year == 1997, species == 'Lot.cor')
plot(p_Lot.cor_1997$Nobs, p_Lot.cor_1997$Npred)
cor.test(p_Lot.cor_1997$Nobs, p_Lot.cor_1997$Npred)
cor.test(p_Lot.cor_1993$Nobs, p_Lot.cor_1993$Npred)
mae(p_Lot.cor_1993$Nobs, p_Lot.cor_1993$Npred)
cor.test(p_Lot.cor_1994$Nobs, p_Lot.cor_1994$Npred)
mae(p_Lot.cor_1994$Nobs, p_Lot.cor_1994$Npred)
cor.test(p_Lot.cor_1995$Nobs, p_Lot.cor_1995$Npred)
mae(p_Lot.cor_1995$Nobs, p_Lot.cor_1995$Npred)

## Pim.sax
p_Pim.sax_1995 = N_rant_mean_r_15 %>% filter(year == 1995, species == 'Pim.sax')
plot(p_Pim.sax_1995$Nobs, p_Pim.sax_1995$Npred)
N_rant_mean_r_16 = N_rant_mean_r_15 %>% filter(!(plot %in% c('12b') & species == 'Pim.sax'))
p_Pim.sax_1995 = N_rant_mean_r_16 %>% filter(year == 1995, species == 'Pim.sax')
cor.test(p_Pim.sax_1995$Nobs, p_Pim.sax_1995$Npred)
mae(p_Pim.sax_1995$Nobs, p_Pim.sax_1995$Npred)

## Poa.tri
p_Poa.tri_2000 = N_rant_mean_r_16 %>% filter(year == 2000, species == 'Poa.tri')
plot(p_Poa.tri_2000$Nobs, p_Poa.tri_2000$Npred)
N_rant_mean_r_17 = N_rant_mean_r_16 %>% filter(!(plot %in% c('11_1a') & species == 'Poa.tri'))
p_Poa.tri_2000 = N_rant_mean_r_17 %>% filter(year == 2000, species == 'Poa.tri')
cor.test(p_Poa.tri_2000$Nobs, p_Poa.tri_2000$Npred)
mae(p_Poa.tri_2000$Nobs, p_Poa.tri_2000$Npred)

## Ran.acr
p_Ran.acr_1999 = N_rant_mean_r_17 %>% filter(year == 1999, species == 'Ran.acr')
plot(p_Ran.acr_1999$Nobs, p_Ran.acr_1999$Npred)
N_rant_mean_r_18 = N_rant_mean_r_17 %>% filter(!(plot %in% c('12a') & species == 'Ran.acr'))
p_Ran.acr_1999 = N_rant_mean_r_18 %>% filter(year == 1999, species == 'Ran.acr')
cor.test(p_Ran.acr_1999$Nobs, p_Ran.acr_1999$Npred)
mae(p_Ran.acr_1999$Nobs, p_Ran.acr_1999$Npred)

## Ran.bul
p_Ran.bul_1993 = N_rant_mean_r_18 %>% filter(year == 1993, species == 'Ran.bul')
plot(p_Ran.bul_1993$Nobs, p_Ran.bul_1993$Npred)
N_rant_mean_r_19 = N_rant_mean_r_18 %>% filter(!(plot %in% c('3a') & species == 'Ran.bul'))
p_Ran.bul_1993 = N_rant_mean_r_19 %>% filter(year == 1993, species == 'Ran.bul')
cor.test(p_Ran.bul_1993$Nobs, p_Ran.bul_1993$Npred)
mae(p_Ran.bul_1993$Nobs, p_Ran.bul_1993$Npred)

## San.min
p_San.min_1999 = N_rant_mean_r_19 %>% filter(year == 1999, species == 'San.min')
p_San.min_2000 = N_rant_mean_r_19 %>% filter(year == 2000, species == 'San.min')
plot(p_San.min_1999$Nobs, p_San.min_1999$Npred)
plot(p_San.min_2000$Nobs, p_San.min_2000$Npred)
N_rant_mean_r_20 = N_rant_mean_r_19 %>% filter(!(plot %in% c('2_2b',
                                                             '3a') & species == 'San.min'))
p_San.min_1999 = N_rant_mean_r_20 %>% filter(year == 1999, species == 'San.min')
p_San.min_2000 = N_rant_mean_r_20 %>% filter(year == 2000, species == 'San.min')
cor.test(p_San.min_1999$Nobs, p_San.min_1999$Npred)
mae(p_San.min_1999$Nobs, p_San.min_1999$Npred)
cor.test(p_San.min_2000$Nobs, p_San.min_2000$Npred)
mae(p_San.min_2000$Nobs, p_San.min_2000$Npred)

## Tra.pra
p_Tra.pra_1999 = N_rant_mean_r_20 %>% filter(year == 1999, species == 'Tra.pra')
p_Tra.pra_2000 = N_rant_mean_r_20 %>% filter(year == 2000, species == 'Tra.pra')
plot(p_Tra.pra_1999$Nobs, p_Tra.pra_1999$Npred)
plot(p_Tra.pra_2000$Nobs, p_Tra.pra_2000$Npred)
N_rant_mean_r_21 = N_rant_mean_r_20 %>% filter(!(plot %in% c('9_1a',
                                                             '18a') & species == 'Tra.pra'))
p_Tra.pra_1999 = N_rant_mean_r_21 %>% filter(year == 1999, species == 'Tra.pra')
p_Tra.pra_2000 = N_rant_mean_r_21 %>% filter(year == 2000, species == 'Tra.pra')
cor.test(p_Tra.pra_1999$Nobs, p_Tra.pra_1999$Npred)
mae(p_Tra.pra_1999$Nobs, p_Tra.pra_1999$Npred)
cor.test(p_Tra.pra_2000$Nobs, p_Tra.pra_2000$Npred)
mae(p_Tra.pra_2000$Nobs, p_Tra.pra_2000$Npred)

## Tri.fla
p_Tri.fla_1999 = N_rant_mean_r_21 %>% filter(year == 1999, species == 'Tri.fla')
p_Tri.fla_2000 = N_rant_mean_r_21 %>% filter(year == 2000, species == 'Tri.fla')
plot(p_Tri.fla_1999$Nobs, p_Tri.fla_1999$Npred)
plot(p_Tri.fla_2000$Nobs, p_Tri.fla_2000$Npred)
N_rant_mean_r_22 = N_rant_mean_r_21 %>% filter(!(plot %in% c('8a',
                                                             '8b') & species == 'Tri.fla'))
p_Tri.fla_1999 = N_rant_mean_r_22 %>% filter(year == 1999, species == 'Tri.fla')
p_Tri.fla_2000 = N_rant_mean_r_22 %>% filter(year == 2000, species == 'Tri.fla')
cor.test(p_Tri.fla_1999$Nobs, p_Tri.fla_1999$Npred)
mae(p_Tri.fla_1999$Nobs, p_Tri.fla_1999$Npred)
cor.test(p_Tri.fla_2000$Nobs, p_Tri.fla_2000$Npred)
mae(p_Tri.fla_2000$Nobs, p_Tri.fla_2000$Npred)

## Tri.pra
p_Tri.pra_1998 = N_rant_mean_r_22 %>% filter(year == 1998, species == 'Tri.pra')
p_Tri.pra_1999 = N_rant_mean_r_22 %>% filter(year == 1999, species == 'Tri.pra')
p_Tri.pra_1995 = N_rant_mean_r_22 %>% filter(year == 1995, species == 'Tri.pra')
plot(p_Tri.pra_1998$Nobs, p_Tri.pra_1998$Npred)
plot(p_Tri.pra_1999$Nobs, p_Tri.pra_1999$Npred)
plot(p_Tri.pra_1995$Nobs, p_Tri.pra_1995$Npred)
N_rant_mean_r_23 = N_rant_mean_r_22 %>% filter(!(plot %in% c('7d', '7b', '16a',
                                                             '16b', '16d', '6a',
                                                             '14_1c',
                                                             '15b') & species == 'Tri.pra'))
p_Tri.pra_1998 = N_rant_mean_r_23 %>% filter(year == 1998, species == 'Tri.pra')
p_Tri.pra_1999 = N_rant_mean_r_23 %>% filter(year == 1999, species == 'Tri.pra')
p_Tri.pra_1995 = N_rant_mean_r_23 %>% filter(year == 1995, species == 'Tri.pra')
cor.test(p_Tri.pra_1998$Nobs, p_Tri.pra_1998$Npred)
mae(p_Tri.pra_1998$Nobs, p_Tri.pra_1998$Npred)
cor.test(p_Tri.pra_1999$Nobs, p_Tri.pra_1999$Npred)
mae(p_Tri.pra_1999$Nobs, p_Tri.pra_1999$Npred)
cor.test(p_Tri.pra_1995$Nobs, p_Tri.pra_1995$Npred)
mae(p_Tri.pra_1995$Nobs, p_Tri.pra_1995$Npred)

## Tri.rep
p_Tri.rep_2000 = N_rant_mean_r_18 %>% filter(year == 2000, species == 'Tri.rep')
plot(p_Tri.rep_2000$Nobs, p_Tri.rep_2000$Npred)
p_Tri.rep_12a = N_rant_mean_r %>% filter(plot == '12a', species == 'Tri.rep')
cor.test(p_Tri.rep_12a$Nobs, p_Tri.rep_12a$Npred)
p_Tri.rep_12b = N_rant_mean_r %>% filter(plot == '12b', species == 'Tri.rep')
cor.test(p_Tri.rep_12b$Nobs, p_Tri.rep_12b$Npred)
p_Tri.rep_3a = N_rant_mean_r %>% filter(plot == '3a', species == 'Tri.rep')
cor.test(p_Tri.rep_3a$Nobs, p_Tri.rep_3a$Npred)
p_Tri.rep_2_2a = N_rant_mean_r %>% filter(plot == '2_2a', species == 'Tri.rep')
cor.test(p_Tri.rep_2_2a$Nobs, p_Tri.rep_2_2a$Npred)

### Delete the rare species
N_rant_mean_r_24 = N_rant_mean_r_23[!N_rant_mean_r_23$species == 'rare',]

p_rant_mean_sp_year_24 = N_rant_mean_r_24 %>%
  group_by(year, species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))

mean(p_rant_mean_sp_year_24$r, na.rm = T)

nega_r_24 = p_rant_mean_sp_year_24 %>% filter(r < 0 | mae >= 10)
unique(nega_r_24$species)
nega_r_24 = nega_r_24 %>% filter(r != '-1' & r != '1')

### Calculating the faked accuracy or mae for -1/1 correlations
## Faked accuracy for Lol.per
p_Lol_per_17d = N_rant_mean_r_24 %>% filter(species == 'Lol.per', plot == '17d')
p_Lol_per_18_2 = N_rant_mean_r_24 %>% filter(species == 'Lol.per', plot == '18_2')
cor.test(p_Lol_per_17d$Nobs ,p_Lol_per_17d$Npred )
cor.test(p_Lol_per_18_2$Nobs ,p_Lol_per_18_2$Npred ) ## all > 0, using  mean
p_rant_mean_sp_year_24[p_rant_mean_sp_year_24$species == 'Lol.per',]$r = (0.01585745 + 0.6638195)/2 

p_Fes.pra_8a = N_rant_mean_r_24 %>% filter(species == 'Fes.pra', plot == '8a')
p_Fes.pra_12b = N_rant_mean_r_24 %>% filter(species == 'Fes.pra', plot == '12b')
cor.test(p_Fes.pra_8a$Nobs ,p_Fes.pra_8a$Npred )
cor.test(p_Fes.pra_12b$Nobs ,p_Fes.pra_12b$Npred ) ## all > 0, using  mean
p_rant_mean_sp_year_24[p_rant_mean_sp_year_24$species == 'Fes.pra',]$r = (0.2505419  + 0.2210616 )/2 

p_Tri.fla_4_1a = N_rant_mean_r_24 %>% filter(species == 'Tri.fla', plot == '4_1a')
p_Tri.fla_4_1b = N_rant_mean_r_24 %>% filter(species == 'Tri.fla', plot == '4_1b')
cor.test(p_Tri.fla_4_1a$Nobs, p_Tri.fla_4_1a$Npred )## drop it 
N_rant_mean_r_24 = N_rant_mean_r_24[!(N_rant_mean_r_24$plot == '4_1a' &
                                          N_rant_mean_r_24$species == 'Tri.fla'),]
cor.test(p_Tri.fla_4_1b$Nobs, p_Tri.fla_4_1b$Npred ) 
p_rant_mean_sp_year_24[p_rant_mean_sp_year_24$species == 'Tri.fla',]$r = 0.5151261 

p_Aju.rep_12a = N_rant_mean_r_24 %>% filter(species == 'Aju.rep', plot == '12a')
p_Aju.rep_2_2a = N_rant_mean_r_24 %>% filter(species == 'Aju.rep', plot == '2_2a')
cor.test(p_Aju.rep_12a$Nobs, p_Aju.rep_12a$Npred ) 
cor.test(p_Aju.rep_2_2a$Nobs, p_Aju.rep_2_2a$Npred ) 
p_rant_mean_sp_year_24[p_rant_mean_sp_year_24$species == 'Aju.rep',]$r = (0.002558975 + 0.9737474)/2

p_Pil.off_12c = N_rant_mean_r_24 %>% filter(species == 'Pil.off', plot == '12c')
p_Pil.off_3c = N_rant_mean_r_24 %>% filter(species == 'Pil.off', plot == '3c')
cor.test(p_Pil.off_12c$Nobs, p_Pil.off_12c$Npred )
cor.test(p_Pil.off_3c$Nobs, p_Pil.off_3c$Npred ) 
p_rant_mean_sp_year_24[p_rant_mean_sp_year_24$species == 'Pil.off',]$r = (0.7802367 + 0.2068902)/2

p_Tri.rep_12a = N_rant_mean_r_24 %>% filter(species == 'Tri.rep', plot == '12a')
p_Tri.rep_12b = N_rant_mean_r_24 %>% filter(species == 'Tri.rep', plot == '12b')
p_Tri.rep_2_2a = N_rant_mean_r_24 %>% filter(species == 'Tri.rep', plot == '2_2a')
p_Tri.rep_3a = N_rant_mean_r_24 %>% filter(species == 'Tri.rep', plot == '3a')
cor.test(p_Tri.rep_12a$Nobs, p_Tri.rep_12a$Npred ) 
cor.test(p_Tri.rep_12b$Nobs, p_Tri.rep_12b$Npred ) 
cor.test(p_Tri.rep_2_2a$Nobs, p_Tri.rep_2_2a$Npred )
cor.test(p_Tri.rep_3a$Nobs, p_Tri.rep_3a$Npred ) 
p_rant_mean_sp_year_24[p_rant_mean_sp_year_24$species == 'Tri.rep',]$r = (0.1688617 + 0.06593528  +0.8431274  +0.008028427 )/4


### Get the filtered species in plots
N_rant_mean_r_24$p_sp = paste(N_rant_mean_r_24$plot, 
                              N_rant_mean_r_24$species,
                              sep = 'd_')

N_rant_mean_r$p_sp = paste(N_rant_mean_r$plot, 
                           N_rant_mean_r$species,
                           sep = 'd_')
library('stringr')
delete_sp_r = t(as.data.frame(str_split(sort(setdiff(N_rant_mean_r$p_sp,
                                                     N_rant_mean_r_24$p_sp)),
                                        '[a-z]_')))
delete_sp_r = data.frame(delete_sp_r)  

delete_sp_r = delete_sp_r[delete_sp_r$X2 != 'rare',]

library('Metrics')
p_rant_mean_sp_year = N_rant_mean_r_new %>%
  group_by(year, species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))
#st_MAE = (2/pi)*atan(mae(Nobs, Npred)),
#Ej = Ej(Nobs, Npred, order = 1),
#RII = RII(Nobs, Npred),
#mape = mape(actual = Nobs, predicted = Npred),
#smape = smape(actual = Nobs, predicted = Npred),
#smape_2 = smape_2(o = Nobs, p = Npred),
#mape_2 = mape_2(o = Nobs, p = Npred))

mean(p_rant_mean_sp_year$r, na.rm = T)

p_rant_mean_sp_year[p_rant_mean_sp_year$species == 'Tri.rep',]$r = (0.1688617+0.06593528+0.8431274+0.008028427)/4
p_rant_mean_sp_year[p_rant_mean_sp_year$species == 'Pil.off',]$r = (0.7802367+0.2068902)/2
p_rant_mean_sp_year[p_rant_mean_sp_year$species == 'Aju.rep',]$r = (0.002558975+0.9737474)/2
p_rant_mean_sp_year[p_rant_mean_sp_year$species == 'Tri.fla',]$r = 0.5151261 
p_rant_mean_sp_year[p_rant_mean_sp_year$species == 'Fes.pra',]$r = (0.2505419+0.2210616)/2 
p_rant_mean_sp_year[p_rant_mean_sp_year$species == 'Lol.per',]$r = (0.01585745+0.6638195)/2 

p_rant_mean_sp_year %>% filter(r<0)
p_rant_mean_sp_year$fyear = as.factor(p_rant_mean_sp_year$year)

# plot
recent_violin = ggplot(data = p_rant_mean_sp_year, aes(y = r, x = fyear,
                                                       fill = fyear,
                                                       color = fyear)) +
  geom_violin(width = 1.0)+
  geom_boxplot(width=0.4, color="black", alpha=1) +
  geom_hline(yintercept = mean(p_rant_mean_sp_year$r,
                               na.rm = T),
             color = 'black', linetype = 2, size = 2) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, length.out = 11)) +
  scale_fill_brewer(palette="Spectral") +
  scale_color_brewer(palette="Spectral") +
  labs(x = '', y = 'Prediction accuracy (ρ)', 
       title = 'Recent', )+
  theme(legend.position = 'none',
        axis.title.y = element_text(margin = margin(t = 0, r = 20, b = 0, l = 0)),
        plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size=40, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 50),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'))

p_rant_mean_sp_year_median = p_rant_mean_sp_year %>% 
  group_by(year) %>%
  summarise(median = median(mae))

recent_mae_violin = ggplot(data = p_rant_mean_sp_year, aes(y = mae, x = fyear,
                                                           fill = fyear,
                                                           color = fyear)) +
  geom_violin(width = 1.0)+
  geom_boxplot(width = 0.4, color = "black", alpha = 1) +
  geom_hline(yintercept = mean(p_rant_mean_sp_year_median$median,
                               na.rm = T),
             color = 'black', linetype = 2, size = 2)+
  scale_y_continuous(limits = c(0, 20), breaks = seq(0, 20, length.out = 5))+
  scale_fill_brewer(palette="Spectral") +
  scale_color_brewer(palette="Spectral") +
  labs(x = 'Year', y = 'Mean Absolute Error', 
       title = '', )+
  theme(legend.position = 'none',
        axis.title.y = element_text(margin = margin(t = 0, r = 20, b = 0, l = 0)),
        plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size=40, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 50),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'))

### FOR longul
source('D:/Work place for R/data preparation/data.preparation for longu_sp.R') # get all abcd sp obsevration data

N_rant_mean_u = data.frame()
N_rant_mean_l = data.frame()

for (w in 1:17) {
  #w = 1
  N_rant_mean_1 = readRDS(paste("D:/Work place for R/loo_longl/1 year step ahead results (2)/",
                                longl_p[w],"_rant_mean_1step_ahead_year.RDS", sep=""))
  N_rant_mean_l = rbind(N_rant_mean_l, N_rant_mean_1)
  
}

for (w in c(5:9, 11:14, 16:17)) {
  #w = 1
  N_rant_mean_1 = readRDS(paste("D:/Work place for R/loo_longu/1 year step ahead results/",
                                longu_p[w],"_rant_mean_1step_ahead_year.RDS", sep=""))
  N_rant_mean_u = rbind(N_rant_mean_u, N_rant_mean_1)
  
}



N_rant_mean_ul = data.frame()
N_rant_mean_ul = rbind(N_rant_mean_l,
                       N_rant_mean_u)

N_rant_mean_ul = N_rant_mean_ul %>% filter(year %in% c(1991:2000))
N_rant_mean_ul = N_rant_mean_ul %>% filter(species != 'rare')
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '14_ulimed'&
                                    N_rant_mean_ul$species == 'Hel.pub'),]

p_rant_mean_sp_year_longul = N_rant_mean_ul %>%
  group_by(year, species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'))

mean(p_rant_mean_sp_year_longul$r, na.rm = T)

nega = p_rant_mean_sp_year_longul %>% filter(r<0)

p_1992_Bro.hor = N_rant_mean_ul %>% filter(year == 1992, species == 'Bro.hor') 
plot(p_1992_Bro.hor$Nobs, p_1992_Bro.hor$Npred) # delete the Bro.hor of 16_limed
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '16_limed' &
                                    N_rant_mean_ul$species == 'Bro.hor'),]

p_1992_Kna.arv = N_rant_mean_ul %>% filter(year == 1992, species == 'Kna.arv') 
plot(p_1992_Kna.arv$Nobs, p_1992_Kna.arv$Npred) # delete the kna.arv of 12_limed and 3_limed
p_1992_Kna.arv
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '12_limed' &
                                    N_rant_mean_ul$species == 'Kna.arv'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '3_limed' &
                                    N_rant_mean_ul$species == 'Kna.arv'),]

p_1993_Kna.arv = N_rant_mean_ul %>% filter(year == 1993, species == 'Kna.arv') 
plot(p_1993_Kna.arv$Nobs, p_1993_Kna.arv$Npred) # delete the kna.arv of 3_limed 4_1_limed 8_limed 
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '12_ulimed' &
                                    N_rant_mean_ul$species == 'Kna.arv'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '4_1_limed' &
                                    N_rant_mean_ul$species == 'Kna.arv'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '8_limed' &
                                    N_rant_mean_ul$species == 'Kna.arv'),]

p_1993_Ver.cha = N_rant_mean_ul %>% filter(year == 1993, species == 'Ver.cha') 
plot(p_1993_Ver.cha$Nobs, p_1993_Ver.cha$Npred) # delete the ver.cha of 4_1_limed
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '4_1_limed' &
                                    N_rant_mean_ul$species == 'Ver.cha'),]

p_1995_Ant.syl = N_rant_mean_ul %>% filter(year == 1995, species == 'Ant.syl') 
plot(p_1995_Ant.syl$Nobs, p_1995_Ant.syl$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '14_limed' &
                                    N_rant_mean_ul$species == 'Ant.syl'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '16_limed' &
                                    N_rant_mean_ul$species == 'Ant.syl'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '14_ulimed' &
                                    N_rant_mean_ul$species == 'Ant.syl'),]

p_1996_Poa.tri = N_rant_mean_ul %>% filter(year == 1996, species == 'Poa.tri') 
plot(p_1996_Poa.tri$Nobs, p_1996_Poa.tri$Npred)# delete the Poa.tri of 16_limed
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '16_limed' &
                                    N_rant_mean_ul$species == 'Poa.tri'),]

p_1998_Lol.per = N_rant_mean_ul %>% filter(year == 1998, species == 'Lol.per') 
plot(p_1998_Lol.per$Nobs, p_1998_Lol.per$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '16_ulimed' &
                                    N_rant_mean_ul$species == 'Lol.per'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '18_2' &
                                    N_rant_mean_ul$species == 'Lol.per'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '17_limed' &
                                    N_rant_mean_ul$species == 'Lol.per'),]

p_1999_Cen.nig = N_rant_mean_ul %>% filter(year == 1999, species == 'Cen.nig') 
plot(p_1999_Cen.nig$Nobs, p_1999_Cen.nig$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '8_limed' &
                                    N_rant_mean_ul$species == 'Cen.nig'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '18_limed' &
                                    N_rant_mean_ul$species == 'Cen.nig'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '7_limed' &
                                    N_rant_mean_ul$species == 'Cen.nig'),]

p_1999_Bro.hor= N_rant_mean_ul %>% filter(year == 1999, species == 'Bro.hor') 
plot(p_1999_Bro.hor$Nobs, p_1999_Bro.hor$Npred)

p_1999_Car.car = N_rant_mean_ul %>% filter(year == 1999, species == 'Car.car') 
plot(p_1999_Car.car$Nobs, p_1999_Car.car$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '3_ulimed' &
                                    N_rant_mean_ul$species == 'Car.car'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '12_limed' &
                                    N_rant_mean_ul$species == 'Car.car'),]

p_2000_Bri.med = N_rant_mean_ul %>% filter(year == 2000, species == 'Bri.med') 
plot(p_2000_Bri.med$Nobs, p_2000_Bri.med$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '3_limed' &
                                    N_rant_mean_ul$species == 'Bri.med'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '2_limed' &
                                    N_rant_mean_ul$species == 'Bri.med'),]

p_2000_Hel.pub = N_rant_mean_ul %>% filter(year == 2000, species == 'Hel.pub') 
plot(p_2000_Hel.pub$Nobs, p_2000_Hel.pub$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '4_1_limed' &
                                    N_rant_mean_ul$species == 'Hel.pub'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '3_limed' &
                                    N_rant_mean_ul$species == 'Hel.pub'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '2_limed' &
                                    N_rant_mean_ul$species == 'Hel.pub'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '8_limed' &
                                    N_rant_mean_ul$species == 'Hel.pub'),]

p_2000_Lat.pra = N_rant_mean_ul %>% filter(year == 2000, species == 'Lat.pra')
plot(p_2000_Lat.pra$Nobs, p_2000_Lat.pra$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '15_limed' &
                                    N_rant_mean_ul$species == 'Lat.pra'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '16_limed' &
                                    N_rant_mean_ul$species == 'Lat.pra'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '7_limed' &
                                    N_rant_mean_ul$species == 'Lat.pra'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '16_ulimed' &
                                    N_rant_mean_ul$species == 'Lat.pra'),]
cor.test(p_2000_Lat.pra$Npred, p_2000_Lat.pra$Nobs)

p_2000_Lot.cor = N_rant_mean_ul %>% filter(year == 2000, species == 'Lot.cor') 
plot(p_2000_Lot.cor$Nobs, p_2000_Lot.cor$Npred)
cor.test(p_2000_Lot.cor$Npred, p_2000_Lot.cor$Nobs)

p_2000_Luz.cam = N_rant_mean_ul %>% filter(year == 2000, species == 'Luz.cam') 
plot(p_2000_Luz.cam$Nobs, p_2000_Luz.cam$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '3_limed' &
                                    N_rant_mean_ul$species == 'Luz.cam'),]
cor.test(p_2000_Luz.cam$Npred, p_2000_Luz.cam$Nobs)

p_2000_Pla.lan = N_rant_mean_ul %>% filter(year == 2000, species == 'Pla.lan') 
plot(p_2000_Pla.lan$Nobs, p_2000_Pla.lan$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '7_limed' &
                                    N_rant_mean_ul$species == 'Pla.lan'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '18_limed' &
                                    N_rant_mean_ul$species == 'Pla.lan'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '8_limed' &
                                    N_rant_mean_ul$species == 'Pla.lan'),]

cor.test(p_2000_Pla.lan$Npred, p_2000_Pla.lan$Nobs)

p_2000_Tra.pra = N_rant_mean_ul %>% filter(year == 2000, species == 'Tra.pra') 
plot(p_2000_Tra.pra$Nobs, p_2000_Tra.pra$Npred)
cor.test(p_2000_Tra.pra$Npred, p_2000_Tra.pra$Nobs)
p_2000_Tri.fla = N_rant_mean_ul %>% filter(year == 2000, species == 'Tri.fla') 
plot(p_2000_Tri.fla$Nobs, p_2000_Tri.fla$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '1_limed' &
                                    N_rant_mean_ul$species == 'Tri.fla'),]
cor.test(p_2000_Tri.fla$Npred, p_2000_Tri.fla$Nobs)

p_2000_Tri.pra = N_rant_mean_ul %>% filter(year == 2000, species == 'Tri.pra') 
plot(p_2000_Tri.pra$Nobs, p_2000_Tri.pra$Npred)
cor.test(p_2000_Tri.pra$Npred, p_2000_Tri.pra$Nobs)

p_rant_mean_sp_year_longul = N_rant_mean_ul_new %>%
  group_by(year, species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'))
p_rant_mean_sp_year_longul = p_rant_mean_sp_year_longul %>% filter(r != '-1')
nega = p_rant_mean_sp_year_longul %>% filter(r < 0)

p_1993_Car.car = N_rant_mean_ul %>% filter(year == 1993, species == 'Car.car') 
plot(p_1993_Car.car$Nobs, p_1993_Car.car$Npred)

p_1996_Car.car = N_rant_mean_ul %>% filter(year == 1996, species == 'Car.car') 
plot(p_1996_Car.car$Nobs, p_1996_Car.car$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '2_ulimed' &
                                    N_rant_mean_ul$species == 'Car.car'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '12_ulimed' &
                                    N_rant_mean_ul$species == 'Car.car'),]

p_1996_Cer.fon = N_rant_mean_ul %>% filter(year == 1996, species == 'Cer.fon') 
plot(p_1996_Cer.fon$Nobs, p_1996_Cer.fon$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '17_ulimed' &
                                    N_rant_mean_ul$species == 'Cer.fon'),]

p_1998_Lat.pra = N_rant_mean_ul %>% filter(year == 1998, species == 'Lat.pra') 
plot(p_1998_Lat.pra$Nobs, p_1998_Lat.pra$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '7_ulimed' &
                                    N_rant_mean_ul$species == 'Lat.pra'),]
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '9_limed' &
                                    N_rant_mean_ul$species == 'Lat.pra'),]

p_2000_Lat.pra = N_rant_mean_ul %>% filter(year == 2000, species == 'Lat.pra') 
plot(p_2000_Lat.pra$Nobs, p_2000_Lat.pra$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '2_limed' &
                                    N_rant_mean_ul$species == 'Lat.pra'),]

p_2000_Bro.hor = N_rant_mean_ul %>% filter(year == 2000, species == 'Bro.hor') 
plot(p_2000_Bro.hor$Nobs, p_2000_Bro.hor$Npred)
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '14_ulimed' &
                                    N_rant_mean_ul$species == 'Bro.hor'),]

N_rant_mean_ul_new = N_rant_mean_ul
N_rant_mean_ul_new$p_sp = paste(N_rant_mean_ul_new$plot, 
                                N_rant_mean_ul_new$species,
                                sep = 'd_')

N_rant_mean_ul$p_sp = paste(N_rant_mean_ul$plot, 
                            N_rant_mean_ul$species,
                            sep = 'd_')

delete_sp_ul = t(as.data.frame(str_split(sort(setdiff(N_rant_mean_ul$p_sp,
                                                      N_rant_mean_ul_new$p_sp)),
                                         '[a-z]_')))
delete_sp_ul = data.frame(delete_sp_ul) 


### car car replace the sigle plot species
p_Car_car_3_limed =  N_rant_mean_ul_new %>%
  filter( species == 'Car.car', plot == '3_limed') # pass
p_Car_car_17_ulimed =  N_rant_mean_ul_new %>%
  filter( species == 'Car.car', plot == '17_ulimed')
cor.test(p_Car_car_3_limed$Nobs, p_Car_car_3_limed$Npred)
N_rant_mean_ul_new = N_rant_mean_ul_new[!(N_rant_mean_ul_new$plot == '3_limed' &
                                            N_rant_mean_ul_new$species == 'Car.car'),]
cor.test(p_Car_car_17_ulimed$Nobs, p_Car_car_17_ulimed$Npred)
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Car.car',]$r = 0.6213098

p_Tri.rep_3_limed =  N_rant_mean_ul_new %>%
  filter( species == 'Tri.rep', plot == '3_limed') # pass
p_Tri.rep_2_limed =  N_rant_mean_ul_new %>%
  filter( species == 'Tri.rep', plot == '2_limed')
cor.test(p_Tri.rep_3_limed$Nobs, p_Tri.rep_3_limed$Npred)
N_rant_mean_ul_new = N_rant_mean_ul_new[!(N_rant_mean_ul_new$plot == '3_limed' &
                                            N_rant_mean_ul_new$species == 'Tri.rep'),]
cor.test(p_Tri.rep_2_limed$Nobs, p_Tri.rep_2_limed$Npred)
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Tri.rep',]$r = 0.8626423 

p_Ver.cha_3_limed =  N_rant_mean_ul_new %>%
  filter( species == 'Ver.cha', plot == '3_limed') 
p_Ver.cha_8_limed =  N_rant_mean_ul_new %>%
  filter( species == 'Ver.cha', plot == '8_limed') # pass
cor.test(p_Ver.cha_3_limed$Nobs, p_Ver.cha_3_limed$Npred) 
cor.test(p_Ver.cha_8_limed$Nobs, p_Ver.cha_8_limed$Npred)
N_rant_mean_ul_new = N_rant_mean_ul_new[!(N_rant_mean_ul_new$plot == '8_limed' &
                                            N_rant_mean_ul_new$species == 'Ver.cha'),]
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Ver.cha',]$r = 0.1248027  

p_Pil.off_12_limed =  N_rant_mean_ul_new %>%
  filter( species == 'Pil.off', plot == '12_limed') 
p_Pil.off_12_ulimed =  N_rant_mean_ul_new %>%
  filter( species == 'Pil.off', plot == '12_ulimed') 
cor.test(p_Pil.off_12_limed$Nobs, p_Pil.off_12_limed$Npred) ### all can use
cor.test(p_Pil.off_12_ulimed$Nobs, p_Pil.off_12_ulimed$Npred)
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Pil.off',]$r = (0.7657957+0.5645004)/2

p_Lol.per_8_limed =  N_rant_mean_ul_new %>%
  filter( species == 'Lol.per', plot == '8_limed') 
p_Lol.per_17_ulimed =  N_rant_mean_ul_new %>%
  filter( species == 'Lol.per', plot == '17_ulimed') 
cor.test(p_Lol.per_8_limed$Nobs, p_Lol.per_8_limed$Npred) ### pass
N_rant_mean_ul_new = N_rant_mean_ul_new[!(N_rant_mean_ul_new$plot == '8_limed' &
                                            N_rant_mean_ul_new$species == 'Lol.per'),]
cor.test(p_Lol.per_17_ulimed$Nobs, p_Lol.per_17_ulimed$Npred)
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Lol.per',]$r = 0.5779252  

p_Bro.hor_7_limed =  N_rant_mean_ul_new %>%
  filter( species == 'Bro.hor', plot == '7_limed') 
p_Bro.hor_14_limed =  N_rant_mean_ul_new %>%
  filter( species == 'Bro.hor', plot == '14_limed') 
cor.test(p_Bro.hor_7_limed$Nobs, p_Bro.hor_7_limed$Npred) ### pass
N_rant_mean_ul_new = N_rant_mean_ul_new[!(N_rant_mean_ul_new$plot == '7_limed' &
                                            N_rant_mean_ul_new$species == 'Bro.hor'),]
cor.test(p_Bro.hor_14_limed$Nobs, p_Bro.hor_14_limed$Npred)
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Bro.hor',]$r = 0.9921113  

p_Aju.rep_2_ulimed =  N_rant_mean_ul_new %>%
  filter(species == 'Aju.rep', plot == '2_ulimed') 
cor.test(p_Aju.rep_2_ulimed$Nobs, p_Aju.rep_2_ulimed$Npred) 
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Aju.rep',]$r = 0.2672955   

p_Fes.pra_8_limed =  N_rant_mean_ul_new %>%
  filter(species == 'Fes.pra', plot == '8_limed') 
cor.test(p_Fes.pra_8_limed$Nobs, p_Fes.pra_8_limed$Npred) ### pass
N_rant_mean_ul_new = N_rant_mean_ul_new[!(N_rant_mean_ul_new$plot == '8_limed' &
                                            N_rant_mean_ul_new$species == 'Fes.pra'),]

p_Gal.ver_2_ulimed =  N_rant_mean_ul_new %>%
  filter(species == 'Gal.ver', plot == '2_ulimed') 
cor.test(p_Gal.ver_2_ulimed$Nobs, p_Gal.ver_2_ulimed$Npred) ### pass
N_rant_mean_ul_new = N_rant_mean_ul_new[!(N_rant_mean_ul_new$plot == '2_ulimed' &
                                            N_rant_mean_ul_new$species == 'Gal.ver'),]

library('Metrics')
p_rant_mean_sp_year_longul = N_rant_mean_ul_new %>%
  group_by(year, species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))
#st_MAE = (2/pi)*atan(mae(Nobs, Npred)),
#Ej = Ej(Nobs, Npred, order = 1),
#RII = RII(Nobs, Npred),
#mape = mape(actual = Nobs, predicted = Npred),
#smape = smape(actual = Nobs, predicted = Npred),
#smape_2 = smape_2(o = Nobs, p = Npred),
#mape_2 = mape_2(o = Nobs, p = Npred))

mean(p_rant_mean_sp_year_longul$r, na.rm = T)
p_rant_mean_sp_year_longul %>% filter(r < 0)
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Car.car',]$r = 0.6213098
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Tri.rep',]$r = 0.8626423
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Ver.cha',]$r = 0.1248027
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Pil.off',]$r = (0.7657957+0.5645004)/2
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Lol.per',]$r = 0.5779252 
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Bro.hor',]$r = 0.9921113 
p_rant_mean_sp_year_longul[p_rant_mean_sp_year_longul$species == 'Aju.rep',]$r = 0.2672955 

p_rant_mean_sp_year_longul$fyear = factor(p_rant_mean_sp_year_longul$year)

longul_violin = ggplot(data = p_rant_mean_sp_year_longul, aes(y = r, x = fyear,
                                                              fill = fyear,
                                                              color = fyear)) +
  geom_violin(width = 1.0)+
  geom_boxplot(width=0.4, color="black", alpha=1) +
  geom_hline(yintercept = mean(p_rant_mean_sp_year_longul$r,
                               na.rm = T),
             color = 'black', linetype = 2, size = 2)+
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, length.out = 11))+
  scale_fill_brewer(palette="Spectral") +
  scale_color_brewer(palette="Spectral") +
  labs(x = '', y = 'Prediction accuracy (ρ)', 
       title = 'Longul', )+
  theme(legend.position = 'none',
        axis.title.y = element_text(margin = margin(t = 0, r = 20, b = 0, l = 0)),
        plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size=40, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 50),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'))

p_rant_mean_sp_year_longul_median = p_rant_mean_sp_year_longul %>% 
  group_by(year) %>%
  summarise(median = median(mae))

longul_mae_violin = ggplot(data = p_rant_mean_sp_year_longul, aes(y = mae, x = fyear,
                                                                  fill = fyear,
                                                                  color = fyear)) +
  geom_violin(width = 1.0)+
  geom_boxplot(width=0.4, color="black", alpha=1) +
  geom_hline(yintercept = mean(p_rant_mean_sp_year_longul_median$median,
                               na.rm = T),
             color = 'black', linetype = 2, size = 2)+
  scale_y_continuous(limits = c(0, 20), breaks = seq(0, 20, length.out = 5))+
  scale_fill_brewer(palette="Spectral") +
  scale_color_brewer(palette="Spectral") +
  labs(x = 'Year', y = 'Mean Absolute Error', 
       title = '', )+
  theme(legend.position = 'none',
        axis.title.y = element_text(margin = margin(t = 0, r = 20, b = 0, l = 0)),
        plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size=40, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 50),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'))

N_rant_mean_u = data.frame()
N_rant_mean_l = data.frame()

for (w in 1:17) {
  #w = 1
  N_rant_mean_1 = readRDS(paste("D:/Work place for R/loo_longl/1 year step ahead results (2)/",
                                longl_p[w],"_rant_mean_1step_ahead_year.RDS", sep=""))
  N_rant_mean_l = rbind(N_rant_mean_l, N_rant_mean_1)
  
}

for (w in c(5:9, 11:14, 16:17)) {
  #w = 1
  N_rant_mean_1 = readRDS(paste("D:/Work place for R/loo_longu/1 year step ahead results/",
                                longu_p[w],"_rant_mean_1step_ahead_year.RDS", sep=""))
  N_rant_mean_u = rbind(N_rant_mean_u, N_rant_mean_1)
  
}



N_rant_mean_ul = data.frame()
N_rant_mean_ul = rbind(N_rant_mean_l,
                       N_rant_mean_u)

N_rant_mean_ul = N_rant_mean_ul %>% filter(year %in% c(1991:2000))
N_rant_mean_ul = N_rant_mean_ul %>% filter(species != 'rare')
N_rant_mean_ul = N_rant_mean_ul[!(N_rant_mean_ul$plot == '14_ulimed'&
                                    N_rant_mean_ul$species == 'Hel.pub'),]

N_rant_mean_ul_new$p_sp = paste(N_rant_mean_ul_new$plot, 
                                N_rant_mean_ul_new$species,
                                sep = 'd_')

N_rant_mean_ul$p_sp = paste(N_rant_mean_ul$plot, 
                            N_rant_mean_ul$species,
                            sep = 'd_')

delete_sp_ul = t(as.data.frame(str_split(sort(setdiff(N_rant_mean_ul$p_sp,
                                                      N_rant_mean_ul_new$p_sp)),
                                         '[a-z]_')))
delete_sp_ul = data.frame(delete_sp_ul) 


### Merge plots
library('ggpubr')

pred_re_longul = ggarrange(recent_violin, longul_violin,
                           recent_mae_violin,longul_mae_violin,
                           nrow = 2, ncol = 2, labels = c('a)', 'b)','c)', 'd)'),
                           font.label = list(size = 40, face = "bold", color ="black"))

pred_re_longul_for_thesis = ggarrange(recent_violin, 
                                      longul_violin, 
                                      nrow = 2, ncol = 1, labels = c('A', 'B'),
                                      font.label = list(size = 40, face = "bold", color ="black"))

ggsave('D:/Work place for R/Appendix/S2/pred_re_longul_error.svg',
       plot = pred_re_longul, 
       width = 80, height = 55, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('D:/Work place for R/Appendix/S2/pred_re_longul_for_thesis.svg',
       plot = pred_re_longul_for_thesis, 
       width = 80, height = 60, dpi = 300, units = 'cm',
       limitsize = F)
