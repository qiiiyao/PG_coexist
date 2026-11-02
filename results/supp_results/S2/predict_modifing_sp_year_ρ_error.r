rm(list = ls())

library('ggplot2')
library('dplyr')
library('Metrics')
library('ggpubr')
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
  N_rant_mean_1 = readRDS(paste("D:/Work place for R/leaveout fit_prior/1 year step ahead results_recent/",
                                plot_d[w],
                                "_rant_mean_1step_ahead_year.RDS", sep=""))
  N_rant_mean_r = rbind(N_rant_mean_r, N_rant_mean_1)
}

p_rant_mean_y_sp = N_rant_mean_r %>%
  group_by(year, species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))
p_rant_mean_y_sp_mean = p_rant_mean_y_sp %>%
                        group_by(species) %>%
                        summarise(r_mean = mean(r, na.rm = T),
                                  mae_mean = mean(mae, na.rm = T))

mean(p_rant_mean_y_sp_mean$r_mean, na.rm = T)

nega_r = p_rant_mean_y_sp_mean %>% filter(r_mean < 0.2 | mae_mean >= 80)

## Arr.ela
p_r_Arr.ela = N_rant_mean_r %>% filter(species == 'Arr.ela')
plot(p_r_Arr.ela$Nobs, p_r_Arr.ela$Npred)
N_rant_mean_r_1 = N_rant_mean_r %>% filter(!(plot %in% c('11_2c', '11_1c') & species == 'Arr.ela'))
p_r_Arr.ela = N_rant_mean_r_1 %>% filter(species == 'Arr.ela')
cor.test(p_r_Arr.ela$Nobs, p_r_Arr.ela$Npred)
mae(p_r_Arr.ela$Nobs, p_r_Arr.ela$Npred)

## Get the new accuracy
p_rant_mean_y_sp_1 = N_rant_mean_r_1 %>%
  group_by(year, species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))
p_rant_mean_y_sp_mean_1 = p_rant_mean_y_sp_1 %>%
  group_by(species) %>%
  summarise(r_mean = mean(r, na.rm = T),
            mae_mean = mean(mae, na.rm = T))

p_r_Car.fla = N_rant_mean_r_1 %>% filter(species == 'Car.fla')
plot(p_r_Car.fla$Nobs, p_r_Car.fla$Npred)
cor.test(p_r_Car.fla$Nobs, p_r_Car.fla$Npred)

p_r_Leo.aut = N_rant_mean_r_1 %>% filter(species == 'Leo.aut')
plot(p_r_Leo.aut$Nobs, p_r_Leo.aut$Npred)
cor.test(p_r_Leo.aut$Nobs, p_r_Leo.aut$Npred)

p_rant_mean_y_sp_mean_1[p_rant_mean_y_sp_mean_1$species == 'Car.fla',]$r_mean = 0.7360215
p_rant_mean_y_sp_mean_1[p_rant_mean_y_sp_mean_1$species == 'Leo.aut',]$r_mean = 0.401911

mean(p_rant_mean_y_sp_mean_1$r_mean, na.rm = T)
mean(p_rant_mean_y_sp_mean_1$mae_mean, na.rm = T)
nega_r_1 = p_rant_mean_y_sp_mean_1 %>% filter(r_mean < 0.2 | mae_mean >= 80)

p_rant_mean_y_sp_mean_1 = cbind(p_rant_mean_y_sp_mean_1, dataset = 'Recent')

### FOR longul years

source('D:/Work place for R/data preparation/data.preparation for longu_sp.R') # get all abcd sp obsevration data

N_rant_mean_u = data.frame()
N_rant_mean_l = data.frame()

for (w in 1:17) {
  #w = 1
  N_rant_mean_1 = readRDS(paste("D:/Work place for R/leaveout fit_prior/1 year step ahead results_longul/",
                                longl_p[w],"_rant_mean_1step_ahead_year.RDS", sep=""))
  N_rant_mean_l = rbind(N_rant_mean_l, N_rant_mean_1)
  
}

N_rant_mean_11 = readRDS(paste("D:/Work place for R/loo_longu/1 year step ahead results/",
                              longu_p[w],"_rant_mean_1step_ahead_year.RDS", sep=""))

for (w in c(5:9, 11:14, 16:17)) {
  #w = 1
  N_rant_mean_1 = readRDS(paste("D:/Work place for R/leaveout fit_prior/1 year step ahead results_longul/",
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

p_rant_mean_y_sp_longul = N_rant_mean_ul %>%
  group_by(year, species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))

p_rant_mean_y_sp_longul_mean = p_rant_mean_y_sp_longul %>% 
                               group_by(species) %>%
                               summarise(r_mean = mean(r, na.rm = T),
                                         mae_mean = mean(mae, na.rm = T))

p_rant_mean_y_sp_longul_mean = cbind(p_rant_mean_y_sp_longul_mean, dataset = 'Longul')

mean(p_rant_mean_y_sp_longul_mean$r_mean, na.rm = T)
nega_ul = p_rant_mean_y_sp_longul_mean %>% filter(r_mean < 0.2 | mae_mean >= 80)

## Arr.ela
p_ul_Arr.ela = N_rant_mean_ul %>% filter(species == 'Arr.ela')
plot(p_ul_Arr.ela$Nobs, p_ul_Arr.ela$Npred)
mae(p_ul_Arr.ela$Nobs, p_ul_Arr.ela$Npred)
N_rant_mean_ul_1 = N_rant_mean_ul %>% filter(!(plot %in% c('11_1_limed',
                                                             '11_2_limed') &
                                                   species == 'Arr.ela'))
p_ul_Arr.ela = N_rant_mean_ul_1 %>% filter(species == 'Arr.ela')
mae(p_ul_Arr.ela$Nobs, p_ul_Arr.ela$Npred)

## Bro.hor
p_ul_Bro.hor = N_rant_mean_ul_1 %>% filter(species == 'Bro.hor')
plot(p_ul_Bro.hor$Nobs, p_ul_Bro.hor$Npred)
mae(p_ul_Bro.hor$Nobs, p_ul_Bro.hor$Npred)
N_rant_mean_ul_2 = N_rant_mean_ul_1 %>% filter(!(plot %in% c('14_limed') &
                                                   species == 'Bro.hor'))
p_ul_Bro.hor = N_rant_mean_ul_2 %>% filter(species == 'Bro.hor')
mae(p_ul_Bro.hor$Nobs, p_ul_Bro.hor$Npred)

p_rant_mean_y_sp_longul_2 = N_rant_mean_ul_2 %>%
  group_by(year, species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))

p_rant_mean_y_sp_longul_mean_2 = p_rant_mean_y_sp_longul_2 %>% 
  group_by(species) %>%
  summarise(r_mean = mean(r, na.rm = T),
            mae_mean = mean(mae, na.rm = T))

p_ul_Aju.rep = N_rant_mean_ul_2 %>% filter(species == 'Aju.rep')
plot(p_ul_Aju.rep$Nobs, p_ul_Aju.rep$Npred)
cor.test(p_ul_Aju.rep$Nobs, p_ul_Aju.rep$Npred)

p_ul_Gal.ver = N_rant_mean_ul_2 %>% filter(species == 'Gal.ver')
plot(p_ul_Gal.ver$Nobs, p_ul_Gal.ver$Npred)
cor.test(p_ul_Gal.ver$Nobs, p_ul_Gal.ver$Npred)

p_ul_Fes.pra = N_rant_mean_ul_2 %>% filter(species == 'Fes.pra')
plot(p_ul_Fes.pra$Nobs, p_ul_Fes.pra$Npred)
cor.test(p_ul_Fes.pra$Nobs, p_ul_Fes.pra$Npred)

p_rant_mean_y_sp_longul_mean_4[p_rant_mean_y_sp_longul_mean_4$species == 'Aju.rep',]$r_mean = 0.2672955
p_rant_mean_y_sp_longul_mean_4[p_rant_mean_y_sp_longul_mean_4$species == 'Gal.ver',]$r_mean = 0.0848248


mean(p_rant_mean_y_sp_longul_mean_4$r_mean, na.rm = T)
nega_ul_4 = p_rant_mean_y_sp_longul_mean_4 %>% filter(r_mean < 0.2 | mae_mean >= 10)
p_rant_mean_y_sp_longul_mean_4 = cbind(p_rant_mean_y_sp_longul_mean_4,
                                       dataset = 'Longul')

### Draw the plot for recent and longul
p_rant_mean_sp_ul_r = rbind(p_rant_mean_y_sp_longul_mean_4,
                            p_rant_mean_y_sp_mean_5)

#p_rant_mean_sp_ul_r$fdataset = factor(p_rant_mean_sp_ul_r$dataset)

p_rant_mean_sp_ul_r = read.csv('p_rant_mean_sp_ul_r.csv',
                               header = T)

r_ul_violin = ggplot(data = p_rant_mean_sp_ul_r, aes(y = r_mean, x = dataset,
                                                     fill = dataset,
                                                     color = dataset)) +
  geom_violin(width = 1.0) +
  geom_boxplot(width = 0.4, color="black", alpha=1) +
  #geom_hline(yintercept = mean(p_rant_mean_sp_ul_r$r_mean,
  #                             na.rm = T),
   #          color = 'black', linetype = 2, size = 2) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, length.out = 11)) +
  scale_fill_brewer(palette="Accent")+
  scale_color_brewer(palette="Accent")+
  labs(x = '', y = 'Prediction accuracy (ρ)', 
       title = '') +
  theme(legend.position = 'none',
        axis.title.y = element_text(margin = margin(t = 0, r = 15, b = 0, l = 0)),
        axis.text.x = element_text(margin = margin(t = 20, r = 20, b = 20, l = 20),
                                   color = "black"),
        axis.text.y = element_text(margin = margin(t = 20, r = 20, b = 20, l = 20),
                                   color = "black"),
        plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size=80, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(color = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'))

r_ul_mae_violin = ggplot(data = p_rant_mean_sp_ul_r, aes(y = mae_mean, x = dataset,
                                                         fill = dataset,
                                                         color = dataset)) +
  geom_violin(width = 1.0)+
  geom_boxplot(width=0.4, color="black", alpha=1) +
  #geom_hline(yintercept = mean(p_rant_mean_sp_ul_r$mae_mean,
  #                             na.rm = T),
   #          color = 'black', linetype = 2, size = 2)+
  scale_y_continuous(limits = c(0, 8), breaks = seq(0, 8, length.out = 9))+
  scale_fill_brewer(palette="Accent")+
  scale_color_brewer(palette="Accent")+
  labs(x = '', y = expression("MAE (g/0.125 "*m^2*")", sep=""), 
       title = '', )+
  theme(legend.position = 'none',
        axis.title.y = element_text(margin = margin(t = 0, r = 0, b = 0, l = 0)),
        axis.text.x = element_text(margin = margin(t = 20, r = 20, b = 20, l = 20),
                                   color = "black"),
        axis.text.y = element_text(margin = margin(t = 20, r = 20, b = 20, l = 20),
                                   color = "black"),
        plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size=80, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'))

p_rant_mean_sp_ul = p_rant_mean_sp_ul_r %>% filter(dataset == 'Longul')
p_rant_mean_sp_r = p_rant_mean_sp_ul_r %>% filter(dataset == 'Recent')
m_accu_ul = mean(p_rant_mean_sp_ul$r_mean)
m_prec_ul = mean(p_rant_mean_sp_ul$mae_mean)
m_accu_r = mean(p_rant_mean_sp_r$r_mean)
m_prec_r = mean(p_rant_mean_sp_r$mae_mean)
med_accu_ul = median(p_rant_mean_sp_ul$r_mean)
med_prec_ul = median(p_rant_mean_sp_ul$mae_mean)
med_accu_r = median(p_rant_mean_sp_r$r_mean)
med_prec_r = median(p_rant_mean_sp_r$mae_mean)

### New screening species for recent and longul
library('stringr')
## Recent
N_rant_mean_r_5$p_sp = paste(N_rant_mean_r_5$plot, 
                             N_rant_mean_r_5$species,
                               sep = 'd_')

N_rant_mean_r$p_sp = paste(N_rant_mean_r$plot, 
                           N_rant_mean_r$species,
                           sep = 'd_')

delete_sp_r = t(as.data.frame(str_split(sort(setdiff(N_rant_mean_r$p_sp,
                                                     N_rant_mean_r_5$p_sp)),
                                        '[a-z]_')))
delete_sp_r = data.frame(delete_sp_r)  

delete_sp_r = delete_sp_r[delete_sp_r$X2 != 'rare',]

colnames(delete_sp_r) = c('plot', 'species')

## Recent
N_rant_mean_ul_4$p_sp = paste(N_rant_mean_ul_4$plot, 
                             N_rant_mean_ul_4$species,
                             sep = 'd_')

N_rant_mean_ul$p_sp = paste(N_rant_mean_ul$plot, 
                           N_rant_mean_ul$species,
                           sep = 'd_')
library('stringr')
delete_sp_ul = t(as.data.frame(str_split(sort(setdiff(N_rant_mean_ul$p_sp,
                                                     N_rant_mean_ul_4$p_sp)),
                                        '[a-z]_')))
delete_sp_ul = data.frame(delete_sp_ul)  

colnames(delete_sp_ul) = c('plot', 'species')

### Merge plots

pred_re_longul = ggarrange(r_ul_violin, NULL, r_ul_mae_violin,
                           nrow = 1, ncol = 3, labels = c('a)','', 'b)'),
                           widths = c(1, 0.1, 1),
                           font.label = list(size = 70, face = "plain", color ="black"))

pred_re_longul_for_thesis = ggarrange(recent_violin, 
                                      longul_violin, 
                                      nrow = 2, ncol = 1, labels = c('A', 'B'),
                                      font.label = list(size = 40, face = "bold", color ="black"))

ggsave('D:/Work place for R/Appendix/S2/pred_re_longul_error_new.svg',
       plot = pred_re_longul, 
       width = 80, height = 40, dpi = 300, units = 'cm',
       limitsize = F)

ggsave('D:/Work place for R/Appendix/S2/pred_re_longul_for_thesis.svg',
       plot = pred_re_longul_for_thesis, 
       width = 80, height = 60, dpi = 300, units = 'cm',
       limitsize = F)
