rm(list = ls())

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

p_rant_mean_sp = N_rant_mean_r %>%
  group_by(species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))
p_rant_mean_sp = cbind(p_rant_mean_sp, dataset = 'Recent')

mean(p_rant_mean_sp$r, na.rm = T)
nega_r = p_rant_mean_sp %>% filter(r < 0 | mae >= 10)
unique(nega_r$species)

## Arr.ela
p_r_Arr.ela = N_rant_mean_r %>% filter(species == 'Arr.ela')
plot(p_r_Arr.ela$Nobs, p_r_Arr.ela$Npred)
N_rant_mean_r_1 = N_rant_mean_r %>% filter(!(plot %in% c('11_2c', '11_1c',
                                                         '16d') & species == 'Arr.ela'))
p_r_Arr.ela = N_rant_mean_r_1 %>% filter(species == 'Arr.ela')
cor.test(p_r_Arr.ela$Nobs, p_r_Arr.ela$Npred)
mae(p_r_Arr.ela$Nobs, p_r_Arr.ela$Npred)

## Get the new accuracy
p_rant_mean_sp_1 = N_rant_mean_r_1 %>%
  group_by(species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))
p_rant_mean_sp_1 = cbind(p_rant_mean_sp_1, dataset = 'Recent')

mean(p_rant_mean_sp_1$r, na.rm = T)
nega_r_1 = p_rant_mean_sp_1 %>% filter(r < 0 | mae >= 10)


### FOR longul years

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

p_rant_mean_sp_longul = N_rant_mean_ul %>%
  group_by(species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))

p_rant_mean_sp_longul = cbind(p_rant_mean_sp_longul, dataset = 'Longul')

mean(p_rant_mean_sp_longul$r, na.rm = T)
nega_ul = p_rant_mean_sp_longul %>% filter(r < 0 | mae >= 10)

## Arr.ela
p_ul_Arr.ela = N_rant_mean_ul %>% filter(species == 'Arr.ela')
plot(p_ul_Arr.ela$Nobs, p_ul_Arr.ela$Npred)
N_rant_mean_ul_1 = N_rant_mean_ul %>% filter(!(plot %in% c('11_2_limed',
                                                           '11_1_limed',
                                                           '16_ulimed') 
                                               & species == 'Arr.ela'))
p_ul_Arr.ela = N_rant_mean_ul_1 %>% filter(species == 'Arr.ela')
cor.test(p_ul_Arr.ela$Nobs, p_ul_Arr.ela$Npred)
mae(p_ul_Arr.ela$Nobs, p_ul_Arr.ela$Npred)

## Fes.pra
p_ul_Fes.pra = N_rant_mean_ul_1 %>% filter(species == 'Fes.pra')
plot(p_ul_Fes.pra$Nobs, p_ul_Fes.pra$Npred)
N_rant_mean_ul_2 = N_rant_mean_ul_1 %>% filter(!(plot %in% c('8_limed') 
                                               & species == 'Fes.pra'))
p_ul_Fes.pra = N_rant_mean_ul_2 %>% filter(species == 'Fes.pra')
cor.test(p_ul_Fes.pra$Nobs, p_ul_Fes.pra$Npred)
mae(p_ul_Fes.pra$Nobs, p_ul_Fes.pra$Npred)

## Get the new accuracy
p_rant_mean_sp_ul_2 = N_rant_mean_ul_2 %>%
  group_by(species) %>%
  summarise(r = cor(x = Nobs, y = Npred, method = 'pearson'),
            mae = mae(Nobs, Npred))
p_rant_mean_sp_ul_2 = cbind(p_rant_mean_sp_ul_2, dataset = 'Longul')

mean(p_rant_mean_sp_ul_2$r, na.rm = T)
nega_ul_2 = p_rant_mean_sp_ul_2 %>% filter(r < 0 | mae >= 10)

### Draw the plot for recent and longul
p_rant_mean_sp_ul_r = rbind(p_rant_mean_sp_ul_2,
                            p_rant_mean_sp_1)

r_ul_violin = ggplot(data = p_rant_mean_sp_ul_r, aes(y = r, x = dataset,
                                                     fill = dataset,
                                                     color = dataset)) +
  geom_violin(width = 1.0) +
  geom_boxplot(width = 0.4, color="black", alpha=1) +
  geom_hline(yintercept = mean(p_rant_mean_sp_ul_r$r,
                               na.rm = T),
             color = 'black', linetype = 2, size = 2) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, length.out = 11)) +
  scale_fill_brewer(palette="Accent")+
  scale_color_brewer(palette="Accent")+
  labs(x = '', y = 'Prediction accuracy (ρ)', 
       title = '', ) +
  theme(legend.position = 'none',
        axis.title.y = element_text(margin = margin(t = 0, r = 20, b = 0, l = 0)),
        plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size=80, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'))

r_ul_mae_violin = ggplot(data = p_rant_mean_sp_ul_r, aes(y = mae, x = dataset,
                                                         fill = dataset,
                                                         color = dataset)) +
  geom_violin(width = 1.0)+
  geom_boxplot(width=0.4, color="black", alpha=1) +
  geom_hline(yintercept = mean(p_rant_mean_sp_ul_r$mae,
                               na.rm = T),
             color = 'black', linetype = 2, size = 2)+
  scale_y_continuous(limits = c(0, 10), breaks = seq(0, 10, length.out = 11))+
  scale_fill_brewer(palette="Set3") +
  scale_color_brewer(palette="Set3") +
  labs(x = '', y = 'Mean absolute error', 
       title = '', )+
  theme(legend.position = 'none',
        axis.title.y = element_text(margin = margin(t = 0, r = 20, b = 0, l = 0)),
        plot.title = element_text(hjust = 0.5,
                                  vjust = 0.5, size=80, face='bold'),
        panel.background = element_rect(fill = 'white', color = 'black'),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),axis.line = element_line(colour = "black"),
        text = element_text(size = 80),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'))

### Merge plots
library('ggpubr')

pred_re_longul = ggarrange(r_ul_violin, r_ul_mae_violin,
                           nrow = 2, ncol = 1, labels = c('a)', 'b)'),
                           font.label = list(size = 40, face = "bold", color ="black"))

pred_re_longul_for_thesis = ggarrange(recent_violin, 
                                      longul_violin, 
                                      nrow = 2, ncol = 1, labels = c('A', 'B'),
                                      font.label = list(size = 40, face = "bold", color ="black"))

ggsave('D:/Work place for R/Appendix/S2/pred_re_longul_error.svg',
       plot = pred_re_longul, 
       width = 40, height = 80, dpi = 300, units = 'cm',
       limitsize = F)

ggsave('D:/Work place for R/Appendix/S2/pred_re_longul_for_thesis.svg',
       plot = pred_re_longul_for_thesis, 
       width = 80, height = 60, dpi = 300, units = 'cm',
       limitsize = F)
