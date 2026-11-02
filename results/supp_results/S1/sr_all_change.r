### import the just clear data
inter_all_merge_justclear = read.csv('D:/Work place for R/results analysing lme/merge_sp_results_analyzing/inter_all_merge_justclear.csv',
                                     header = T)


sort(unique(inter_all_merge_justclear$plot))
inter_all_merge_justclear[inter_all_merge_justclear$tplot == '9_1',]$treat = '(N2)PKNaMg'
inter_all_merge_justclear[inter_all_merge_justclear$tplot == '14_1',]$treat = '(N*2)PKNaMg'
inter_all_merge_justclear[inter_all_merge_justclear$dim == 0,]$treat = 'CK'

unique(inter_all_merge_justclear$treat)
sr_all_com = data.frame()
for(i in 1:length(unique(inter_all_merge_justclear$treat))){
  trans_t = inter_all_merge_justclear %>% filter(treat == unique(inter_all_merge_justclear$treat)[i])
  for (j in 1:length(unique(trans_t$pH))) {
    trans_tp = trans_t %>% filter(pH == unique(trans_t$pH)[j])
    sr_grass = length((unique(trans_tp[trans_tp$fg_i == 'Grass',]$sp_bio_i)))
    sr_forb = length((unique(trans_tp[trans_tp$fg_i == 'Forb',]$sp_bio_i)))
    sr_legume = length((unique(trans_tp[trans_tp$fg_i == 'Legume',]$sp_bio_i)))
    sr_1 = data.frame(treat = rep(unique(trans_tp$treat),3),
                      pH = rep(unique(trans_t$pH)[j],3),
                      sr = c(sr_grass, sr_legume, sr_forb),
                      fg = c('Grass', 'Legume', 'Forb'))
    sr_all_com = rbind(sr_1, sr_all_com)
  }
}
library('ggplot2')

level_order = c('CK', 'N1', 'N*1',
                 'P', 'N2P', 'PNaMg',
                 'PKNaMg', 'N2PNaMg',
                 'N2KNaMg', 'N1PKNaMg', 'N*1PKNaMg',
                 'N2PKNaMg', 
                 '(N2)PKNaMg', 'N*2PKNaMg',
                 '(N*2)PKNaMg', 'N3PKNaMg', 
                 'N3PKNaMgSi') 

sr_all_change = ggplot(aes(x = factor(treat,level = level_order),
                           y = sr, fill = fg), data = sr_all_com)+
  geom_boxplot()+labs(x = 'Treatment', y = 'Species richness')+
  ylim(0,12.55)+
  scale_fill_discrete(breaks=c('Grass','Forb','Legume'))+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'grey'),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'),
        legend.title = element_blank(),
        axis.text.x = element_text(angle = 60, hjust = 1))  

ggsave('D:/Work place for R/Appendix/S1/sr_all_change_newer.svg',
       plot = sr_all_change, 
       width = 80, height = 60, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('D:/Work place for R/Appendix/S1/sr_all_change_for_ppt_newer.svg',
       plot = sr_all_change, 
       width = 95, height = 45, dpi = 600, units = 'cm',
       limitsize = F)
