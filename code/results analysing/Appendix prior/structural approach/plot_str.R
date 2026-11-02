library('ggplot2')

struapproa_all = read.csv('struapproa_all_end_newer.csv',
                          header = T)
struapproa_all[struapproa_all$tplot == '9_1',]$treat = '(N2)PKNaMg'
struapproa_all[struapproa_all$tplot == '14_1',]$treat = '(N*2)PKNaMg'
struapproa_all[struapproa_all$dim == 0,]$treat = 'CK'



level_order = c('CK', 'N1', 'N*1',
                 'P', 'N2P', 'PNaMg',
                 'PKNaMg', 'N2PNaMg',
                 'N2KNaMg', 'N1PKNaMg', 'N*1PKNaMg',
                 'N2PKNaMg', 
                 '(N2)PKNaMg', 'N*2PKNaMg',
                 '(N*2)PKNaMg', 'N3PKNaMg', 
                 'N3PKNaMgSi') 

snd_change = ggplot(aes(x = factor(treat,level = level_order),
                           y = snd, fill = treat), data = struapproa_all)+
  geom_boxplot()+labs(x = 'Treatment', y = 'SND')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        #legend.key = element_rect(fill = "grey"),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'),
        legend.position = 'none',
        axis.text.x = element_text(angle = 60, hjust = 1))  

sfd_change = ggplot(aes(x = factor(treat,level = level_order),
                        y = sfd, fill = treat), data = struapproa_all)+
  geom_boxplot()+labs(x = 'Treatment', y = 'SFD')+
  theme(plot.title = element_text(hjust = 0.5,
                                  vjust=0.5, size=40, face='bold'), 
        panel.background = element_rect(fill = 'white', color = 'black'),
        panel.border = element_blank(),panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(colour = "black"),
        text = element_text(size = 60),
        axis.ticks.y = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.x = element_line(linetype=1,color="black",size=1.2),
        axis.ticks.length.y = unit(-0.3,'cm'),
        axis.ticks.length.x = unit(-0.3,'cm'),
        legend.position = 'none',
        axis.text.x = element_text(angle = 60, hjust = 1)) 

ggsave('D:/Work place for R/Appendix/S4/snd_change_newer.svg',
       plot = snd_change, 
       width = 80, height = 60, dpi = 600, units = 'cm',
       limitsize = F)

ggsave('D:/Work place for R/Appendix/S4/sfd_change_newer.svg',
       plot = sfd_change, 
       width = 80, height = 60, dpi = 600, units = 'cm',
       limitsize = F)
