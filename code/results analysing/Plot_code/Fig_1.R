library('ggplot2')

spss.f = function(x) log10(1-x)
x = seq(-1, 1, 0.001)
spss.ff = function(x) -log10(1-x)

theme_custom_1 = function() {
  mytheme = theme(plot.title=element_text(hjust=0.5,
                                          vjust=0.5, size=80, face='bold'), 
                  panel.background=element_rect(fill='white', color='black'),
                  legend.key=element_rect(fill="white"),
                  legend.spacing.y = unit(2, "cm"),
                  panel.border=element_blank(),panel.grid.major=element_blank(),
                  panel.grid.minor=element_blank(),axis.line=element_line(colour="black"),
                  text=element_text(size=80),
                  axis.ticks.y=element_line(linetype=1,color="black",size=0.5),
                  axis.ticks.x=element_line(linetype=1,color="black",size=0.5),
                  axis.ticks.length.y=unit(0.3,'cm'),
                  axis.ticks.length.x=unit(0.3,'cm'),
                  #legend.title=element_blank(),
                  axis.text.x=element_text(angle=0, hjust=0.5, vjust=0),
                  axis.text.y=element_text(angle=0, vjust=0.5),
                  axis.title.x=element_text(margin=margin(t=30)),
                  axis.title.y=element_text(margin=margin(r=30)),
                  )
  return(mytheme)
}
#### Concept map
nd_sd = 0.065
data_fake = data.frame(nd = c(0.7, 0.2, 0.7, 0.2),
                       lgfd = c(0.15, 0.15, 1, 1),
                       treat = c('Control',
                                 'Niche dimension reduction',
                                 'Competitive asymmetry or Soil acidification',
                                 'Niche dimension reduction+Competitive asymmetry+Soil acidification'
                                 ),
                       nd_low = c(0.7-nd_sd, 0.2-nd_sd, 0.7-nd_sd, 0.2-nd_sd),
                       nd_high = c(0.7+nd_sd, 0.2+nd_sd, 0.7+nd_sd, 0.2+nd_sd),
                       fd_low = c(0, 0, 0.85, 0.85),
                       fd_high = c(0.3, 0.3, 1.15, 1.15))

Concept_map = ggplot(NULL) +
  geom_pointrange(data = data_fake,
                  mapping = aes(x = nd,y = lgfd, ymin = fd_low,
                                ymax = fd_high,
                                color = treat),
                  fatten = 20,linewidth = 4)+
  geom_pointrange(data = data_fake,
                  mapping = aes(y = lgfd,x = nd, xmin = nd_low,
                                xmax = nd_high,
                                color = treat),
                  fatten = 20,linewidth = 4)+
  scale_color_brewer(breaks = c('Control',
                                'Niche dimension reduction',
                                'Competitive asymmetry or Soil acidification',
                                'Niche dimension reduction+Competitive asymmetry+Soil acidification')
    ,labels=c('Control',
              "Niche dimension reduction",
              str_wrap("Competitive asymmetry or Soil acidification",
                           width = 25),
              str_wrap("Niche dimension reduction + 
                       Competitive asymmetry + 
                       Soil acidification",
                         width = 36.5)),
                     palette="Set2")+
  scale_x_continuous(limits=c(0, 1)) +
  scale_y_continuous(limits=c(-1.2, 1.2)) +
  geom_hline(yintercept=0, linetype="dashed", size=0.5) +
  geom_vline(xintercept=0, linetype="dashed", size=0.5) +
  #ggtitle('Grass-Legume')+
  xlab("Niche difference") +
  ylab(expression(paste(log[10],
                        "(Fitness difference)",
                        sep=' ')))+
  stat_function(fun=spss.f, colour="black")+
  stat_function(fun=spss.ff, colour="black")+
  annotate(geom="text", x=0.9, y=0.5, label=str_wrap("Coexistence",
                                                       width = 20), size=20) +
  annotate(geom="text", x=0.9, y=-0.5, label=str_wrap("Coexistence",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.12, y=-0.5, label=str_wrap("Competitive exclusion",
                                                        width = 20), size=20) +
  annotate(geom="text", x=0.12, y=0.5, label=str_wrap("Competitive exclusion",
                                                       width = 20), size=20) +
  #annotate(geom="text", x=-0.7, y=0.1, label="Priority effect", size=20) +
  theme_custom_1() + 
  guides(color = guide_legend(byrow = TRUE))

ggsave('results analysing prior/Main_plot_20230421/Concept_map.svg',
       plot = Concept_map, 
       width = 120, height = 88, dpi = 600, units = 'cm',
       limitsize = F)


