##==== Function ====##
theme_custom <- function(){
  myTheme <- theme(panel.background = element_rect(fill = 'white',color = 'black',size = 3),
                   panel.grid = element_blank(),
                   legend.position = 'none',
                   plot.margin = margin(10,10,10,10),
                   plot.background = element_blank(),
                   text = element_text(size = 80),
                   axis.ticks = element_line(size = 2),
                   axis.ticks.length.y = unit(-1.5,'cm'),
                   axis.ticks.length.x = unit(-1.5,'cm'),
                   axis.title.y = element_text(margin = margin(0,3,0,0),color = '#000000', face="bold"),
                   axis.title.x = element_text(margin = margin(5,0,0,0),color = '#000000', face="bold"),
                   axis.text.y = element_text(margin = margin(0,3,0,0),color = '#000000'),
                   axis.text.x = element_text(margin = margin(5,0,0,0),color = '#000000'))
  return(myTheme)
}

theme_custom_legend <- function(){
  myTheme <- theme(panel.background = element_rect(fill = 'white',color = 'black',size = 0.5),
                   panel.grid = element_blank(),
                   legend.key = element_rect(fill = "white"),
                   plot.margin = margin(10,10,10,10),
                   plot.background = element_blank(),
                   text = element_text(size = 80),
                   axis.ticks = element_line(size = 0.3),
                   axis.ticks.length.y = unit(-1,'cm'),
                   axis.ticks.length.x = unit(-1,'cm'),
                   axis.title.y = element_text(margin = margin(0,3,0,0),color = '#000000',face = 'bold'),
                   axis.title.x = element_text(margin = margin(5,0,0,0),color = '#000000',face = 'bold'),
                   axis.text.y = element_text(margin = margin(0,3,0,0),color = '#000000'),
                   axis.text.x = element_text(margin = margin(5,0,0,0),color = '#000000'))
  return(myTheme)
}

theme_longlabel <- function(){
  myTheme <- theme(plot.title = element_text(hjust = 0.5,
                                             vjust = 0.5, size = 80, face='bold'), 
                   panel.background = element_rect(fill = 'white',color = 'black',size = 3),
                   panel.grid = element_blank(),
                   legend.position = 'none',
                   plot.margin = margin(10,10,10,10),
                   plot.background = element_blank(),
                   text = element_text(size = 80),
                   axis.ticks = element_line(size = 2),
                   axis.ticks.length.y = unit(-1.5,'cm'),
                   axis.ticks.length.x = unit(-1.5,'cm'),
                   #legend.title = element_blank(),
                   axis.text.x = element_text(angle = 60,color = '#000000', hjust = 1),
                   axis.text.y = element_text(angle = 0,color = '#000000', vjust = 0.5),
                   axis.title.x = element_text(margin=margin(t=20),color = '#000000',face = 'bold'),
                   axis.title.y = element_text(margin=margin(t=20),color = '#000000',face = 'bold'))
  return(myTheme)
}



CMYKtoRGB <- function(C,M,Y,K){
  Rc <- (1-C)*(1-K)
  Gc <- (1-M)*(1-K)
  Bc <- (1-Y)*(1-K)
  R <- as.character(as.hexmode((ceiling(Rc*255))))
  G <- as.character(as.hexmode((ceiling(Gc*255))))
  B <- as.character(as.hexmode((ceiling(Bc*255))))
  if(nchar(R) == 1){
    R <- paste0('0',R)
  }
  if(nchar(G) == 1){
    G <- paste0('0',G)
  }
  if(nchar(B) == 1){
    B <- paste0('0',B)
  }
  RGBColor <- paste0('#',R,G,B)
  return(RGBColor)
}



##==== Function ====##



## Functions for plot 
theme_for_coe_plot = function(x){
  ggplot2::theme_test() + 
    theme(text = element_text(family = 'Arial', face = "plain", 
                              colour = "black", size = 18, lineheight = 0.9, 
                              hjust = 0.5, vjust = 0.5, angle = 0, margin = margin(), 
                              debug = FALSE),
          legend.position = c(0.18, 0.15),
          legend.background = element_blank(),
          rect = element_rect(fill = "white", 
                              colour = "black", linewidth = 2.5, linetype = 1),
          legend.key = element_blank(),
          axis.ticks = element_line(colour = "black", linewidth = 1.5),
          axis.text = element_text(size = rel(0.8), 
                                   colour = "black"),
          axis.title = element_text(size = 15, 
                                    colour = "black"),
          axis.title.x = element_text(margin = margin(t = 0.3, r = 0,
                                                      b = 0, l = 0,
                                                      unit = "cm")),
          axis.title.y = element_text(margin = margin(t = 0, r = 0.3,
                                                      b = 0, l = 0,
                                                      unit = "cm")),
          plot.margin = margin(t = 0.2, r = 0.2, b = 0.5, l = 0.2, 
                               unit = "cm"))
}

theme_regular = function(x){
  ggplot2::theme_test() + 
    theme(text = element_text(family = 'Arial', face = "plain", 
                              colour = "black", size = 14.4, lineheight = 0.9, 
                              hjust = 0.5, vjust = 0.5, angle = 0, margin = margin(), 
                              debug = FALSE),
          legend.position = 'none',
          legend.background = element_blank(),
          rect = element_rect(fill = "white", 
                              colour = "black", linewidth = 2.5, linetype = 1),
          legend.key = element_blank(),
          axis.ticks = element_line(colour = "black", linewidth = 1.5),
          axis.text = element_text(size = rel(1), 
                                   colour = "black"),
          axis.title = element_text(size = 15, 
                                    colour = "black"),
          axis.title.x = element_text(margin = margin(t = 0.3, r = 0,
                                                      b = 0, l = 0,
                                                      unit = "cm")),
          axis.title.y = element_text(margin = margin(t = 0, r = 0.3,
                                                      b = 0, l = 0,
                                                      unit = "cm")),
          plot.margin = margin(t = 0.2, r = 0.2, b = 0.5, l = 0.2, 
                               unit = "cm"))
}


theme_regular_2 = function(x){
  ggplot2::theme_test() + 
    theme(text = element_text(family = 'Arial', face = "plain", 
                              colour = "black", size = 14, lineheight = 0.9, 
                              hjust = 0.5, vjust = 0.5, angle = 0, margin = margin(), 
                              debug = FALSE),
          legend.position = 'None',
          legend.background = element_blank(),
          panel.border = element_rect(color = "#93785B",
                                      fill = NA,
                                      linewidth = 1),
          rect = element_rect(fill = "white", 
                              colour = "black", linewidth = 2.5, linetype = 1),
          legend.key = element_blank(),
          axis.ticks = element_line(colour = "#93785B", linewidth = 0.6),
          axis.text = element_text(#size = rel(1), 
            colour = "black"),
          axis.title = element_text(#size = 15, 
            colour = "black"),
          axis.title.x = element_text(margin = margin(t = 0.3, r = 0,
                                                      b = 0, l = 0,
                                                      unit = "cm")),
          axis.title.y = element_text(margin = margin(t = 0, r = 0.3,
                                                      b = 0, l = 0,
                                                      unit = "cm")),
          plot.margin = margin(t = 0.2, r = 0.2, b = 0.5, l = 0.2, 
                               unit = "cm"))
}

theme_for_longlabel = function(x){
  ggplot2::theme_test() + 
    theme(text = element_text(family = 'Arial', face = "plain", 
                              colour = "black", size = 14.4, lineheight = 0.9, 
                              hjust = 0.5, vjust = 0.5, angle = 0, margin = margin(), 
                              debug = FALSE),
          legend.position = 'none',
          legend.background = element_blank(),
          rect = element_rect(fill = "white", 
                              colour = "black", linewidth = 2.5, linetype = 1),
          legend.key = element_blank(),
          axis.ticks = element_line(colour = "black", linewidth = 1.5),
          axis.text.x = element_text(angle = 60, colour = 'black', size = rel(1),  hjust = 1),
          axis.text.y = element_text(angle = 0,color = 'black', size = rel(1)),
          axis.title = element_text(size = 15, 
                                    colour = "black"),
          axis.title.x = element_text(margin = margin(t = 0.3, r = 0,
                                                      b = 0, l = 0,
                                                      unit = "cm")),
          axis.title.y = element_text(margin = margin(t = 0, r = 0.3,
                                                      b = 0, l = 0,
                                                      unit = "cm")),
          plot.margin = margin(t = 0.2, r = 0.2, b = 0.5, l = 0.2, 
                               unit = "cm"))
}

theme_for_sem = function(x){
  theme(legend.position = 'None',
        legend.background = element_blank(),
        rect = element_rect(fill = "white", 
                            colour = "black", linewidth = 2.5, linetype = 1),
        legend.key = element_blank(),
        axis.ticks = element_line(colour = "black", linewidth = 0.8),
        axis.text = element_text(size = rel(0.7), 
                                 colour = "black"),
        axis.title=element_blank(),
        strip.text=element_text(face="bold"),
        plot.margin=unit(c(0.4,0.4,0.2,-0.2),units="lines"))
}

CMYKtoRGB = function(C,M,Y,K){
  Rc <- (1-C)*(1-K)
  Gc <- (1-M)*(1-K)
  Bc <- (1-Y)*(1-K)
  R <- as.character(as.hexmode((ceiling(Rc*255))))
  G <- as.character(as.hexmode((ceiling(Gc*255))))
  B <- as.character(as.hexmode((ceiling(Bc*255))))
  if(nchar(R) == 1){
    R <- paste0('0',R)
  }
  if(nchar(G) == 1){
    G <- paste0('0',G)
  }
  if(nchar(B) == 1){
    B <- paste0('0',B)
  }
  RGBColor <- paste0('#',R,G,B)
  return(RGBColor)
}

##==== Function ====##
