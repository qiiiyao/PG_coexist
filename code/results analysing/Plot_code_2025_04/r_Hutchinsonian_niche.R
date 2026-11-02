#### Clear work place ####
rm(list = ls())

setwd("D:/R projects/Park Grass")

source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

# Package management
# list of packages
requirements = c("lme4", "lmerTest", "ggeffects", "sjPlot", "MuMIn", 
                 "devEMF", "ggplot2", "cowplot", "ggpubr",
                 "sjPlot", "stringr", "dplyr", "svglite", "export")
# Load the required packages, or if a package is not available, install from CRAN
lapply(requirements, function(x) {
  if(!require(x, character.only = T)){
    install.packages(x)
  }
})


load("results analysing prior/Plot_code_2025_04/all_pre_ab_merge_focal_ricker_logn1.rdata")

colors_2d = c('#0072b2',"#CC79A7")
colors_3d = c('#0072b2', "#019E74", "#CC79A7")


#### load data derived from best model: ricker_log
setwd("D:/R projects/Park Grass")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_justclear_rant.rdata")
load("model_comparison/species_level/code/merge_inter_intra/inter_all_merge_sp_clear_rant.rdata")

all_pre_ab_merge_focal$N_amount = 
  as.numeric(all_pre_ab_merge_focal$N_amount)

### r ~ pH 
all_pre_ab_merge_focal_sp_l = split(all_pre_ab_merge_focal,
                                    all_pre_ab_merge_focal$species)
plot(all_pre_ab_merge_focal_sp_l[[1]]$pH,
     all_pre_ab_merge_focal_sp_l[[1]]$r)
sps = sort(unique(all_pre_ab_merge_focal$species))

plot_l_r_ph_sp = list()
for (i in seq(1, 34, 4)) {
  #i = 1
(plot_l_r_ph_sp[[i]] = ggplot(NULL) +
    geom_point(aes(x = pH, y = r, color = real_data),
               data = (all_pre_ab_merge_focal %>% 
                         filter(species %in% sps[i:(i+3)])))+
   geom_smooth(method = "gam",
               aes(x = pH, y = r),
               formula = y ~ s(x, bs = "cs"), color = colors_2d[1],
               data = (all_pre_ab_merge_focal %>% 
                         filter(species %in% sps[i:(i+3)]))) +
    facet_wrap(~species,
               nrow = 2, ncol = 2)+
   # coord_cartesian(xlim=c(-0.06, 0.11),ylim=c(-0.3, 0.42))+ # just control the lab, not the data
    labs(x = 'pH', 
         y = 'r') +
   scale_color_manual(values = colors_2d) + 
    guides(colour=guide_legend(override.aes = list(linewidth = 0.3),
                               family = 'Arial'),
           shape=guide_legend(family = 'Arial')) +
    theme(legend.position = 'bottom'))
}
plot_l_r_ph_sp = plot_l_r_ph_sp[!sapply(plot_l_r_ph_sp, is.null)]

plot_l_r_ph_sp[[1]]  
plot_l_r_ph_sp[[2]] 
plot_l_r_ph_sp[[3]] 
plot_l_r_ph_sp[[4]] 
plot_l_r_ph_sp[[5]] 
plot_l_r_ph_sp[[6]] 
plot_l_r_ph_sp[[7]] 
plot_l_r_ph_sp[[8]] 
plot_l_r_ph_sp[[9]] 


for (i in 1:9) {
  ggsave(filename = paste0('results analysing prior/Main_plot_202504/plot_l_r_ph_sp_', i, '.svg'),
         plot = plot_l_r_ph_sp[[i]],
      width = 16*0.6, height = 16*0.6,
      # ensure text looks correct on the viewing system
  )

}





plot_l_r_N_amount_sp = list()
for (i in seq(1, 34, 4)) {
  #i = 1
  (plot_l_r_N_amount_sp[[i]] = ggplot(NULL) +
     geom_jitter(aes(x = N_amount, y = r),
                data = (all_pre_ab_merge_focal %>% 
                          filter(species %in% sps[i:(i+3)])),
                width = 4)+
     geom_smooth(method = "gam",
                 aes(x = N_amount, y = r),
                 formula = y ~ s(x, k = 4,
                                 bs = "cs"), color = colors_2d[1],
                 data = (all_pre_ab_merge_focal %>% 
                           filter(species %in% sps[i:(i+3)]))) +
     facet_wrap(~species,
                nrow = 2, ncol = 2)+
     # coord_cartesian(xlim=c(-0.06, 0.11),ylim=c(-0.3, 0.42))+ # just control the lab, not the data
     labs(x = 'N_amount', 
          y = 'r') +
     guides(colour=guide_legend(title=NULL,
                                override.aes = list(linewidth = 0.3),
                                family = 'Arial'),
            shape=guide_legend(title=NULL,
                               family = 'Arial')) +
     theme(legend.position = c(0.19, 0.6)))
}
plot_l_r_N_amount_sp = plot_l_r_N_amount_sp[!sapply(plot_l_r_N_amount_sp, is.null)]

plot_l_r_N_amount_sp[[1]]  
plot_l_r_N_amount_sp[[2]] 
plot_l_r_N_amount_sp[[3]] 
plot_l_r_N_amount_sp[[4]] 
plot_l_r_N_amount_sp[[5]] 
plot_l_r_N_amount_sp[[6]] 
plot_l_r_N_amount_sp[[7]] 
plot_l_r_N_amount_sp[[8]] 
plot_l_r_N_amount_sp[[9]] 

r_ph_sps = lapply(all_pre_ab_merge_focal_sp_l,
                  function(x){})
