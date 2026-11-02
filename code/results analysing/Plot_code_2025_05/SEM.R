#### Try SEM to demonstrate how soil envir. changes ####
#### affect r/ND/FD and then affect the species presence/absence #### 

#### Clear work place ####
rm(list = ls())

setwd("D:/R projects/Park Grass")

### import packages
source('D:/R projects/Park Grass/results analysing prior/plot_function.R')
source('D:/R projects/Park Grass/results analysing prior/Functions.R')

# Package management
# list of packages
requirements = c("lme4", "lmerTest", "ggeffects", "sjPlot", "MuMIn", 
                 "devEMF", "ggplot2", "cowplot", "ggpubr", 'piecewiseSEM',
                 "sjPlot", "stringr", "dplyr", "svglite", "export", 
                 'glmmTMB')
# Load the required packages, or if a package is not available, install from CRAN
lapply(requirements, function(x) {
  if(!require(x, character.only = T)){
    install.packages(x)
  }
})


load("results analysing prior/Plot_code_2025_01/all_pre_ab_merge_focal_ricker_logn1.rdata")
colnames(all_pre_ab_merge_focal)[which(colnames(all_pre_ab_merge_focal) == 'ph')] = 'pH'
colnames(all_pre_ab_merge_focal)[which(colnames(all_pre_ab_merge_focal) == 'nd')] = 'nd_focal'
colnames(all_pre_ab_merge_focal)[which(colnames(all_pre_ab_merge_focal) == 'lgfd')] = 'lgfd_focal'
colnames(all_pre_ab_merge_focal)[which(colnames(all_pre_ab_merge_focal) == 'ablgfd')] = 'ablgfd_focal'
colnames(all_pre_ab_merge_focal)

str(all_pre_ab_merge_focal)
all_pre_ab_merge_focal$real_data = as.numeric(all_pre_ab_merge_focal$real_data)
all_pre_ab_merge_focal$ra_e = as.numeric(all_pre_ab_merge_focal$ra_e)
all_pre_ab_merge_focal$ra_m = as.numeric(all_pre_ab_merge_focal$ra_m)

# set the absence relative abundance (ra) of plots as 0
all_pre_ab_merge_focal[is.na(all_pre_ab_merge_focal$ra_e),]$ra_e = 0
all_pre_ab_merge_focal[is.na(all_pre_ab_merge_focal$ra_m),]$ra_m = 0

hist(all_pre_ab_merge_focal$ra_e)
hist(all_pre_ab_merge_focal$ra_m)

colors_2d = c('#0072b2',"#CC79A7")
colors_3d = c('#0072b2', "#019E74", "#CC79A7")
#inter_all_merge = subset(inter_all_merge, transient %in% c(NA, 0))

all_pre_ab_merge_focal = all_pre_ab_merge_focal %>% filter(!is.na(dim) & 
                                                             dim != "unknown")
all_pre_ab_merge_focal$dim = as.numeric(all_pre_ab_merge_focal$dim)
all_pre_ab_merge_focal$fN_type = ordered(all_pre_ab_merge_focal$N_type, 
                            levels =c('Control', 'NO3', 'NH4'))
all_pre_ab_merge_focal$fN_type = as.numeric(all_pre_ab_merge_focal$fN_type)
all_pre_ab_merge_focal$P = as.numeric(all_pre_ab_merge_focal$P)
all_pre_ab_merge_focal$fN_amount = ordered(all_pre_ab_merge_focal$N_amount, 
                              levels =c('0', '48', '96', '148'))
all_pre_ab_merge_focal$N_amount = as.numeric(all_pre_ab_merge_focal$N_amount)
str(all_pre_ab_merge_focal)


 
###### model #######
model_survive_lgfd_01 = psem(glmmTMB(survive ~ r + nd_focal + lgfd_focal + dim +
                          + N_amount + P + pH + (1|species),
                        family = binomial(link = 'logit'),
                        all_pre_ab_merge_focal,
                        control=glmmTMBControl(optimizer=optim,
                                               optArgs=list(method="BFGS"))),
                  
                  glmmTMB(r ~ dim + N_amount + P + pH + (1|species),
                          family=gaussian,
                       all_pre_ab_merge_focal),
                  
                  glmmTMB(lgfd_focal ~ dim + N_amount + P + pH + (1|species),
                          family=gaussian,
                       all_pre_ab_merge_focal),
                  
                  glmmTMB(nd_focal ~ dim + N_amount + P 
                          #+ pH
                            + (1|species),
                          family=gaussian,
                       all_pre_ab_merge_focal),
                  
                  nd_focal %~~% r,
                  lgfd_focal %~~% r,
                  lgfd_focal %~~% nd_focal)
summary(model_survive_lgfd_01) ### the effects of N and pH on survival
### always overwhelm r, nd and fd

model_survive_lgfd_02 = psem(glmmTMB(survive ~ r 
                             #+ nd_focal 
                             + lgfd_focal
                             #+ dim 
                             #+ N_amount + P + pH 
                             + (1|species),
                             family = binomial(link = 'logit'),
                             all_pre_ab_merge_focal,
                             control=glmmTMBControl(optimizer=optim,
                                                    optArgs=list(method="BFGS"))),
                     
                     glmmTMB(r ~ #dim +
                               N_amount 
                             + P 
                             + pH + (1|species),
                             family=gaussian,
                             all_pre_ab_merge_focal),
                     
                     glmmTMB(lgfd_focal ~ #dim + 
                               N_amount 
                             + P 
                             + pH
                             + (1|species),
                             family=gaussian,
                             all_pre_ab_merge_focal),
                     
                     #glmmTMB(nd_focal ~ #dim +
                     #     N_amount + P 
                     #+ pH
                     #    + (1|species),
                     #   family=gaussian,
                     #   all_pre_ab_merge_focal),
                     
                     #nd_focal %~~% r,
                     lgfd_focal %~~% r
                     #lgfd_focal %~~% nd_focal
)
summary(model_survive_lgfd_02) ### the effects of N and pH on survival
### always overwhelm r, nd and fd

model_survive_lgfd_final = psem(glmmTMB(survive ~ r 
                             #+ nd_focal 
                             + lgfd_focal
                             #+ dim 
                             + N_amount
                             #+ P
                             + pH + (1|species),
                             family = binomial(link = 'logit'),
                             all_pre_ab_merge_focal,
                             control=glmmTMBControl(optimizer=optim,
                                                    optArgs=list(method="BFGS"))),
                     
                     glmmTMB(r ~ #dim +
                               N_amount 
                             #+ P 
                             + pH + (1|species),
                             family=gaussian,
                             all_pre_ab_merge_focal),
                     
                     glmmTMB(lgfd_focal ~ #dim + 
                               N_amount 
                             + P + pH
                             + (1|species),
                             family=gaussian,
                             all_pre_ab_merge_focal),
                     
                     #glmmTMB(nd_focal ~ #dim +
                          #     N_amount + P 
                             #+ pH
                         #    + (1|species),
                          #   family=gaussian,
                          #   all_pre_ab_merge_focal),
                     
                     #nd_focal %~~% r,
                     lgfd_focal %~~% r
                     #lgfd_focal %~~% nd_focal
                     )
summary(model_survive_lgfd_final) ### the effects of N and pH on survival
plot(model_survive_lgfd_final, show = "std", node_attrs = list(
  shape = "rectangle", color = "black",
  fillcolor = "orange"))
### always overwhelm r, nd and fd

model_survive_ablgfd_01 = psem(glmmTMB(survive ~ r + nd_focal + ablgfd_focal 
                               + dim + N_amount + P + pH
                               + (1|species),
                             family = binomial(link = 'logit'),
                             all_pre_ab_merge_focal,
                             control=glmmTMBControl(optimizer=optim,
                                                    optArgs=list(method="BFGS"))),
                     
                     glmmTMB(r ~ dim + N_amount + P + pH + (1|species),
                             family=gaussian,
                             all_pre_ab_merge_focal),
                     
                     glmmTMB(ablgfd_focal ~ dim + N_amount + P + pH + (1|species),
                             family=gaussian,
                             all_pre_ab_merge_focal),
                     
                     glmmTMB(nd_focal ~ dim + N_amount + P 
                             #+ pH
                             + (1|species),
                             family=gaussian,
                             all_pre_ab_merge_focal),
                     
                     nd_focal %~~% r,
                     ablgfd_focal %~~% r,
                     ablgfd_focal %~~% nd_focal)
summary(model_survive_ablgfd_01) ### the effects of N and pH on survival
### always overwhelm r, nd and fd

model_survive_ablgfd_02 = psem(glmmTMB(survive ~ r 
                          #+ nd_focal
                          + ablgfd_focal 
                          #+ dim 
                          + N_amount
                          #+ P
                          + pH 
                          + (1|plot)
                          + (1|species)
                          ,
                          family = binomial(link = 'logit'),
                          all_pre_ab_merge_focal,
                          control=glmmTMBControl(optimizer=optim,
                                                 optArgs=list(method="BFGS"))),
                  
                  glmmTMB(r ~ #dim + 
                          N_amount
                          #+ P
                          + pH 
                          #+ (1|plot)
                          + (1|species),
                          family=gaussian,
                          all_pre_ab_merge_focal),
                  
                  glmmTMB(ablgfd_focal ~ #dim + 
                          N_amount
                          #+ P
                          + pH
                          + (1|plot)
                          +   (1|species)
                          ,
                          family=gaussian,
                          all_pre_ab_merge_focal),
                  
                  glmmTMB(nd_focal ~
                           # dim+ 
                          N_amount
                          + P 
                          #+ pH
                          + (1|plot)
                          +  (1|species)
                          ,
                          family=gaussian,
                          all_pre_ab_merge_focal),
                  
                  nd_focal %~~% r,
                  ablgfd_focal %~~% r,
                  ablgfd_focal %~~% nd_focal)

summary(model_01_2) ### cannot pass the statistical robust test and the effects of N and pH on survival
### always overwhelm r, nd and fd


####### RA #########
model_ra_m_lgfd_01 = psem(glmmTMB(ra_m ~ r + nd_focal + lgfd_focal + dim +
                                       + N_amount + P + pH + (1|species),
                                     family = gaussian,
                                     all_pre_ab_merge_focal),
                             
                             glmmTMB(r ~ dim + N_amount + P + pH + (1|species),
                                     family=gaussian,
                                     all_pre_ab_merge_focal),
                             
                             glmmTMB(lgfd_focal ~ dim + N_amount + P + pH + (1|species),
                                     family=gaussian,
                                     all_pre_ab_merge_focal),
                             
                             glmmTMB(nd_focal ~ dim + N_amount + P 
                                     #+ pH
                                     + (1|species),
                                     family=gaussian,
                                     all_pre_ab_merge_focal),
                             
                             nd_focal %~~% r,
                             lgfd_focal %~~% r,
                             lgfd_focal %~~% nd_focal)
summary(model_ra_m_lgfd_01) ### the effects of N and pH on survival
plot(model_ra_m_lgfd_01)

model_ra_m_lgfd_final = psem(glmmTMB(ra_m ~ r + nd_focal + lgfd_focal 
                                    + N_amount + P + pH + (1|species),
                                  family = gaussian,
                                  all_pre_ab_merge_focal),
                          
                          glmmTMB(r ~ N_amount + P + pH + (1|species),
                                  family=gaussian,
                                  all_pre_ab_merge_focal),
                          
                          glmmTMB(lgfd_focal ~ N_amount + P + pH + (1|species),
                                  family=gaussian,
                                  all_pre_ab_merge_focal),
                          
                          glmmTMB(nd_focal ~ N_amount + P 
                                  #+ pH
                                  + (1|species),
                                  family=gaussian,
                                  all_pre_ab_merge_focal),
                          
                          nd_focal %~~% r,
                          lgfd_focal %~~% r,
                          lgfd_focal %~~% nd_focal)
summary(model_ra_m_lgfd_final) ### the effects of N and pH on survival
plot(model_ra_m_lgfd_final)

plot(model_ra_m_lgfd_final, show = "std", node_attrs = list(
  shape = "rectangle", color = "black",
  fillcolor = "orange"))

