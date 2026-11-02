## clear work space
rm(list = ls())

### import packages
library("stringr") 
library("lavaan")
library("lavaanPlot")
library('piecewiseSEM')
library("DiagrammeR")
library("dplyr")
library("semPlot")

## import data
load("results analysing prior/SEM/sp_all_logres_pre.rdata")
load("results analysing prior/SEM/sp_all_01.rdata")

#inter_all_merge = subset(inter_all_merge, transient %in% c(NA, 0))
sp_all_01$fN_type = ordered(sp_all_01$N_type, 
                           levels =c('Control', 'NO3', 'NH4'))
sp_all_01$fN_type = as.numeric(sp_all_01$fN_type)
sp_all_01$fP = as.numeric(sp_all_01$P)
sp_all_01$fN_amount = ordered(sp_all_01$N_amount, 
                             levels =c('0', '48', '96', '148'))
sp_all_01$fN_amount = as.numeric(sp_all_01$fN_amount)
str(sp_all_01)

###### model #######
model_01_1 = psem(glmer(survivor ~ r + nd + fd + dim +
                          N_type+fN_amount+fP+ph + (1|species),
                        family = binomial(link = 'logit'),
                        sp_all_01,
                        control=glmerControl(optimizer="bobyqa",
                                             optCtrl=list(maxfun=2e5))),
                  lmer(r ~ dim + N_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  lmer(fd ~ dim + N_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  lmer(nd ~ dim + N_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  nd %~~% r,
                  fd %~~% r,
                  fd %~~% nd)

summary(model_01_1) ### cannot pass the statistical robust test and the effects of N and pH on survival
### always overwhelm r, nd and fd
fisherC(model_01_1)
AIC(model_01_1)
plot(model_01_1, show = "unstd")

model_01_2 = psem(glmer(survivor ~ r + nd + fd + (1|species),
                        family = binomial(link = 'logit'),
                        sp_all_01,
                        control=glmerControl(optimizer="bobyqa",
                                             optCtrl=list(maxfun=2e5))),
                  lmer(r ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  lmer(fd ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  lmer(nd ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_01),
                  r %~~% nd,
                  nd %~~% fd,
                  r %~~% fd,
                  survivor %~~% dim,
                  survivor %~~% fN_type,
                  survivor %~~% fN_amount,
                  survivor %~~% fP,
                  survivor %~~% ph)

summary(model_01_2, .progressBar = F) ### cannot pass the statistical robust test and the effects of N and pH on survival
## always overwhelm r, nd and fd
fisherC(model_01_2)
AIC(model_01_2)

####### RA #########
sp_all_logres_pre$fN_type = factor(sp_all_logres_pre$N_type, 
                            levels =c('Control', 'NO3', 'NH4'))
sp_all_logres_pre$fN_type = as.numeric(sp_all_logres_pre$fN_type)
sp_all_logres_pre$fP = as.numeric(sp_all_logres_pre$P)
sp_all_logres_pre$fN_amount = ordered(sp_all_logres_pre$N_amount, 
                              levels =c('0', '48', '96', '148'))
sp_all_logres_pre$fN_amount = as.numeric(sp_all_logres_pre$fN_amount)
str(sp_all_logres_pre)

model_ra_1 = psem(lmer(ra ~ r + nd + fd + dim +
                         fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_logres_pre),
                  lmer(r ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_logres_pre),
                  lmer(fd ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_logres_pre),
                  lmer(nd ~ dim + fN_type + fN_amount + fP + ph + (1|species),
                       sp_all_logres_pre),
                  nd %~~% r,
                  fd %~~% r,
                  fd %~~% nd
)
summary(model_ra_1, .progressBar = F) ### cannot pass the statistical robust test
### and the effects of N and pH on survival
fisherC(model_ra_1)
AIC(model_ra_1)
dSep(model_ra_1, conserve = T)

model_ra_2 = psem(lmer(ra ~ r + nd + fd + (1|species),
                       sp_all_logres_pre),
                  lmer(r ~ dim + fN_type + fP + ph + (1|species),
                       sp_all_logres_pre),
                  lmer(fd ~ dim + fN_type + fP + ph + (1|species),
                       sp_all_logres_pre),
                  lmer(nd ~ dim + fN_type + fP + ph + (1|species),
                       sp_all_logres_pre),
                  nd %~~% r,
                  fd %~~% r,
                  fd %~~% nd)

summary(model_ra_2, .progressBar = F) ### cannot pass the statistical robust
# test and the effects of N and pH on survival
fisherC(model_ra_2)
AIC(model_ra_2)
dSep(model_ra_2, conserve = T)
## always overwhelm r, nd and fd


plot(model_ra_2, show = "unstd", node_attrs = list(
  shape = "rectangle", color = "black",
  fillcolor = "orange"))
