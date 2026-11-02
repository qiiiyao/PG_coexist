#0. data loading ----
rm(list = ls())
library(reshape2)
library(nlme)
library(brms)
library(cmdstanr)
library(car)
#library(SciViews)
library(tidyr)
library(dplyr)
setwd("D:/R projects/Park_grass_new_clear")

all0_abcd_sp_withfym = readRDS("data/para_treat_fit/all0_abcd_sp_withfym.RDS")
phdata = read.csv('data/para_treat_fit/01data2.csv')

phdata$plot[phdata$plot == '18_2_r'] = '18_2'
head(all0_abcd_sp_withfym)
combined_df = dplyr::bind_rows(all0_abcd_sp_withfym)
combined_df[is.na(combined_df)] = 0
combined_df = combined_df[,-c(4,5)]

nozero_counts = (colSums(combined_df != 0, na.rm = TRUE))
high_count_cols = names(nozero_counts[nozero_counts > 300])
low_count_cols = names(nozero_counts[nozero_counts < 300])

# 从原数据框中保留这些列
filtered_df = combined_df[, high_count_cols]
Rest = apply(combined_df[,4:ncol(combined_df)][, match(low_count_cols, names(combined_df[,4:ncol(combined_df)]))], 1, sum,na.rm=T)
combined_df3 = cbind(filtered_df, Rest)
combined_df4 = merge(combined_df3, phdata[,c(2,4, 12,13)], by = 'plot', all.x = T)
# 创建pH区间
combined_df5 = combined_df4 %>%
  group_by(pH, N_amount, P) %>%
  summarise(across(4:(ncol(.)-3),  # 假设前3列是plot,year,rep，最后3列是pH, N_amount, P
                   list(
                     biomass_sum = ~ sum(., na.rm = TRUE),
                     non_zero_count = ~ sum(. != 0, na.rm = TRUE)
                   ))) %>%
  ungroup()
bio_sum_long = combined_df5 %>%
  select(pH, N_amount, P, ends_with("_biomass_sum")) %>%
  pivot_longer(
    cols = -c(pH, N_amount, P),
    names_to = "sp",
    values_to = "bio_sum",
    names_pattern = "(.*)_biomass_sum"
  )
non_zero_long = combined_df5 %>%
  select(pH, N_amount, P, ends_with("_non_zero_count")) %>%
  pivot_longer(
    cols = -c(pH, N_amount, P),
    names_to = "sp",
    values_to = "no_zero_count",
    names_pattern = "(.*)_non_zero_count"
  )

# 合并两个结果
combined_df5_long = bio_sum_long %>%
  left_join(non_zero_long, by = c('pH', 'N_amount', 'P', "sp"))

combined_df = combined_df3
pyear = split(combined_df, combined_df$year) #create a different dataset within a list for each year
pchange = list()
pchange.logit = list()
pchange.log = list()
pchange.relative = list()

# This is to prepare the database in order to conduct the analyses where t+1/t (y axis) will be compared to t (x axis)
for(i in 1:(length(pyear) - 1)){
  # i = 1 
  xx = pyear[[i + 1]]
  names(xx) = paste(names(xx), "_delta", sep = "")
  pchange[[i]] = cbind(xx, pyear[[i]])
}

pchange.all = do.call("rbind", pchange)
Year_change = paste(1991:1999, 1992:2000, sep = "to")
# pchange.all2 = data.frame("Plot" = rep(unique(plants$Plot), 8), "Site" = strtrim(unique(plants$Plot), 1), "Year_change" = rep(Year_change, each = 150), "Yeart" = rep(1:8, each = 150), pchange.all)
# to calculate the log(Nt+1/Nt)
pchange.all[,c(73:105)] = (pchange.all[4:36]+0.01)/(pchange.all[40:72]+0.01)
hh = names(pchange.all)[grep("delta.1", names(pchange.all))]
hh2 =names(pchange.all[,c(40:72)])
yy = names(pchange.all[,c(4:36)])
pchange.all = merge(pchange.all, phdata[,c(2,4, 12, 13)], by = 'plot', all.x = T)
pchange.all$Yeart = pchange.all$year_delta - 1991

pchange.all2 = pchange.all
pchange.all2[,c(73:105)] = log((pchange.all2[4:36]+0.01)/(pchange.all2[40:72]+0.01))
pchange.all2[,c(40:72)] = log(pchange.all2[,c(40:72)] + 1)
#The addition of 0.01 allows the model to converge without changing the distribution of point and barely changing the upper and lower bounds.
#adding more magnitude (0.1) reduces the limits of the y axis (-4 to 3), and adding less magnitude increases the limits (-6 to 6). Current limits without any addition (-4 to 4)

# pchange.all2=do.call(data.frame, lapply
#                      (pchange.all2, function(value) replace
#                        (value, is.infinite(value),NA)))

sp_all = colnames(pchange.all[, 40:72])

##Let's plot an example to see how the data looks like intraspecific versus interspecific
par(mfrow=c(2, 2))
plot(pchange.all2$Pim.sax, exp(pchange.all2$Pim.sax_delta.1), xlab = "Cover Poa_pratensis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Intraspecific")
plot(pchange.all2$Pim.sax, (pchange.all2$Pim.sax_delta.1), xlab = "Cover Poa_pratensis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Intraspecific")
plot(pchange.all2$Agr.cap, pchange.all2$Agr.cap_delta.1, xlab = "Cover Poa_trivialis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Interspecific")


ncores = 4

#1. toy samples to test model struture and prior settings ----
# Next, we fit the bayesian models for comparison purposes. 
# This code will fit a bunch of models so it can take some time to run
# It takes around 1 hour on an M1 chip with 8 cores in parallel.
seedpriors_limit = c(
  set_prior("normal(0, 1)", nlpar = "r"
  ),
  set_prior("normal(.1, 5)", nlpar = "aAchmil"
            , lb = .001, ub=2
  ),
  set_prior("normal(.1, 5)", nlpar = "aAgrcap"
            , lb = .001, ub=2
  ),
  set_prior("normal(0, 2)", nlpar = "theta")
)

seedpriors_limit_nl = c(
  set_prior("normal(0, 1)", nlpar = "rA"
  ),
  set_prior("normal(0, 1)", nlpar = "rC"
  ),
  set_prior("normal(.1, 5)", nlpar = "aAchmil"
            , lb = .001, ub=2
  ),
  set_prior("normal(.1, 5)", nlpar = "aAgrcap"
            , lb = .001, ub=2
  ),
  set_prior("normal(0, 2)", nlpar = "theta")
)


seedpriors_nolimit = c(
  set_prior("normal(0, 1)", nlpar = "r"
            #, lb = 0, ub = 5000
  ),
  set_prior("normal(.1, 5)", nlpar = "aAchmil"
            #, lb = .001, ub=2
  ),
  set_prior("normal(.1, 5)", nlpar = "aAgrcap"
            #, lb = .001, ub=2
  ),
  set_prior("normal(0, 2)", nlpar = "theta")
)

ncores = 4 # set no. of cores for parallel MCMC runs.
bf_log_ricker = bf(
  Ach.mil_delta.1 ~ r - Focal_Ach.mil(aAchmil * Ach.mil * Back_Ach.mil - aAgrcap * Agr.cap* Back_Agr.cap),
  
  Agr.cap_delta.1 ~ r - Focal_Agr.cap(aAchmil * Ach.mil * Back_Ach.mil - aAgrcap * Agr.cap* Back_Agr.cap),
  
  r ~ pH + N_amount + P + (1|rep) + (1|rep:plot),
  
  aAchmil ~ pH + N_amount + P,
  aAgrcap ~ pH + N_amount + P,
  #autocor = ~arma(~ Yeart | rep:plot
  #             , p = 1, q = 0),
  nl = T
)

bf_log_ricker_nl = bf(
  Ach.mil_delta.1 ~ rA * (pH - 7)^2 + rC - aAchmil * Ach.mil - aAgrcap * Agr.cap,
  
  rA ~ 1,
  
  rC ~ N_amount + P +
    (1|rep) + (1|rep:plot),
  
  aAchmil ~ pH + N_amount + P,
  aAgrcap ~ pH + N_amount + P,
  #autocor = ~arma(~ Yeart | rep:plot
  #             , p = 1, q = 0),
  nl = T)



bayes_fit_log_ricker_limit = brm(bf_log_ricker, family=gaussian(),
                                 data = pchange.all2, prior = seedpriors_limit[-4,],
                                 chains = 4, cores = ncores,
                                 iter = 2500, control = list(adapt_delta = 0.99),
                                 backend = 'cmdstanr') %>% add_criterion("loo")
summary(bayes_fit_log_ricker_limit)

bayes_fit_log_ricker_nolimit = brm(bf_log_ricker, family=gaussian(),
                                   data = pchange.all2, prior = seedpriors_nolimit[-4,],
                                   chains = 4, cores = ncores,
                                   iter = 2500, control = list(adapt_delta = 0.99),
                                   backend = 'cmdstanr') %>% add_criterion("loo")
summary(bayes_fit_log_ricker_nolimit)

bayes_fit_log_ricker_limit_nl = brm(bf_log_ricker_nl, family=gaussian(),
                                    data = pchange.all2, prior = seedpriors_limit_nl[-5,],
                                    chains = 4, cores = ncores,
                                    iter = 2500, control = list(adapt_delta = 0.99),
                                    backend = 'cmdstanr') %>% add_criterion("loo")
summary(bayes_fit_log_ricker_limit_nl)


bf_linear = bf(Ach.mil_delta.1 ~ 
                 pH + N_amount + P +
                 Ach.mil + Agr.cap +
                 pH:Ach.mil + N_amount:Ach.mil + P:Ach.mil +
                 pH:Agr.cap + N_amount:Agr.cap + P:Agr.cap +
                 (1 | rep) + (1 | rep:plot))

bayes_fit_log_ricker_linear = brm(bf_linear, family=gaussian(),
                                  data = pchange.all2, #prior = seedpriors[-4,],
                                  chains = 4, cores = ncores,
                                  iter = 2500, control = list(adapt_delta = 0.99),
                                  backend = 'cmdstanr') %>% add_criterion("loo")
summary(bayes_fit_log_ricker_linear)


#perform the modelling with lme and temporal autocorrelation
lCtr = lmeControl(maxIter = 500, msMaxIter = 500, tolerance = 1e-6, niterEM = 250, msMaxEval = 200)

lme_fit_log_ricker = lme(as.formula(paste0(
  'Ach.mil_delta.1', " ~ pH*(", paste(hh2[c(1:2)], collapse = "+"), ") + ",
  "N_amount*(", paste(hh2[c(1:2)], collapse = "+"), ") + ",
  "P*(", paste(hh2[c(1:2)], collapse = "+"), ")"
)), data = pchange.all2, 
random = ~1|rep/plot, control = lCtr, correlation = corAR1(form = ~Yeart),
method = 'REML', na.action = na.omit)

summary(lme_fit_log_ricker)




#2. fit log_ricker models for all sps and force interactions to be competition #####
focal_sp ="Agr.cap"
# sp_sub = sp_all[1:3]\
sp_all_alpha = gsub('\\.', '', sp_all)
comp_terms = paste0(
  " - a", sp_all_alpha, " * ", sp_all
)

nl_formula_string = paste0(
  focal_sp, "_delta.1 ~ ",
  "r",
  paste(comp_terms, collapse = "")
  
)

bf_full = bf(
  formula = as.formula(nl_formula_string),
  r ~ pH + N_amount + P + (1|rep) + (1|rep:plot),
  aAchmil ~ pH + N_amount + P,
  aAgrcap ~ pH + N_amount + P,
  aAlopra ~ pH + N_amount + P, 
  aAntodo ~ pH + N_amount + P, 
  aArrela ~ pH + N_amount + P, 
  aCerfon ~ pH + N_amount + P, 
  aDacglo ~ pH + N_amount + P, 
  aFesrub ~ pH + N_amount + P, 
  aHelpub ~ pH + N_amount + P, 
  aHollan ~ pH + N_amount + P, 
  aLolper ~ pH + N_amount + P, 
  aPimsax ~ pH + N_amount + P, 
  aPlalan ~ pH + N_amount + P, 
  aPoapra ~ pH + N_amount + P, 
  aPoatri ~ pH + N_amount + P, 
  aRanacr ~ pH + N_amount + P, 
  aRumace ~ pH + N_amount + P, 
  aTaroff ~ pH + N_amount + P, 
  aTrapra ~ pH + N_amount + P, 
  aTrifla ~ pH + N_amount + P, 
  aLuzcam ~ pH + N_amount + P, 
  aTripra ~ pH + N_amount + P ,
  aAntsyl ~ pH + N_amount + P, 
  aBrohor ~ pH + N_amount + P ,
  aHersph ~ pH + N_amount + P ,
  aLatpra ~ pH + N_amount + P ,
  aConmaj ~ pH + N_amount + P ,
  aBrimed ~ pH + N_amount + P ,
  aCennig ~ pH + N_amount + P ,
  aLeohis ~ pH + N_amount + P ,
  aLotcor ~ pH + N_amount + P ,
  aSanmin ~ pH + N_amount + P ,
  aRest ~ pH + N_amount + P ,
  nl = TRUE
)


# 1. r 的先验
priors_lambda = set_prior(
  "normal(0, 1)" , 
  nlpar = "r"
)

# 2. 所有 a_ij 的先验
priors_a = lapply(
  sp_all_alpha,
  function(sp) {
    set_prior(
      "normal(0, 1)", lb = 0,
      nlpar = paste0("a", sp)
      # , lb = -5, ub = 5
    )
  }
)

# 3. 合并
seedpriors = c(
  priors_lambda,
  do.call(c, priors_a)
)
colnames(pchange.all2)
options(mc.cores = 4)  # 或你想用的核心数

bayes_fit_log_ricker_limit_full = brm(bf_full, family=gaussian(),
                                      data = pchange.all2, prior = seedpriors,
                                      chains = 4, 
                                      iter = 2500, control = list(adapt_delta = 0.99),
                                      backend = 'cmdstanr') %>% add_criterion("loo")
summary(bayes_fit_log_ricker_limit_full)




##running all the models for the 51 sps. Site alone included as random factor does not improve the model, nor temporal autocorrelation with longer lag times (t-2, t-3)
mlist_pH_Namount_P = list()
for(i in c(1:33)){
  # i = 1
  mlist_pH_Namount_P[[i]] = lme(as.formula(paste0(
    hh[i], " ~ pH*(", paste(hh2, collapse = "+"), ") + ",
    "N_amount*(", paste(hh2, collapse = "+"), ") + ",
    "P*(", paste(hh2, collapse = "+"), ")"
  )), data = pchange.all2, 
  random = ~1|rep/plot, control = lCtr, correlation = corAR1(form = ~Yeart), method = 'REML', na.action = na.omit)
}

saveRDS(mlist_pH_Namount_P, 'ricker_log/mlist_pH_Namount_P.RDS')
mlist_pH_Namount_P = readRDS("ricker_log/mlist_pH_Namount_P.RDS")

##AIC
for (i in 1:33){
  print(AIC(mlist_pH_Namount_P[[i]]))
}

coef.list = lapply(mlist_pH_Namount_P, function(x)summary(x)$coef$fixed)

inter.mat = matrix(nrow = length(hh), ncol = length(hh)) #matrix of species interactions.
pH.mat = matrix(nrow = length(hh), ncol = length(hh)) #matrix of how pH modify pairwise interactions.
N_amount.mat = matrix(nrow = length(hh), ncol = length(hh)) #matrix of how pH modify pairwise interactions.
P.mat = matrix(nrow = length(hh), ncol = length(hh)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P = matrix(nrow = length(hh), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it. 

for(i in 1:c(length(coef.list))){
  # i = 11
  cc = coef.list[[i]] ## extract coefficients
  inter.mat[i,] = cc[3:35]
  pH.mat[i,] = cc[38:70]
  N_amount.mat[i,] = cc[71:103]
  P.mat[i,] = cc[104:136]
  intrinsic.pH_N_amount_P[i,] = cc[c(1, 2, 36, 37)]
}
row.names(inter.mat) = hh2
colnames(inter.mat) = hh2
row.names(N_amount.mat) = hh2
colnames(N_amount.mat) = hh2
row.names(P.mat) = hh2
colnames(P.mat) = hh2
row.names(pH.mat) = hh2
colnames(pH.mat) = hh2
row.names(intrinsic.pH_N_amount_P) = hh2
colnames(intrinsic.pH_N_amount_P) = c("Intrinsic", "pH", 'N_amount','P')
#Save all these matrices and then go to Step 2 to calculate structural stability metrics. 

write.csv(inter.mat, "ricker_log/interaction_matrix_pH_N_amount_P.csv")
write.csv(pH.mat, "ricker_log/pH_matrix_pH_N_amount_P.csv")
write.csv(N_amount.mat, "ricker_log/N_amount_matrix_pH_N_amount_P.csv")
write.csv(P.mat, "ricker_log/P_matrix_pH_N_amount_P.csv")
write.csv(intrinsic.pH_N_amount_P, "ricker_log/intrinsic_pH_N_amount_P.csv")

#### Step 2  ####
###Step 2 Computing structural metrics for different species richness combos across the pH gradient

rm(list = ls())
library(ggplot2)
#3.Obtaining combinations to calculate niche and fitness diff.----
#loading average values
phdata = read.csv('results analysing prior/Plot_code_2025_05/RICKER_log_pH_N_amount_P/01data2.csv')
phdata$plot[phdata$plot == '18_2_r'] = '18_2'
intrinsic = read.table("results analysing prior/Plot_code_2025_05/RICKER_log_pH_N_amount_P/intrinsic_pH_N_amount_P.csv",
                       header = TRUE, sep = ",", row.names = 1)
alpha = as.matrix(read.table("results analysing prior/Plot_code_2025_05/RICKER_log_pH_N_amount_P/interaction_matrix_pH_N_amount_P.csv",
                             header = TRUE, sep = ",", row.names = 1))
pH_modify_alpha = as.matrix(read.table("results analysing prior/Plot_code_2025_05/RICKER_log_pH_N_amount_P/pH_matrix_pH_N_amount_P.csv",
                                       header = TRUE, sep = ",", row.names = 1))
N_amount_modify_alpha = as.matrix(read.table("results analysing prior/Plot_code_2025_05/RICKER_log_pH_N_amount_P/N_amount_matrix_pH_N_amount_P.csv",
                                             header = TRUE, sep = ",", row.names = 1))
P_modify_alpha = as.matrix(read.table("results analysing prior/Plot_code_2025_05/RICKER_log_pH_N_amount_P/P_matrix_pH_N_amount_P.csv",
                                      header = TRUE, sep = ",", row.names = 1))

#Simulate r values of pH_N_amount_P 
Simulate_trt = sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))

intrinsic_modify= data.frame()
xx = data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector = as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic))){
    # j = 1
    xx[j,1] = intrinsic[j,1] + intrinsic[j,2]*trt_vector[1]+ intrinsic[j,3]*trt_vector[2]+ intrinsic[j,4]*trt_vector[3]
    xx[j,2:4] = trt_vector
  }
  intrinsic_modify = rbind(intrinsic_modify, xx)
}
intrinsic_modify2 = merge(intrinsic_modify, combined_df5_long, by = c('sp','pH','N_amount','P'))
intrinsic_modify2$lg_bio_sum = log10(intrinsic_modify2$bio_sum)
intrinsic_modify2[intrinsic_modify2 == -Inf] = 0
intrinsic_modify3 = subset(intrinsic_modify2, intrinsic_modify2$N_amount == 0 & intrinsic_modify2$P == 0)
p = ggplot(intrinsic_modify2, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp)
p1 = ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ sp)
p2 = ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ pH)
p3 = ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ sp)
p4 = ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ pH)
p5 = ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()
p6 = ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()
library(gridExtra)
combined_plot = grid.arrange(p5,  p1, p2, p6, p3, p4, 
                             nrow = 2, ncol = 3)

# 导出为SVG
ggsave("ricker_log/intrinsic_abundance_pH_N_amount_P.svg", combined_plot, 
       width = 32, height = 16, dpi = 300)


saveRDS(intrinsic_modify, 'ricker_log/intrinsic_pH_N_amount_P.RDS')

#to obtain interaction matrices at different x values
alpha_modify = list()

for(i in 1:(length(Simulate_trt))){
  trt_vector = as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] = alpha + pH_modify_alpha*trt_vector[1] +N_amount_modify_alpha*trt_vector[2]
  + P_modify_alpha*trt_vector[3]
  
}


hist(alpha_modify[[1]], breaks = 100)
hist(alpha_modify[[84]], breaks = 100 )
saveRDS(alpha_modify, 'ricker_log/alpha_matrix_pH_N_amount_P.RDS')


