##### step1 ####
library(reshape2)
library(nlme)
library(brms)
library(cmdstanr)
library(car)
#library(SciViews)
library(tidyr)
library(dplyr)
library(stringr)
library(deSolve)
library(ggplot2)
all0_abcd_sp_withfym = readRDS("all0_abcd_sp_withfym.RDS")
phdata = read.csv('01data2.csv')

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
sp_cols <- setdiff(
  colnames(combined_df3),
  c("plot", "year", "rep")
)
sp_present_df <- combined_df3 %>%
  dplyr::group_by(plot) %>%
  dplyr::summarise(
    across(
      all_of(sp_cols),
      ~ as.integer(any(.x > 0, na.rm = TRUE))
    ),
    .groups = "drop"
  )
colnames(sp_present_df)[2:ncol(sp_present_df)] <- paste0(colnames(sp_present_df)[2:ncol(sp_present_df)], '_present')
colnames(sp_present_df) <- gsub("\\.", "", colnames(sp_present_df))

combined_df4 = merge(combined_df3, phdata[,c(2,4, 12,13)], by = 'plot', all.x = T)
# 创建pH区间
combined_df5 = combined_df4 %>%
  dplyr:: group_by(pH, N_amount, P) %>%
  dplyr:: summarise(across(4:(ncol(.)-3),  # 假设前3列是plot,year,rep，最后3列是pH, N_amount, P
                   list(
                     # biomass_sum = ~ sum(., na.rm = TRUE),
                     non_zero_count = ~ sum(. != 0, na.rm = TRUE),
                     zero_count = ~ sum(. == 0, na.rm = TRUE),
                     total_count = ~ sum(!is.na(.))
                     
                   ))) %>%
  ungroup()
combined_df_long <- combined_df5 %>%
  pivot_longer(
    cols      = ends_with("_count"),
    names_to  = c("species", ".value"),
    names_pattern = "(.*?)_(non_zero_count|zero_count|total_count)$"
  )
combined_df_long$occourance_rate <- combined_df_long$non_zero_count/combined_df_long$total_count
write.csv(combined_df_long, 'occourance.csv')

combined_df5 = combined_df4 %>%
  dplyr:: group_by(pH, N_amount, P, year) %>%
  dplyr:: summarise(across(3:(ncol(.)-4),  # 假设前3列是plot,year,rep，最后3列是pH, N_amount, P
                           list(
                             # biomass_sum = ~ sum(., na.rm = TRUE),
                             non_zero_count = ~ sum(. != 0, na.rm = TRUE),
                             zero_count = ~ sum(. == 0, na.rm = TRUE),
                             total_count = ~ sum(!is.na(.))
                             
                           ))) %>%
  ungroup()
combined_df_long <- combined_df5 %>%
  pivot_longer(
    cols      = ends_with("_count"),
    names_to  = c("species", ".value"),
    names_pattern = "(.*?)_(non_zero_count|zero_count|total_count)$"
  )
combined_df_long$occourance_rate <- combined_df_long$non_zero_count/combined_df_long$total_count
write.csv(combined_df_long, 'occourance_each_year.csv')
combined_df = combined_df3
pyear = split(combined_df, combined_df$year) #create a different dataset within a list for each year
pchange = list()

# This is to prepare the database in order to conduct the analyses where t+1/t (y axis) will be compared to t (x axis)
for(i in 1:(length(pyear) - 1)){
  # i = 1 
  xx = pyear[[i + 1]]
  names(xx) = paste(names(xx), "_delta", sep = "")
  pchange[[i]] = cbind(xx, pyear[[i]])
}

pchange.all = do.call("rbind", pchange)
pchange.all[,c(73:105)] = log((pchange.all[4:36]+0.01)/(pchange.all[40:72]+0.01))
colnames(pchange.all) <- gsub("\\.", "", colnames(pchange.all))
colnames(pchange.all[,c(40:72)])
sp_all <- colnames(pchange.all[, 40:72])
colnames(pchange.all[,c(73:105)])
pchange.all[,c(106:138)] = log(pchange.all[40:72] + 1)
colnames(pchange.all)[106:138] <- paste0(colnames(pchange.all[,c(40:72)]), '_log')
pchange.all[,c(139:171)] = (pchange.all[4:36]+0.01)/(pchange.all[40:72]+0.01)
colnames(pchange.all[,c(139:171)])
colnames(pchange.all)[139:171] <- paste0(colnames(pchange.all[,c(40:72)]), '_gro')
plot(log(pchange.all[,140]),pchange.all[,74])
pchange.all[172:204] <- log(pchange.all[40:72] + 1.01)
colnames(pchange.all[172:204] )
colnames(pchange.all)[172:204] <- paste0(colnames(pchange.all[,c(40:72)]), '_log_nozero')
pchange.all = merge(pchange.all, phdata[,c(2,4, 12, 13)], by = 'plot', all.x = T)
pchange.all <- merge(pchange.all, sp_present_df, by = 'plot')
hist(pchange.all$Alopra_delta1)
plot((pchange.all$Alopra_log), (pchange.all$Alopra_delta1))
plot((pchange.all$Agrcap), (pchange.all$Agrcap_delta1), xlab = "Cover Poa_trivialis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Interspecific")
plot((pchange.all$Pimsax_log), (pchange.all$Pimsax_delta1), xlab = "Cover Poa_pratensis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Intraspecific")
plot((pchange.all$Agrcap_log), (pchange.all$Agrcap_delta1), xlab = "Cover Poa_trivialis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Interspecific")



##### 物种在不同pH水平下平均生物量以及相对丰度    ####
all0_abcd_sp_withfym = readRDS("all0_abcd_sp_withfym.RDS")
phdata = read.csv('01data2.csv')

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
sp_cols <- setdiff(
  colnames(combined_df3),
  c("plot", "year", "rep")
)

combined_df4 = merge(combined_df3, phdata[,c(2,4, 12,13)], by = 'plot', all.x = T)
result <- combined_df4 %>%
  select(-plot, -year, -rep, -N_amount, -P) %>%   # 保留 pH 和所有物种列
  pivot_longer(cols = -pH, names_to = "species", values_to = "biomass") %>%
  group_by(pH, species) %>%
  summarise(
    mean_biomass = mean(biomass, na.rm = TRUE),
    sum_biomass = sum(biomass, na.rm = TRUE),
    sd_biomass   = sd(biomass, na.rm = TRUE),
    n            = n(),
    .groups      = "drop"
  )
result$log_mean_biomass <- log(result$mean_biomass)
ggplot(result, aes(x = pH, y = log_mean_biomass))+
  geom_point()+
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 5),
              se = TRUE, color = "blue", fill = "lightblue") +
  facet_wrap( ~ species, scales = 'free', ncol = 5)
ggplot(result, aes(x = pH, y = mean_biomass))+
  geom_point()+
  geom_smooth(method = "lm", 
              se = TRUE, color = "blue", fill = "lightblue") +
  facet_wrap( ~ species, scales = 'free', ncol = 5)
result %>%
  dplyr::filter(is.finite(log_mean_biomass)) %>%
  ggplot(aes(x = pH, y = log_mean_biomass)) +
  geom_point(size = 1) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 5),
              se = TRUE, color = "blue", fill = "lightblue") +
  facet_wrap(~ species, scales = "free",ncol = 5)
result %>%
  dplyr::filter(is.finite(log_mean_biomass)) %>%
  ggplot(aes(x = pH, y = log_mean_biomass)) +
  geom_point(size = 1) +
  geom_smooth(method = "gam", formula = y ~ s(x, bs = "cs", k = 5),
              se = TRUE, color = "blue", fill = "lightblue") +
  facet_wrap(~ species, scales = "free_y",ncol = 5)
# non_species_cols <- c("plot", "year", "rep", "N_amount", "P", "pH")
# 
# # 计算每个样方的总生物量（所有物种列之和）
# combined_df4 <- combined_df4 %>%
#   mutate(total_biomass = rowSums(select(., -all_of(non_species_cols)), na.rm = TRUE))
# combined_df4_rel <- combined_df4 %>%
#   mutate(across(-c(all_of(non_species_cols), total_biomass), 
#                 ~ if_else(total_biomass == 0, 0, . / total_biomass))) %>%
#   select(-total_biomass)   # 删除临时列
# 
# result_rel <- combined_df4_rel %>%
#   select(-plot, -year, -rep, -N_amount, -P) %>%   # 保留 pH 和所有物种列
#   pivot_longer(cols = -pH, names_to = "species", values_to = "biomass") %>%
#   group_by(pH, species) %>%
#   summarise(
#     mean_relative_biomass = mean(biomass, na.rm = TRUE),
#     sum_rebiomass = sum(biomass, na.rm = TRUE),
#     sd_rebiomass   = sd(biomass, na.rm = TRUE),
#     n            = n(),
#     .groups      = "drop"
#   )
# ggplot(result_rel, aes(x = pH, y = log(mean_relative_biomass +0.001)))+
#   geom_point()+
#   facet_wrap( ~ species, scales = 'free')

loo_result <- read.csv( 'brm_ricker_log_pH_N_amount_P\\loo_result.csv')
loo_result2 <- subset(loo_result, !(loo_result$method %in% c( "pHlm", "pHauto")))
loo_result2$pH <- as.factor(gsub("[^0-9.]", "", loo_result2$method))
p2 <- ggplot(loo_result2, aes(x = pH,y = elpd_loo)) +
  geom_point(width = 0.7, outlier.shape = 16, outlier.size = 2) +
  facet_wrap(~ species, scales = 'free')
p1 + p2 + plot_layout(guides = "collect") & theme(legend.position = "bottom")

max_pH <- result %>%
  group_by(species) %>%
  slice_max(
    order_by = mean_biomass,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  select(species, pH, mean_biomass)
write.csv(max_pH, 'pH_maxbiomass')
max_ELPD <- loo_result2 %>%
  group_by(species) %>%
  slice_max(
    order_by = elpd_loo,
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  select(species, pH, elpd_loo)
max_pH$species <- gsub("\\.", "", max_pH$species)
max_ELPD <- merge(max_ELPD, max_pH, by = 'species')
max_ELPD$pH.x <- as.numeric(as.character(max_ELPD$pH.x))
library(ggpmisc)
ggplot(max_ELPD, aes(x = pH.y, y = pH.x  ))+
  geom_smooth(method = "lm", method.args = list(family = quasibinomial()), se = TRUE)+
  stat_poly_eq( aes(label = paste(..rr.label.., ..p.value.label.., sep = "~~~")), formula = y ~ x, parse = TRUE, size = 2
  )+geom_point(size=2.3)+
  xlab("pH(max mean biomass)")+
  ylab("pH(max ELPD)")

result <- combined_df4 %>%
  select(-plot, -year, -rep) %>%   # 保留 pH 和所有物种列
  pivot_longer(cols = c(-pH, -N_amount, -P), names_to = "species", values_to = "biomass") %>%
  group_by(pH,  N_amount, P,species) %>%
  summarise(
    mean_biomass = mean(biomass, na.rm = TRUE),
    sum_biomass = sum(biomass, na.rm = TRUE),
    sd_biomass   = sd(biomass, na.rm = TRUE),
    n            = n(),
    n_zero      = sum(biomass == 0, na.rm = TRUE), # 零值的数量
    n_nonzero   = sum(biomass != 0, na.rm = TRUE), # 非零值的数量，不包含缺失值
    occourance_rate   = sum(biomass != 0, na.rm = TRUE)/n(), # 非零值的数量，不包含缺失值
    n_missing   = sum(is.na(biomass)), # 缺失值的数量
    .groups     = "drop" # 取消分组
  )
write.csv(result, 'occourance_rate.csv')

#####  unlimite a lm rickerlog pH7_non-linear ####
pchange.all$pH_nl <- (pchange.all$pH - 7)^2
plot(pchange.all$pH,pchange.all$pH_nl)
for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$pH
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$N_amount
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$P
}
rhs_base <- paste0( sp_all, "_log", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P", collapse = " + ")
result <- list()

for (sp in sp_all) {
  # sp = 'Agrcap'
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH_nl + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  
  result[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite_pHnl.RDS')

inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it. 
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH_nl", 'N_amount','P')
write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite_pHnl.csv")
write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite_pHnl.csv")
write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite_pHnl.csv")
write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite_pHnl.csv")
write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite_pHnl.csv")

#Simulate r values of pH_N_amount_P 
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_unlimite_pHnl.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values

for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-7)^2+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite_pHnl.RDS')


intrinsic_modify2 <- merge(intrinsic_modify, combined_df5_long, by = c('sp','pH','N_amount','P'))
intrinsic_modify2$lg_bio_sum <- log10(intrinsic_modify2$bio_sum)
intrinsic_modify2[intrinsic_modify2 == -Inf] <- 0
intrinsic_modify3 <- subset(intrinsic_modify2, intrinsic_modify2$N_amount == 0 & intrinsic_modify2$P == 0)

intrinsic1 <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.RDS')
plot(intrinsic1$intrinsic,intrinsic_modify$intrinsic)


alpha_matrix_pH_N_amount_P_lme <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/ricker_log_pH_N_amount_P/RICKER_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P.RDS")
alpha_matrix_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_matrix_pH_N_amount_P_lme[[8]])
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_modify[[8]])
#####  unlimite a lm rickerlog pH_non-linear ####
pchange.all$pH_nl <- (pchange.all$pH - 7)^2
plot(pchange.all$pH,pchange.all$pH_nl)
for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$pH
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$N_amount
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$P
}
rhs_base <- paste0( sp_all, "_log", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P", collapse = " + ")
result <- list()

for (sp in sp_all) {
  # sp = 'Agrcap'
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH + N_amount + P+ I(pH^2)")
           # ,
           # " + (1|plot/rep)"
    )
  get_prior <-  get_prior(formula_lin_env, data = pchange.all, family = gaussian())
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    set_prior("normal(-0.1, 0.5)", coef = "IpHE2"),
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  post <- as_draws_df(bayes_fit_log_ricker)
  pH_opt <- -post$b_pH / (2 * post$b_IpHE2)
  # 取后验摘要
  median(pH_opt)
  mean(pH_opt)
  
  quantile(pH_opt, c(0.025, 0.975))
  result[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite_pHnl.RDS')

inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it. 
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH_nl", 'N_amount','P')
write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite_pHnl.csv")
write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite_pHnl.csv")
write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite_pHnl.csv")
write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite_pHnl.csv")
write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite_pHnl.csv")

#Simulate r values of pH_N_amount_P 
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_unlimite_pHnl.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values

for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-7)^2+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite_pHnl.RDS')


intrinsic_modify2 <- merge(intrinsic_modify, combined_df5_long, by = c('sp','pH','N_amount','P'))
intrinsic_modify2$lg_bio_sum <- log10(intrinsic_modify2$bio_sum)
intrinsic_modify2[intrinsic_modify2 == -Inf] <- 0
intrinsic_modify3 <- subset(intrinsic_modify2, intrinsic_modify2$N_amount == 0 & intrinsic_modify2$P == 0)

intrinsic1 <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.RDS')
plot(intrinsic1$intrinsic,intrinsic_modify$intrinsic)


alpha_matrix_pH_N_amount_P_lme <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/ricker_log_pH_N_amount_P/RICKER_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P.RDS")
alpha_matrix_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_matrix_pH_N_amount_P_lme[[8]])
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_modify[[8]])

#####   limite a nl rickerlog  #####
focal_sp <- "Agrcap"
# sp_sub <- sp_all[1:3]
comp_terms <- paste0(
  "- a", sp_sub, " * log(", sp_sub, " + 1)"
)

nl_formula_string <- paste0(
  "log(", focal_sp, "_gro) ~ ",
   "log(lambda * exp(",
   paste(comp_terms, collapse = ""),
  "))"
   )

bf_log_ricker <- bf(
  formula = as.formula(nl_formula_string),
  lambda ~ pH + N_amount + P + (1|rep) + (1|rep:plot),
  nl = TRUE
)

a_forms <- lapply(
  sp_sub,
  function(sp)
    bf(as.formula(paste0("a", sp, " ~ pH + N_amount + P")))
)

bf_full <- bf_log_ricker + a_forms 
# 1. lambda 的先验
priors_lambda <- set_prior(
  "normal(1, 1000)" , lb = 0,
  nlpar = "lambda"
)

# 2. 所有 a_ij 的先验
priors_a <- lapply(
  sp_sub,
  function(sp) {
    set_prior(
      "normal(0, 1)", lb = 0,
      nlpar = paste0("a", sp)
      # , lb = -5, ub = 5
    )
  }
)

# 3. 合并
seedpriors <- c(
  priors_lambda,
  do.call(c, priors_a)
)
colnames(pchange.all)
options(mc.cores = 4)  # 或你想用的核心数

bayes_fit_log_ricker = brm(bf_full, family=gaussian(),
                           data = pchange.all, prior = seedpriors,
                           chains = 4, 
                           iter = 2500, control = list(adapt_delta = 0.99),
                           backend = 'cmdstanr') %>% add_criterion("loo")
summary(bayes_fit_log_ricker)
#### yq limite a lm rickerlog #####
limite_result <- list()
# Chain  finished unexpectedly! 30
for (i in 22) {
  # i = 32
  focal_sp =sp_all[i]
  # sp_sub = sp_all[1:3]\
  sp_all_alpha = gsub('\\.', '', sp_all)
  comp_terms = paste0(
    " - a", sp_all_alpha, " * ", sp_all,'_log'
  )
  
  nl_formula_string = paste0(
    focal_sp, "_delta1 ~ ",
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
  options(mc.cores = 4)  # 或你想用的核心数
  
  bayes_fit_log_ricker_limit_full = brm(bf_full, family=gaussian(),
                                        data = pchange.all, prior = seedpriors,
                                        chains = 4, 
                                        iter = 2000, control = list(adapt_delta = 0.99),
                                        backend = 'cmdstanr') 
  saveRDS(bayes_fit_log_ricker_limit_full, paste0('brm_ricker_log_pH_N_amount_P\\',i,'_',sp_all[i],'.RDS'))
  
  # limite_result[[sp_all[i]]]<- summary(bayes_fit_log_ricker_limit_full)$fixed
  write.csv( summary(bayes_fit_log_ricker_limit_full)$fixed,
             paste0('brm_ricker_log_pH_N_amount_P\\',i,'_',sp_all[i],'_ricker_log_limite.csv'))
}
A_intercept <- A_pH <- A_N_amount <- A_P <- 
  matrix(NA, length(sp_all), length(sp_all), dimnames = list(sp_all, sp_all))
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it. 
for(i in 1:length(sp_all)){
  # i = 1
  cc <- read.csv(paste0("brm_ricker_log_pH_N_amount_P/", i, "_", sp_all[i], ".csv"))
  inter.mat[i,] <-  cc[5:136, , drop = FALSE]$Estimate[
    grepl("_Intercept$", cc$X[5:136])
  ]
  pH.mat[i,] <-  cc[5:136, , drop = FALSE]$Estimate[
    grepl("_pH$", cc$X[5:136])
  ]
  N_amount.mat[i,] <- cc[5:136, , drop = FALSE]$Estimate[
    grepl("_N_amount$", cc$X[5:136])
  ]
  P.mat[i,] <- cc[5:136, , drop = FALSE]$Estimate[
    grepl("_P$", cc$X[5:136])
  ]
  intrinsic.pH_N_amount_P[i,] <- cc[c(1:4),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_limite.csv")
write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_limite.csv")
write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_limite.csv")
write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_limite.csv")
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_limite.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*trt_vector[1]+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_limite.RDS')
plot(intrinsic_pH_N_amount_P_unlimite$intrinsic, intrinsic_pH_N_amount_P_limite$intrinsic)
plot(alpha_matrix_pH_N_amount_P_unlimite[[1]], alpha_matrix_pH_N_amount_P_limite[[1]])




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



#### yq  unlimite a lm rickerlog pH_non-linear #####
unlimite_result <- list()
for (i in 1:10) {
  # i = 1
  focal_sp =sp_all[i]
  # sp_sub = sp_all[1:3]\
  sp_all_alpha = gsub('\\.', '', sp_all)
  comp_terms = paste0(
    " - a", sp_all_alpha, " * ", sp_all,'_log'
  )
  
  nl_formula_string = paste0(
    focal_sp, "_delta1 ~ ",
    "rA * (pH - 7)^2 + rC",
    paste(comp_terms, collapse = "")
    
  )
  
  bf_full = bf(
    formula = as.formula(nl_formula_string),
    rA ~ 1,
    rC ~ N_amount + P +
      (1|rep) + (1|rep:plot),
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
  priors_lambda = c(set_prior("normal(0, 1)", nlpar = "rA"),
  set_prior("normal(0, 1)", nlpar = "rC"
  )
  )
  
  # 2. 所有 a_ij 的先验
  priors_a = lapply(
    sp_all_alpha,
    function(sp) {
      set_prior(
        "normal(0, 1)",
        nlpar = paste0("a", sp),
       lb = -10, ub = 10
      )
    }
  )
  
  # 3. 合并
  seedpriors = c(
    priors_lambda,
    do.call(c, priors_a)
  )
  options(mc.cores = 4)  # 或你想用的核心数
  
  bayes_fit_log_ricker_limit_full = brm(bf_full, family=gaussian(),
                                        data = pchange.all, prior = seedpriors,
                                        chains = 4, 
                                        iter = 2000, control = list(adapt_delta = 0.99),
                                        backend = 'cmdstanr') 
  saveRDS(bayes_fit_log_ricker_limit_full, paste0('brm_ricker_log_pH_N_amount_P\\',i,'_',sp_all[i],'_unlim_nlpH.RDS'))
  
  # limite_result[[sp_all[i]]]<- summary(bayes_fit_log_ricker_limit_full)$fixed
  write.csv( summary(bayes_fit_log_ricker_limit_full)$fixed,
             paste0('brm_ricker_log_pH_N_amount_P\\',i,'_',sp_all[i],'_ricker_log_unlimite_nlpH.csv'))
}
A_intercept <- A_pH <- A_N_amount <- A_P <- 
  matrix(NA, length(sp_all), length(sp_all), dimnames = list(sp_all, sp_all))
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it. 
for(i in 1:length(sp_all)){
  # i = 1
  cc <- read.csv(paste0("brm_ricker_log_pH_N_amount_P/", i, "_", sp_all[i], ".csv"))
  inter.mat[i,] <-  cc[5:136, , drop = FALSE]$Estimate[
    grepl("_Intercept$", cc$X[5:136])
  ]
  pH.mat[i,] <-  cc[5:136, , drop = FALSE]$Estimate[
    grepl("_pH$", cc$X[5:136])
  ]
  N_amount.mat[i,] <- cc[5:136, , drop = FALSE]$Estimate[
    grepl("_N_amount$", cc$X[5:136])
  ]
  P.mat[i,] <- cc[5:136, , drop = FALSE]$Estimate[
    grepl("_P$", cc$X[5:136])
  ]
  intrinsic.pH_N_amount_P[i,] <- cc[c(1:4),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_limite.csv")
write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_limite.csv")
write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_limite.csv")
write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_limite.csv")
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_limite.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*trt_vector[1]+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_limite.RDS')
plot(intrinsic_pH_N_amount_P_unlimite$intrinsic, intrinsic_pH_N_amount_P_limite$intrinsic)
plot(alpha_matrix_pH_N_amount_P_unlimite[[1]], alpha_matrix_pH_N_amount_P_limite[[1]])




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

####  yq less data ####
for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$pH
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$N_amount
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$P
}
rhs_base <- paste0( sp_all, "_log_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result <- list()

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log"), paste0(sp_all, "_log_pH"),
        paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  options(mc.cores = 4)  # 或你想用的核心数
  
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  
  result[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite_lessyq.RDS')
result <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/result_pH_N_amount_P_unlimite_lessyq.RDS")

inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')

#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]

}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_unlimite_lessyq.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*trt_vector[1]+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite_lessyq.RDS')
intrinsic_modify <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite_lessyq.RDS')
plot(intrinsic_modify$pH, intrinsic_modify$intrinsic)
intrinsic_modify2 <- merge(intrinsic_modify, combined_df5_long, by = c('sp','pH','N_amount','P'))
intrinsic_modify2$lg_bio_sum <- log10(intrinsic_modify2$bio_sum)
intrinsic_modify2[intrinsic_modify2 == -Inf] <- 0
intrinsic_modify3 <- subset(intrinsic_modify2, intrinsic_modify2$N_amount == 0 & intrinsic_modify2$P == 0)


p <- ggplot(intrinsic_modify3, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp)
p1 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ sp)
p2 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ pH)
p3 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ sp)
p4 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ pH)
p5 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()
p6 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()
alpha_matrix_pH_N_amount_P_lme <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/ricker_log_pH_N_amount_P/RICKER_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P.RDS")
alpha_matrix_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_matrix_pH_N_amount_P_lme[[8]])


####  yq less data (back) ####
for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result <- list()

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  options(mc.cores = 4)  # 或你想用的核心数
  
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  
  result[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite_lessyq_back.RDS')
result <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/result_pH_N_amount_P_unlimite_lessyq_back.RDS")

inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')

#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_unlimite_lessyq_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*trt_vector[1]+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite_lessyq_back.RDS')


intrinsic_modify2 <- merge(intrinsic_modify, combined_df5_long, by = c('sp','pH','N_amount','P'))
intrinsic_modify2$lg_bio_sum <- log10(intrinsic_modify2$bio_sum)
intrinsic_modify2[intrinsic_modify2 == -Inf] <- 0
intrinsic_modify3 <- subset(intrinsic_modify2, intrinsic_modify2$N_amount == 0 & intrinsic_modify2$P == 0)
hist(intrinsic_modify$intrinsic)

p <- ggplot(intrinsic_modify3, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp)
p1 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ sp)
p2 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ pH)
p3 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ sp)
p4 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ pH)
p5 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()
p6 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()
alpha_matrix_pH_N_amount_P_lme <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/ricker_log_pH_N_amount_P/RICKER_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P.RDS")
alpha_matrix_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_matrix_pH_N_amount_P_lme[[8]])
intrinsic_modify <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite_lessyq_back.RDS')
plot( intrinsic_modify$pH,intrinsic_modify$intrinsic)


####  yq less data pHnl (back) ####
pchange.all$pH_nl <- (pchange.all$pH - 7)^2

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result <- list()

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  options(mc.cores = 4)  # 或你想用的核心数
  
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  
  result[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl_unlimite_lessyq_back.RDS')
result <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/result_pH_N_amount_P_pHnl_unlimite_lessyq_back.RDS")

inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')

#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl_unlimite_lessyq_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-7)^2+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl_unlimite_lessyq_back.RDS')
intrinsic_modify <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl7_unlimite_lessyq_back.RDS')
plot( intrinsic_modify$pH,intrinsic_modify$intrinsic)
intrinsic_modify2 <- merge(intrinsic_modify, combined_df5_long, by = c('sp','pH','N_amount','P'))
intrinsic_modify2$lg_bio_sum <- log10(intrinsic_modify2$bio_sum)
intrinsic_modify2[intrinsic_modify2 == -Inf] <- 0
intrinsic_modify3 <- subset(intrinsic_modify2, intrinsic_modify2$N_amount == 0 & intrinsic_modify2$P == 0)
hist(intrinsic_modify$intrinsic)

p <- ggplot(intrinsic_modify3, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp)
p1 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ sp)
p2 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ pH)
p3 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ sp)
p4 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ pH)
p5 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()
p6 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()
alpha_matrix_pH_N_amount_P_lme <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/ricker_log_pH_N_amount_P/RICKER_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P.RDS")
alpha_matrix_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_matrix_pH_N_amount_P_lme[[8]])



####  wzy less data ####
for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$pH
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$N_amount
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log")]] * pchange.all$P
}
rhs_base <- paste0( sp_all, "_log", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P", collapse = " + ")
result_w <- list()
options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite_lesswzy.RDS')

inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")

#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]

}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_unlimite_lesswzy.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*trt_vector[1]+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite_lesswzy.RDS')


intrinsic_modify2 <- merge(intrinsic_modify, combined_df5_long, by = c('sp','pH','N_amount','P'))
intrinsic_modify2$lg_bio_sum <- log10(intrinsic_modify2$bio_sum)
intrinsic_modify2[intrinsic_modify2 == -Inf] <- 0
intrinsic_modify3 <- subset(intrinsic_modify2, intrinsic_modify2$N_amount == 0 & intrinsic_modify2$P == 0)
p <- ggplot(intrinsic_modify3, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp)
p1 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ sp)
p2 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ pH)
p3 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ sp)
p4 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ pH)
p5 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()
p6 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()
alpha_matrix_pH_N_amount_P_lme <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/ricker_log_pH_N_amount_P/RICKER_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P.RDS")
alpha_matrix_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_matrix_pH_N_amount_P_lme[[8]])

plot(intrinsic_pH_N_amount_P_unlimite_lessyq $intrinsic,intrinsic_pH_N_amount_P_unlimite_lesswzy $intrinsic )
hist(intrinsic_pH_N_amount_P_unlimite_lessyq $intrinsic, breaks = 1000)
hist(intrinsic_pH_N_amount_P_unlimite_lesswzy $intrinsic, breaks = 1000)
plot(alpha_matrix_pH_N_amount_P_unlimite_lessyq[[1]],alpha_matrix_pH_N_amount_P_unlimite_lesswzy[[1]])
alpha_matrix_pH_N_amount_P_limite 
plot(alpha_matrix_pH_N_amount_P_unlimite_lessyq[[1]],alpha_matrix_pH_N_amount_P_unlimite[[1]])
plot(alpha_matrix_pH_N_amount_P_unlimite_lessyq[[1]],-alpha_matrix_pH_N_amount_P_limite[[1]])

####  wzy less data  (back )pH additive ####

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Antsyl'
  # sp = 'Arrela'
  # sp = 'Hollan'
  # sp = 'Sanmin'
  
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + s(pH, k = 5) + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b"),
    set_prior("exponential(1)", class = "sds")
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}

saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pHadditive_N_amount_P_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pHadditive_N_amount_P_unlimite_lesswzy_back.RDS')
result_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pHadditive_N_amount_P_unlimite_lesswzy_back_fit.RDS')
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pHadditive_N_amount_P_unlimite_lesswzy_back.RDS')
# 1. 按物种名称排序
species_names <- sort(names(result_stan))

stopifnot(length(species_names) > 0)

# 2. 提取每个物种的 r–pH 曲线
r_curve_list <- setNames(
  vector("list", length(species_names)),
  species_names
)

for (sp in species_names) {
  # sp = 'Achmil'
  fit <- result_stan[[sp]]
  
  # 使用该物种拟合数据的 pH 范围，避免超出范围外推
  observed_pH <- fit$data$pH
  observed_pH <- observed_pH[is.finite(observed_pH)]
  
  if (length(unique(observed_pH)) < 2) {
    stop("物种 ", sp, " 的有效 pH 值不足。")
  }
  
  newdat <- data.frame(
    pH = seq(
      min(observed_pH),
      max(observed_pH),
      length.out = 200
    ),
    N_amount = 0,
    P = 0
  )
  
  # 将所有物种相互作用预测变量设为 0
  interaction_cols <- grep(
    "_regu$",
    names(fit$data),
    value = TRUE
  )
  
  if (length(interaction_cols) == 0) {
    stop("物种 ", sp, " 的模型中未找到 _regu 变量。")
  }
  
  for (nm in interaction_cols) {
    newdat[[nm]] <- 0
  }
  
  # 提取增长项 r 的后验样本
  r_draws <- posterior_linpred(
    fit,
    newdata = newdat,
    re_formula = NA,
    transform = FALSE
  )
  
  r_curve_list[[sp]] <- data.frame(
    sp = sp,
    pH = newdat$pH,
    r = colMeans(r_draws),
    lower = apply(r_draws, 2, quantile, probs = 0.025),
    upper = apply(r_draws, 2, quantile, probs = 0.975)
  )
}

# 3. 合并，并固定分面顺序
r_curve_all <- bind_rows(r_curve_list)

r_curve_all$sp <- factor(
  r_curve_all$sp,
  levels = species_names
)

# 4. 所有物种画在一张图中
p_r_pH <- ggplot(r_curve_all, aes(x = pH, y = r)) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    fill = "#3182BD",
    alpha = 0.20
  ) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey55",
    linewidth = 0.4
  ) +
  geom_line(
    colour = "#08519C",
    linewidth = 0.8
  ) +
  facet_wrap(
    ~ sp,
    ncol = 5,
    scales = "free_y"
  ) +
  labs(
    x = "pH",
    y = "Growth term r (log-growth scale)",
    subtitle = "N = 0, P = 0; shaded bands: 95% credible intervals"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.background = element_rect(
      fill = "grey95",
      colour = "grey75"
    ),
    strip.text = element_text(face = "italic"),
    panel.spacing = grid::unit(0.8, "lines")
  )

print(p_r_pH)

# 5. 保存图片和曲线数据
dir.create("outputs", showWarnings = FALSE)

figure_height <- max(
  4,
  ceiling(length(species_names) / 5) * 2
)

ggsave(
  "outputs/r_pHreal_all_species.png",
  plot = p_r_pH,
  width = 14,
  height = figure_height,
  units = "in",
  dpi = 300,
  bg = "white"
)


stopifnot(
  length(sp_all) > 0,
  !anyDuplicated(sp_all),
  all(sp_all %in% names(result_stan))
)

env_grid <- phdata %>%
  distinct(pH, N_amount, P) %>%
  filter(
    is.finite(pH),
    is.finite(N_amount),
    is.finite(P)
  ) %>%
  mutate(
    treatment = paste(pH, N_amount, P, sep = "_")
  ) %>%
  arrange(treatment)

stopifnot(nrow(env_grid) > 0)

Simulate_trt <- env_grid$treatment

# =========================================================
# 2. 提取 summary，并按名称提取相互作用系数
# =========================================================

result_w <- lapply(
  result_stan[sp_all],
  function(fit) summary(fit)$fixed
)

# 行：受影响的目标物种 i
# 列：施加影响的物种 j
empty_mat <- matrix(
  NA_real_,
  nrow = length(sp_all),
  ncol = length(sp_all),
  dimnames = list(sp_all, sp_all)
)

inter.mat    <- empty_mat
pH.mat       <- empty_mat
N_amount.mat <- empty_mat
P.mat        <- empty_mat

coef_base <- paste0(sp_all, "_log_nozero_present_regu")
coef_pH   <- paste0(sp_all, "_log_pH_regu")
coef_N    <- paste0(sp_all, "_log_N_regu")
coef_P    <- paste0(sp_all, "_log_P_regu")

interaction_cols <- c(
  coef_base, coef_pH, coef_N, coef_P
)

for (sp in sp_all) {
  
  cc <- result_w[[sp]]
  
  missing_coef <- setdiff(interaction_cols, rownames(cc))
  
  if (length(missing_coef) > 0) {
    stop(
      "物种 ", sp, " 缺少系数：",
      paste(missing_coef, collapse = ", ")
    )
  }
  
  # 按系数名称提取，避免加入平滑项后行号变化
  inter.mat[sp, ]    <- cc[coef_base, "Estimate"]
  pH.mat[sp, ]       <- cc[coef_pH,   "Estimate"]
  N_amount.mat[sp, ] <- cc[coef_N,    "Estimate"]
  P.mat[sp, ]        <- cc[coef_P,    "Estimate"]
}

# =========================================================
# 3. 计算每个环境组合下的 a 矩阵
# =========================================================

alpha_modify <- setNames(
  vector("list", nrow(env_grid)),
  Simulate_trt
)

for (i in seq_len(nrow(env_grid))) {
  
  alpha_modify[[i]] <-
    inter.mat +
    pH.mat       * env_grid$pH[i] +
    N_amount.mat * env_grid$N_amount[i] +
    P.mat        * env_grid$P[i]
}

# 例如：查看第一个环境组合及其相互作用矩阵
env_grid[1, ]
alpha_modify[[1]]

# =========================================================
# 4. 计算每个环境组合下的 r
# =========================================================

intrinsic_list <- setNames(
  vector("list", length(sp_all)),
  sp_all
)

for (sp in sp_all) {
  
  fit <- result_stan[[sp]]
  
  newdat <- as.data.frame(
    env_grid[, c("pH", "N_amount", "P")]
  )
  
  # 相互作用项贡献设为 0，仅保留增长项 r
  for (nm in interaction_cols) {
    newdat[[nm]] <- 0
  }
  
  # 自动计算截距、完整 pH 平滑项、N 和 P 直接效应
  r_draws <- posterior_linpred(
    fit,
    newdata = newdat,
    re_formula = NA,
    transform = FALSE
  )
  
  intrinsic_list[[sp]] <- data.frame(
    intrinsic = colMeans(r_draws),
    pH = env_grid$pH,
    N_amount = env_grid$N_amount,
    P = env_grid$P,
    sp = sp,
    treatment = Simulate_trt,
    Est.Error = apply(r_draws, 2, sd),
    lower = apply(r_draws, 2, quantile, probs = 0.025),
    upper = apply(r_draws, 2, quantile, probs = 0.975)
  )
}

intrinsic_modify <- bind_rows(intrinsic_list)

# 按环境组合、原物种顺序排列
intrinsic_modify <- intrinsic_modify[
  order(
    match(intrinsic_modify$treatment, Simulate_trt),
    match(intrinsic_modify$sp, sp_all)
  ),
]
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pHadditive_N_amount_P_unlimite_lesswzy_back.RDS')
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pHadditive_N_amount_P_unlimite_lesswzy_back.RDS')
plot(intrinsic_modify$pH,intrinsic_modify$intrinsic)
plot(intrinsic_modify$N_amount,intrinsic_modify$intrinsic)
plot(intrinsic_modify$N_amount,intrinsic_modify$pH)

plot(intrinsic_modifylm$pH,intrinsic_modifylm$intrinsic)
plot(intrinsic_modifypH7$pH,intrinsic_modifypH7$intrinsic)

####  wzy less data  (back )pHlm ####

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite_lesswzy_back.RDS')
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")

#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*trt_vector[1]+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')


intrinsic_modify2 <- merge(intrinsic_modify, combined_df5_long, by = c('sp','pH','N_amount','P'))
intrinsic_modify2$lg_bio_sum <- log10(intrinsic_modify2$bio_sum)
intrinsic_modify2[intrinsic_modify2 == -Inf] <- 0
intrinsic_modify3 <- subset(intrinsic_modify2, intrinsic_modify2$N_amount == 0 & intrinsic_modify2$P == 0)
p <- ggplot(intrinsic_modify3, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp)
p1 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ sp)
p2 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ pH)
p3 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ sp)
p4 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ pH)
p5 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()
p6 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()
alpha_matrix_pH_N_amount_P_lme <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/ricker_log_pH_N_amount_P/RICKER_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P.RDS")
alpha_matrix_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_matrix_pH_N_amount_P_lme[[8]])

plot(intrinsic_pH_N_amount_P_unlimite_lessyq $intrinsic,intrinsic_pH_N_amount_P_unlimite_lesswzy $intrinsic )
hist(intrinsic_pH_N_amount_P_unlimite_lessyq $intrinsic, breaks = 1000)
hist(intrinsic_pH_N_amount_P_unlimite_lesswzy $intrinsic, breaks = 1000)

####  wzy less data (back) pHlm -- weak biomass trend prior ####
# 先运行step1和生成result的生物量汇总部分，再单独运行本section。
# 写法沿用原pHlm：pchange.all_sp、formula_lin_env、seedpriors、result_stan、result_w。
# 新增内容只有：计算标准化生物量斜率，以及为独立pH系数指定弱方向先验。
# 本段会重新创建result_stan/result_w；拟合结果保存在独立目录。
# 后方原posterior draws section仍读取旧文件，分析新模型时需使用本段输出文件。

library(brms)

# 1. 先计算每个物种的生物量-pH斜率 ----
# 标准化斜率 = 原斜率 * sd(pH) / sd(mean_biomass)。
# 单自变量、含截距的lm中，它等于Pearson相关系数，范围[-1,1]。
# 生物量单位改变（如g改成mg）不会改变这个数。
# 它只提供弱方向信息，不意味着生物量趋势等于控制邻体后的r趋势。
prior_weight <- 1     # 可调的引导强度；0恢复原零均值先验，0.5为弱偏移示例
prior_sd_pH <- 1        # 沿用原pH系数先验标准差（r每单位pH的尺度）
output_prior <- 'brm_ricker_log_pH_N_amount_P/pHlm_biomass_weakprior'
dir.create(output_prior,recursive=TRUE,showWarnings=FALSE)
stopifnot(exists('result'),exists('sp_all'),exists('pchange.all'),exists('sp_present_df'),
          is.finite(prior_weight),prior_weight>=0,
          is.finite(prior_sd_pH),prior_sd_pH>0)

result_bio <- as.data.frame(result)
result_bio$sp <- gsub('.', '', as.character(result_bio$species),fixed=TRUE)
stopifnot(all(sp_all %in% result_bio$sp))
prior_table <- data.frame(sp=sp_all,slope_biomass=NA_real_,
                         slope_standardized=NA_real_,prior_mean=NA_real_,
                         prior_sd=prior_sd_pH,prior_weight=prior_weight)
for (sp in sp_all) {
  # sp = 'Achmil'
  result_sp <- result_bio[result_bio$sp==sp,]
  stopifnot(length(unique(result_sp$species))==1L)
  result_sp <- result_sp[is.finite(result_sp$pH) & is.finite(result_sp$mean_biomass),]
  stopifnot(nrow(result_sp)>=3L,sd(result_sp$pH)>0)
  fit_biomass <- lm(mean_biomass ~ pH,data=result_sp)
  slope_biomass <- unname(coef(fit_biomass)['pH'])
  # 如果生物量完全不变，无法提供方向信息，先验均值设为0。
  slope_standardized <- 0
  if (sd(result_sp$mean_biomass)>0) {
    slope_standardized <- slope_biomass * sd(result_sp$pH) / sd(result_sp$mean_biomass)
  }
  stopifnot(is.finite(slope_standardized),abs(slope_standardized)<=1+1e-8)
  prior_mean <- prior_weight * slope_standardized * prior_sd_pH
  prior_table[prior_table$sp==sp,'slope_biomass'] <- slope_biomass
  prior_table[prior_table$sp==sp,'slope_standardized'] <- slope_standardized
  prior_table[prior_table$sp==sp,'prior_mean'] <- prior_mean
}
print(prior_table)
write.csv(prior_table,paste0(output_prior,'/prior_table.csv'),row.names=FALSE)
# 注意：同一数据生成先验并参与拟合属于数据驱动分析。
# 建议与prior_weight=0的模型比较，并结合先验预测检查选择强度/标准差。

# 2. 相互作用项：与原pHlm section相同 ----
for (sp in sp_all) {
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH * pchange.all[,paste0(sp, "_present")]
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P * pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0(sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0(sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0(sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0(sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()
options(mc.cores = 4)

# 3. 逐物种拟合：主要变化在seedpriors中 ----
# 运行这一段会开始Stan采样；上面两段只计算先验并准备数据。
for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                          paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))] *
    pchange.all_sp[,paste0(sp, "_present")]
  colnames(d1) <- paste0(colnames(d1), '_regu')
  # 按列名写入，重复运行本段也不会产生重复列。
  pchange.all_sp[,colnames(d1)] <- d1
  present_plots <- sp_present_df$plot[sp_present_df[[paste0(sp, "_present")]] == 1]
  pchange.all_sp <- subset(pchange.all_sp,pchange.all_sp$plot %in% present_plots)
  
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH + N_amount + P")
  )
  
  missing_columns <- setdiff(all.vars(formula_lin_env),names(pchange.all_sp))
  if(length(missing_columns)>0L) stop(paste('Missing columns:',paste(missing_columns,collapse=', ')))

  # 新增：读取当前物种的先验均值。
  prior_mean <- prior_table$prior_mean[match(sp,prior_table$sp)]
  seedpriors <- c(
    set_prior("normal(0, 1)", class = "Intercept"),
    set_prior("normal(0, 1)", class = "b"),
    # 新增：独立pH项（r-pH关系）；各物种_log_pH_regu项仍用normal(0,1)。
    set_prior(sprintf("normal(%.17g, %.17g)",prior_mean,prior_sd_pH),
              class = "b", coef = "pH")
  )
  message(sp,': pH prior = normal(',round(prior_mean,4),', ',prior_sd_pH,')')
  bayes_fit_log_ricker <- brm(formula_lin_env,family = gaussian(),
                             data = pchange.all_sp,prior = seedpriors,
                             chains = 4,cores = 4,
                             iter = 2500,control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr',seed = 20261104+match(sp,sp_all))
  saveRDS(bayes_fit_log_ricker,paste0(output_prior,'/fit_',sp,'.RDS'))
  bayes_fit_log_ricker <- add_criterion(bayes_fit_log_ricker,'loo')
  saveRDS(bayes_fit_log_ricker,paste0(output_prior,'/fit_',sp,'.RDS'))
  result_stan[[sp]] <- bayes_fit_log_ricker
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
  saveRDS(result_w,paste0(output_prior,'/result_fixed_effects.RDS'))
}
saveRDS(result_stan,paste0(output_prior,'/result_fits.RDS'))
# 拟合结束后，如需恢复这些对象：
result_stan <- readRDS(paste0(output_prior,'/result_fits.RDS'))
result_w <- readRDS(paste0(output_prior,'/result_fixed_effects.RDS'))
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')

Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
library(stringr)
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pHlm_prior_N_amount_P_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*trt_vector[1]+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pHlm_prior_N_amount_P_unlimite_lesswzy_back.RDS')

intrinsic_modify_lm <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')
intrinsic_modify_merge <- merge(intrinsic_modify, intrinsic_modify_lm, by = c('pH', 'N_amount', 'P', 'sp'))
library(ggplot2)
ggplot(intrinsic_modify_merge, aes(x = intrinsic.x , intrinsic.y))+
  geom_point()+
  facet_wrap( ~ sp)
####  wzy less data  (back ) ph lm posterior draws ####
library(posterior)
library(stringr)
result_stan <- readRDS("brm_ricker_log_pH_N_amount_P/result_pH_N_amount_P_unlimite_lesswzy_back_fit.RDS")

set.seed(1234)

n_draws <- 1000
n_sp <- length(sp_all)


# 每个元素保存一个 focal species 的 1000 个 posterior samples
posterior_samples <- vector("list", n_sp)
names(posterior_samples) <- sp_all
for (i in seq_along(sp_all)) {
  # i = 1
  sp <- sp_all[i]
  
  # 提取 posterior draws
  post <- posterior::as_draws_matrix(result_stan[[sp]])
  n_post <- nrow(post)
  # 如果 posterior draws > 1000，则无放回抽取
  # 如果不足 1000，则有放回抽取
  sample_id <- sample(
    seq_len(n_post),
    size = n_draws,
    replace = n_post < n_draws
  )
  
  post <- post[sample_id, , drop = FALSE]
  
  
  posterior_samples[[sp]] <- post
}

inter_array <- array(
  NA_real_,
  dim = c(n_draws, n_sp, n_sp),
  dimnames = list(
    paste0("draw_", 1:n_draws),
    sp_all,
    sp_all
  )
)

pH_array <- array(
  NA_real_,
  dim = c(n_draws, n_sp, n_sp),
  dimnames = list(
    paste0("draw_", 1:n_draws),
    sp_all,
    sp_all
  )
)

N_amount_array <- array(
  NA_real_,
  dim = c(n_draws, n_sp, n_sp),
  dimnames = list(
    paste0("draw_", 1:n_draws),
    sp_all,
    sp_all
  )
)

P_array <- array(
  NA_real_,
  dim = c(n_draws, n_sp, n_sp),
  dimnames = list(
    paste0("draw_", 1:n_draws),
    sp_all,
    sp_all
  )
)



for (i in seq_along(sp_all)) {
  
  sp <- sp_all[i]
  
  post <- posterior_samples[[sp]]
  
  # interaction coefficients
  interaction_names <- paste0(
    "b_",
    sp_all,
    "_log_nozero_present_regu"
  )
  
  # pH modification of interactions
  pH_names <- paste0(
    "b_",
    sp_all,
    "_log_pH_regu"
  )
  
  # N modification of interactions
  N_names <- paste0(
    "b_",
    sp_all,
    "_log_N_regu"
  )
  
  # P modification of interactions
  P_names <- paste0(
    "b_",
    sp_all,
    "_log_P_regu"
  )
  
  # focal species i 的整行 interaction coefficients
  inter_array[, i, ] <-
    as.matrix(post[, interaction_names, drop = FALSE])
  
  pH_array[, i, ] <-
    as.matrix(post[, pH_names, drop = FALSE])
  
  N_amount_array[, i, ] <-
    as.matrix(post[, N_names, drop = FALSE])
  
  P_array[, i, ] <-
    as.matrix(post[, P_names, drop = FALSE])
  
  
  
  intrinsic_draws[, i] <-
    post[, "b_Intercept"]
  
  pH_draws[, i] <-
    post[, "b_pH"]
  
  intrinsic_N_draws[, i] <-
    post[, "b_N_amount"]
  
  intrinsic_P_draws[, i] <-
    post[, "b_P"]
}

alpha_modify <- vector("list", n_draws)

names(alpha_modify) <- paste0("draw_", 1:n_draws)

for (d in seq_len(n_draws)) {
  
  alpha_modify[[d]] <- vector(
    "list",
    length(Simulate_trt)
  )
  
  names(alpha_modify[[d]]) <- Simulate_trt
  
  for (e in seq_along(Simulate_trt)) {
    
    trt_vector <- as.numeric(
      str_split(Simulate_trt[e], "_")[[1]]
    )
    
    pH_value <- trt_vector[1]
    N_value  <- trt_vector[2]
    P_value  <- trt_vector[3]
    
    
    A <- inter_array[d, , ] +
      pH_array[d, , ] * pH_value +
      N_amount_array[d, , ] * N_value +
      P_array[d, , ] * P_value
    
    A <- matrix(
      A,
      nrow = n_sp,
      ncol = n_sp,
      dimnames = list(
        sp_all,
        sp_all
      )
    )
    
    alpha_modify[[d]][[e]] <- A
  }
}

intrinsic_modify <- vector("list", n_draws)

names(intrinsic_modify) <- paste0(
  "draw_", 1:n_draws
)

for (d in seq_len(n_draws)) {
  
  intrinsic_modify[[d]] <- vector(
    "list",
    length(Simulate_trt)
  )
  
  names(intrinsic_modify[[d]]) <- Simulate_trt
  
  for (e in seq_along(Simulate_trt)) {
    
    trt_vector <- as.numeric(
      str_split(Simulate_trt[e], "_")[[1]]
    )
    
    pH_value <- trt_vector[1]
    N_value  <- trt_vector[2]
    P_value  <- trt_vector[3]
    
    
    r_value <-
      intrinsic_draws[d, ] +
      pH_draws[d, ] * pH_value +
      intrinsic_N_draws[d, ] * N_value +
      intrinsic_P_draws[d, ] * P_value
    
    r_df <- data.frame(
      intrinsic = as.numeric(r_value),
      pH = pH_value,
      N_amount = N_value,
      P = P_value,
      sp = sp_all,
      row.names = sp_all
    )
    
    intrinsic_modify[[d]][[e]] <- r_df
  }
}


n_draws <- length(intrinsic_modify)
env_names <- names(intrinsic_modify[[1]])

r_summary <- vector("list", length(env_names))
names(r_summary) <- env_names

for (env in env_names) {
  
  
  r_mat <- do.call(
    rbind,
    lapply(intrinsic_modify, function(x) {
      x[[env]]$intrinsic
    })
  )
  
  colnames(r_mat) <- sp_all
  
  
  r_summary[[env]] <- data.frame(
    sp = sp_all,
    r_mean = colMeans(r_mat, na.rm = TRUE),
    r_sd = apply(r_mat, 2, sd, na.rm = TRUE),
    r_negative_n = colSums(r_mat < 0, na.rm = TRUE),
    r_negative_prop = colMeans(r_mat < 0, na.rm = TRUE)
  )
}

r_summary_df <- do.call(
  rbind,
  lapply(names(r_summary), function(env) {
    
    dat <- r_summary[[env]]
    
    trt_vector <- as.numeric(
      str_split(env, "_")[[1]]
    )
    
    dat$pH <- trt_vector[1]
    dat$N_amount <- trt_vector[2]
    dat$P <- trt_vector[3]
    dat$env <- env
    
    dat
  })
)

rownames(r_summary_df) <- NULL

intrinsic_modify_mean <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')
plot(intrinsic_modify_mean$intrinsic, r_summary_df$r_mean)

alpha_summary <- vector("list", length(env_names))
names(alpha_summary) <- env_names

for (env in env_names) {
  
  A_array <- array(
    NA_real_,
    dim = c(
      n_draws,
      length(sp_all),
      length(sp_all)
    ),
    dimnames = list(
      paste0("draw_", 1:n_draws),
      sp_all,
      sp_all
    )
  )
  
  for (d in seq_len(n_draws)) {
    
    A_array[d, , ] <- alpha_modify[[d]][[env]]
    
  }
  
  
  A_mean <- apply(
    A_array,
    c(2, 3),
    mean,
    na.rm = TRUE
  )
  
  
  A_sd <- apply(
    A_array,
    c(2, 3),
    sd,
    na.rm = TRUE
  )
  
  dimnames(A_mean) <- list(sp_all, sp_all)
  dimnames(A_sd) <- list(sp_all, sp_all)
  
  alpha_summary[[env]] <- list(
    mean = A_mean,
    sd = A_sd
  )
}
alpha_modify_mean <- readRDS('brm_ricker_log_pH_N_amount_P\\alpha_matrix_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')
plot(alpha_modify_mean[[1]], alpha_summary[[1]][[1]])
saveRDS(alpha_summary,'brm_ricker_log_pH_N_amount_P\\alpha_posterior_summary_pH_N_amount_P_pHlm_unlimite_lesswzy_back.RDS')
saveRDS(alpha_modify,'brm_ricker_log_pH_N_amount_P\\alpha_posterior_pH_N_amount_P_pHlm_unlimite_lesswzy_back.RDS')

saveRDS(r_summary_df,'brm_ricker_log_pH_N_amount_P\\intrinsic_posterior_summary_pH_N_amount_P_pHlm_unlimite_lesswzy_back.RDS')
saveRDS(intrinsic_modify,'brm_ricker_log_pH_N_amount_P\\intrinsic_posterior_pH_N_amount_P_pHlm_unlimite_lesswzy_back.RDS')



####  wzy less data  (back ) pHlm structural-forecasting ########
for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite_lesswzy_back_fit.RDS')

options(mc.cores = 4)  # 或你想用的核心数

library(future.apply)
library(posterior)
draw_list <- lapply(result_stan, function(fit){
  as.matrix(as_draws_df(fit))
})
set.seed(123)

x <- sample(
  1:nrow(draw_list[[1]]),
  1000,
  replace = FALSE
)
library(parallel)

plan(multisession, workers = 3)
posterior_result <-
  future_lapply(
    seq_along(x),
    function(d){
      
      inter.mat <- matrix(NA_real_, length(sp_all), length(sp_all))
      pH.mat <- matrix(NA_real_, length(sp_all), length(sp_all))
      N_amount.mat <- matrix(NA_real_, length(sp_all), length(sp_all))
      P.mat <- matrix(NA_real_, length(sp_all), length(sp_all))
      intrinsic.mat <- matrix(NA_real_, length(sp_all), 4)
      
      for(i in seq_along(sp_all)){
        
        cc <- draw_list[[i]][x[d], ]
        
        inter.mat[i, ] <- cc[2:34]
        pH.mat[i, ] <- cc[35:67]
        N_amount.mat[i, ] <- cc[68:100]
        P.mat[i, ] <- cc[101:133]
        intrinsic.mat[i, ] <- cc[c(1,134,135,136)]
        
      }
      
      rownames(inter.mat) <- sp_all
      colnames(inter.mat) <- sp_all
      
      rownames(pH.mat) <- sp_all
      colnames(pH.mat) <- sp_all
      
      rownames(N_amount.mat) <- sp_all
      colnames(N_amount.mat) <- sp_all
      
      rownames(P.mat) <- sp_all
      colnames(P.mat) <- sp_all
      
      rownames(intrinsic.mat) <- sp_all
      colnames(intrinsic.mat) <- c(
        "Intrinsic",
        "pH",
        "N_amount",
        "P"
      )
      
      list(
        inter = inter.mat,
        pH = pH.mat,
        N = N_amount.mat,
        P = P.mat,
        intrinsic = intrinsic.mat
      )
      
    },
    future.seed = TRUE
  )
inter.list <- lapply(posterior_result, `[[`, "inter")
pH.list <- lapply(posterior_result, `[[`, "pH")
N_amount.list <- lapply(posterior_result, `[[`, "N")
P.list <- lapply(posterior_result, `[[`, "P")
intrinsic.list <- lapply(posterior_result, `[[`, "intrinsic")


library(stringr)

Simulate_trt <- sort(unique(
  paste(phdata$pH,
        phdata$N_amount,
        phdata$P,
        sep = "_")
))

species_names <- colnames(combined_df3)[4:ncol(combined_df3)]

alpha_modify <- vector("list", length(inter.list))

for(d in seq_along(inter.list)){
  
  alpha_draw <- vector("list", length(Simulate_trt))
  
  inter.mat <- inter.list[[d]]
  pH.mat <- pH.list[[d]]
  N_amount.mat <- N_amount.list[[d]]
  P.mat <- P.list[[d]]
  
  for(i in seq_along(Simulate_trt)){
    
    trt_vector <- as.numeric(
      str_split(Simulate_trt[i], "_")[[1]]
    )
    
    alpha <- inter.mat +
      pH.mat * trt_vector[1] +
      N_amount.mat * trt_vector[2] +
      P.mat * trt_vector[3]
    
    rownames(alpha) <- species_names
    colnames(alpha) <- species_names
    
    alpha_draw[[i]] <- alpha
  }
  
  alpha_modify[[d]] <- alpha_draw
  
  if(d %% 50 == 0)
    cat("Finished posterior draw", d, "\n")
}

saveRDS(
  alpha_modify,
  "brm_ricker_log_pH_N_amount_P/alpha_matrix_posterior_pHlm1000.RDS"
)
trt_matrix <- do.call(
  rbind,
  strsplit(Simulate_trt, "_", fixed = TRUE)
)

trt_matrix <- apply(trt_matrix, 2, as.numeric)

intrinsic_modify <- vector("list", length(intrinsic.list))

for(d in seq_along(intrinsic.list)){
  
  intrinsic_draw <- vector("list", nrow(trt_matrix))
  
  coef_mat <- intrinsic.list[[d]]
  
  for(i in seq_len(nrow(trt_matrix))){
    
    pH <- trt_matrix[i,1]
    N  <- trt_matrix[i,2]
    P  <- trt_matrix[i,3]
    
    xx <- data.frame(
      
      intrinsic =
        coef_mat[,1] +
        coef_mat[,2]*pH +
        coef_mat[,3]*N +
        coef_mat[,4]*P,
      
      pH = pH,
      N_amount = N,
      P = P,
      sp = species_names,
      
      stringsAsFactors = FALSE
      
    )
    
    intrinsic_draw[[i]] <- xx
    
  }
  
  intrinsic_modify[[d]] <- intrinsic_draw
  
  if(d %% 50 == 0)
    cat("Finished posterior draw", d, "\n")
}
saveRDS(
  intrinsic_modify,
  "brm_ricker_log_pH_N_amount_P/intrinsic_posterior_pHlm_1000.RDS"
)


alpha_modify <- readRDS("brm_ricker_log_pH_N_amount_P/alpha_matrix_posterior_pHlm1000.RDS")
intrinsic_modify <- readRDS("brm_ricker_log_pH_N_amount_P/intrinsic_posterior_pHlm_1000.RDS")
lotka_volterra <- function(N, r, K, A, times, formalism) {
  if (formalism == "r") {
    # list of parameters
    pars <- list(r = r, A = A)
    # function that returns rate of change
    model <- function(t, N, pars) {
      dN_dt <- N * (pars$r + c(pars$A %*% log(N +1)))
      return(list(dN_dt))
    }
    # numerical integration
    out <- ode(y = N, times = times, func = model, parms = pars)
  }
  return(out)
}
lv_pruning <- function(N, r, K, A, times, formalism, extinct_tol = 0.00000001) {
  out <- lotka_volterra(N, r, K, A, times, formalism)
  eq <- out[nrow(out)-1, -1]
  which_surv_sp <- as.numeric(which(eq > extinct_tol))
  return(paste(which_surv_sp, collapse = "_"))
}
times <- seq(0, 50, 0.01)
formalism <- "r"
df_all <- list()

for(env in seq_len(nrow(trt_matrix))){
  # env = 1
  cat("Environment", env, "\n")
  
  surv_sp <- vector("list", length(alpha_modify))
  
  r_mat <- matrix(
    NA,
    nrow = length(alpha_modify),
    ncol = length(sp_all)
  )
  
  for(draw in seq_along(alpha_modify)){
    # draw  = 1
    A <- alpha_modify[[draw]][[env]]
    
    r <- intrinsic_modify[[draw]][[env]]
    
    r_mat[draw, ] <- r$intrinsic
    
    surv_sp[[draw]] <-
      # library(tidyr)
      # library(ggplot2)
      #  out <- lotka_volterra(N, r, K, -abs(A), times, formalism)
       # out_df <- as.data.frame(out)
      # 将宽数据转换为长数据：保留 time 列，其余列堆叠为 species 和 abundance
      # out_long <- out_df %>%  pivot_longer(cols = -time, names_to = "species", values_to = "abundance")
    
    # 绘制所有物种的时间轨迹（使用颜色区分）
    # ggplot(out_long, aes(x = time, y = log(abundance), color = species)) +
    #   geom_line() +
    #   labs(x = "时间", y = "丰度(log)", color = "物种") +
    #   theme_bw()
    lv_pruning(
        
        r = r_mat[draw, ],
        
        A = A,          ## 如果需要负号
        
        N = runif(33, 0,1),
        
        times = times,
        
        formalism = formalism,
        
        extinct_tol = 1e-6
        
      )
    
  }
  
  r_df <- as.data.frame(r_mat)
  
  names(r_df) <- sp_all
  curr_df <- r_df
  
  curr_df$environment <- env
  curr_df$pH <- trt_matrix[env,1]
  curr_df$N_amount <- trt_matrix[env,2]
  curr_df$P <- trt_matrix[env,3]
  
  curr_df$surv_sp <- unlist(surv_sp)
  
  write.csv(curr_df,paste("brm_ricker_log_pH_N_amount_P/",'pHlm_surv_sp_', 
                          trt_matrix[env,1],'_',trt_matrix[env,2],'_',trt_matrix[env,3],'.csv',sep = ''))
  
}

 pers_prob_all <- data.frame()
for (env in 1:nrow(trt_matrix)) {
  # env = 2
  comb_df <- read.csv(paste("brm_ricker_log_pH_N_amount_P/",'pHlm_surv_sp_', 
                            trt_matrix[env,1],'_',trt_matrix[env,2],'_',trt_matrix[env,3],'.csv',sep = ''))
  comb_df$surv_sp_new <- gsub("_", ",", comb_df$surv_sp)
  comb_df$surv_sp_label <- sapply(
    strsplit(comb_df$surv_sp_new, ","),
    function(x) paste0("sp", x, collapse = "_,")
  )
  comb_df2 <- subset(comb_df, !(comb_df$surv_sp_label == 'sp'))
  
  init_cond <- unique(comb_df2$environment)
  sp_counts <- tapply(comb_df2$surv_sp_label, comb_df2$environment,  table)
  comb_df3 <- data.frame(matrix(unlist(sp_counts[1]), nrow = 1, byrow = TRUE))
  names(comb_df3) <- names(sp_counts[[1]])
  comb_df3 <- comb_df3 / nrow(comb_df2)
  sp_list <- lapply(1:33, function(i) {
    
    pattern <- paste0("sp", i, "_")
    cols <- grep(pattern, names(comb_df3))
    if (length(cols) == 0) {
      matrix(0, nrow = nrow(comb_df3), ncol = 1)
    } else {
      comb_df3[, cols, drop = FALSE]
    }
  })
  
  sp_list[[33]] <- comb_df3[, grep("sp33", names(comb_df3))]
  row_sum <- sapply(sp_list, function(x)
    sum(as.matrix(x))
  )
  row_sum_df <- data.frame(row_sum)
  colnames(row_sum_df) <- 'pers_prob'
  row_sum_df$species <- sp_all
  row_sum_df$pH <- trt_matrix[env,1]
  row_sum_df$N_amount <- trt_matrix[env,2]
  row_sum_df$P <- trt_matrix[env,3]
  pers_prob_all <- rbind(pers_prob_all, row_sum_df)
}
write.csv(pers_prob_all,"brm_ricker_log_pH_N_amount_P/pers_prob_all_pHlm.csv")

pers_prob_all <- read.csv("brm_ricker_log_pH_N_amount_P/pers_prob_all_pHlm.csv")
colnames(pers_prob_all)[3] <- 'species_nodot'
pers_prob_all$plot <- paste(pers_prob_all$pH,pers_prob_all$N_amount, pers_prob_all$P, sep = '_')
occourance <- read.csv('occourance.csv')
occourance <- occourance %>%
  mutate(species_nodot = gsub("\\.", "", species))
pers_prob_all2 <- merge(pers_prob_all, occourance, by = c('pH', 'N_amount', 'P', 'species_nodot'), all.x = T)
ggplot(pers_prob_all2, aes(x = pers_prob , y = occourance_rate))+
  geom_point()+
  facet_wrap( ~ species)

ggplot(pers_prob_all2, aes(x = pers_prob , y = occourance_rate))+
  geom_point()


####  wzy less data  (back ) pHlm Spaak ########

alpha_modify <- readRDS("brm_ricker_log_pH_N_amount_P/alpha_matrix_posterior_pHlm1000.RDS")
intrinsic_modify <- readRDS("brm_ricker_log_pH_N_amount_P/intrinsic_posterior_pHlm_1000.RDS")
ricker_log_model <- function(N, mu, A) {
  mu + (A %*% log(N +1))
}
for(env in seq_len(nrow(trt_matrix))){
  # env = 1
  cat("Environment", env, "\n")
  
  surv_sp <- vector("list", length(alpha_modify))
  
  r_mat <- matrix(
    NA,
    nrow = length(alpha_modify),
    ncol = length(sp_all)
  )
  
  for(draw in seq_along(alpha_modify)){
    # draw  = 1
    A <- alpha_modify[[draw]][[env]]
    
    r <- intrinsic_modify[[draw]][[env]]
    
    mu <- r$intrinsic
    sp_in <- rownames(r)
    n_full = length(mu)
    
    full_try_ricker_log_CK = tryCatch({
      pars_up = NFD_model_upgrade(
        f = ricker_log_model,
        n_spec = n_full,
        args = list(mu, A),
        dN_dt = 1e-6,
        equi_time = seq(100000),
        plot = T
      )
      
      data.frame(
        trt = 'CK',
        model = 'ricker_log', 
        sp  = sp_in,
        ND  = pars_up$ND,
        FD  = pars_up$FD,
        persist = ifelse(pars_up$ND > pars_up$FD, 1, 0),
        n_spec_used = n_full,
        full_community = TRUE
      )
      
    }, error = function(e) NULL)
    
    
  }
  
  r_df <- as.data.frame(r_mat)
  
  names(r_df) <- sp_all
  curr_df <- r_df
  
  curr_df$environment <- env
  curr_df$pH <- trt_matrix[env,1]
  curr_df$N_amount <- trt_matrix[env,2]
  curr_df$P <- trt_matrix[env,3]
  
  curr_df$surv_sp <- unlist(surv_sp)
  
  write.csv(curr_df,paste("brm_ricker_log_pH_N_amount_P/",'pHlm_surv_sp_', 
                          trt_matrix[env,1],'_',trt_matrix[env,2],'_',trt_matrix[env,3],'.csv',sep = ''))
  
}

pers_prob_all <- data.frame()
for (env in 1:nrow(trt_matrix)) {
  # env = 2
  comb_df <- read.csv(paste("brm_ricker_log_pH_N_amount_P/",'pHlm_surv_sp_', 
                            trt_matrix[env,1],'_',trt_matrix[env,2],'_',trt_matrix[env,3],'.csv',sep = ''))
  comb_df$surv_sp_new <- gsub("_", ",", comb_df$surv_sp)
  comb_df$surv_sp_label <- sapply(
    strsplit(comb_df$surv_sp_new, ","),
    function(x) paste0("sp", x, collapse = "_,")
  )
  comb_df2 <- subset(comb_df, !(comb_df$surv_sp_label == 'sp'))
  
  init_cond <- unique(comb_df2$environment)
  sp_counts <- tapply(comb_df2$surv_sp_label, comb_df2$environment,  table)
  comb_df3 <- data.frame(matrix(unlist(sp_counts[1]), nrow = 1, byrow = TRUE))
  names(comb_df3) <- names(sp_counts[[1]])
  comb_df3 <- comb_df3 / nrow(comb_df2)
  sp_list <- lapply(1:33, function(i) {
    
    pattern <- paste0("sp", i, "_")
    cols <- grep(pattern, names(comb_df3))
    if (length(cols) == 0) {
      matrix(0, nrow = nrow(comb_df3), ncol = 1)
    } else {
      comb_df3[, cols, drop = FALSE]
    }
  })
  
  sp_list[[33]] <- comb_df3[, grep("sp33", names(comb_df3))]
  row_sum <- sapply(sp_list, function(x)
    sum(as.matrix(x))
  )
  row_sum_df <- data.frame(row_sum)
  colnames(row_sum_df) <- 'pers_prob'
  row_sum_df$species <- sp_all
  row_sum_df$pH <- trt_matrix[env,1]
  row_sum_df$N_amount <- trt_matrix[env,2]
  row_sum_df$P <- trt_matrix[env,3]
  pers_prob_all <- rbind(pers_prob_all, row_sum_df)
}
write.csv(pers_prob_all,"brm_ricker_log_pH_N_amount_P/pers_prob_all_pHlm.csv")

pers_prob_all <- read.csv("brm_ricker_log_pH_N_amount_P/pers_prob_all_pHlm.csv")
colnames(pers_prob_all)[3] <- 'species_nodot'
pers_prob_all$plot <- paste(pers_prob_all$pH,pers_prob_all$N_amount, pers_prob_all$P, sep = '_')
occourance <- read.csv('occourance.csv')
occourance <- occourance %>%
  mutate(species_nodot = gsub("\\.", "", species))
pers_prob_all2 <- merge(pers_prob_all, occourance, by = c('pH', 'N_amount', 'P', 'species_nodot'), all.x = T)
ggplot(pers_prob_all2, aes(x = pers_prob , y = occourance_rate))+
  geom_point()+
  facet_wrap( ~ species)

ggplot(pers_prob_all2, aes(x = pers_prob , y = occourance_rate))+
  geom_point()



####  wzy less data  (back ) phnl7 ####
pchange.all$pH_nl <- (pchange.all$pH - 7)^2

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH_nl + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl7_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')

result_stan <- readRDS("brm_ricker_log_pH_N_amount_P/result_pH_N_amount_P_pHnl7_unlimite_lesswzy_back_fit.RDS")
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')

inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")
#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-7)^2+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')


intrinsic_modify2 <- merge(intrinsic_modify, combined_df5_long, by = c('sp','pH','N_amount','P'))
intrinsic_modify2$lg_bio_sum <- log10(intrinsic_modify2$bio_sum)
intrinsic_modify2[intrinsic_modify2 == -Inf] <- 0
intrinsic_modify3 <- subset(intrinsic_modify2, intrinsic_modify2$N_amount == 0 & intrinsic_modify2$P == 0)
p <- ggplot(intrinsic_modify3, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp)
p1 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ sp)
p2 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ pH)
p3 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ sp)
p4 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ pH)
p5 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()
p6 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()
alpha_matrix_pH_N_amount_P_lme <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/ricker_log_pH_N_amount_P/RICKER_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P.RDS")
alpha_matrix_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_matrix_pH_N_amount_P_lme[[8]])

plot(intrinsic_pH_N_amount_P_unlimite_lessyq $intrinsic,intrinsic_pH_N_amount_P_unlimite_lesswzy $intrinsic )
hist(intrinsic_pH_N_amount_P_unlimite_lessyq $intrinsic, breaks = 1000)
hist(intrinsic_pH_N_amount_P_unlimite_lesswzy $intrinsic, breaks = 1000)


####  wzy less data  (back ) phnl7  posterior draws ####
library(posterior)
library(stringr)
result_stan <- readRDS("brm_ricker_log_pH_N_amount_P/result_pH_N_amount_P_pHnl7_unlimite_lesswzy_back_fit.RDS")

set.seed(1234)

n_draws <- 1000
n_sp <- length(sp_all)


# 每个元素保存一个 focal species 的 1000 个 posterior samples
posterior_samples <- vector("list", n_sp)
names(posterior_samples) <- sp_all
for (i in seq_along(sp_all)) {
  # i = 1
  sp <- sp_all[i]
  
  # 提取 posterior draws
  post <- posterior::as_draws_matrix(result_stan[[sp]])
  n_post <- nrow(post)
  # 如果 posterior draws > 1000，则无放回抽取
  # 如果不足 1000，则有放回抽取
  sample_id <- sample(
    seq_len(n_post),
    size = n_draws,
    replace = n_post < n_draws
  )
  
  post <- post[sample_id, , drop = FALSE]
  
 
  posterior_samples[[sp]] <- post
}

inter_array <- array(
  NA_real_,
  dim = c(n_draws, n_sp, n_sp),
  dimnames = list(
    paste0("draw_", 1:n_draws),
    sp_all,
    sp_all
  )
)

pH_array <- array(
  NA_real_,
  dim = c(n_draws, n_sp, n_sp),
  dimnames = list(
    paste0("draw_", 1:n_draws),
    sp_all,
    sp_all
  )
)

N_amount_array <- array(
  NA_real_,
  dim = c(n_draws, n_sp, n_sp),
  dimnames = list(
    paste0("draw_", 1:n_draws),
    sp_all,
    sp_all
  )
)

P_array <- array(
  NA_real_,
  dim = c(n_draws, n_sp, n_sp),
  dimnames = list(
    paste0("draw_", 1:n_draws),
    sp_all,
    sp_all
  )
)



for (i in seq_along(sp_all)) {
  
  sp <- sp_all[i]
  
  post <- posterior_samples[[sp]]
  
  # interaction coefficients
  interaction_names <- paste0(
    "b_",
    sp_all,
    "_log_nozero_present_regu"
  )
  
  # pH modification of interactions
  pH_names <- paste0(
    "b_",
    sp_all,
    "_log_pH_regu"
  )
  
  # N modification of interactions
  N_names <- paste0(
    "b_",
    sp_all,
    "_log_N_regu"
  )
  
  # P modification of interactions
  P_names <- paste0(
    "b_",
    sp_all,
    "_log_P_regu"
  )
  
  # focal species i 的整行 interaction coefficients
  inter_array[, i, ] <-
    as.matrix(post[, interaction_names, drop = FALSE])
  
  pH_array[, i, ] <-
    as.matrix(post[, pH_names, drop = FALSE])
  
  N_amount_array[, i, ] <-
    as.matrix(post[, N_names, drop = FALSE])
  
  P_array[, i, ] <-
    as.matrix(post[, P_names, drop = FALSE])
  
  

  intrinsic_draws[, i] <-
    post[, "b_Intercept"]
  
  pH_nl_draws[, i] <-
    post[, "b_pH_nl"]
  
  intrinsic_N_draws[, i] <-
    post[, "b_N_amount"]
  
  intrinsic_P_draws[, i] <-
    post[, "b_P"]
}

alpha_modify <- vector("list", n_draws)

names(alpha_modify) <- paste0("draw_", 1:n_draws)

for (d in seq_len(n_draws)) {
  
  alpha_modify[[d]] <- vector(
    "list",
    length(Simulate_trt)
  )
  
  names(alpha_modify[[d]]) <- Simulate_trt
  
  for (e in seq_along(Simulate_trt)) {
    
    trt_vector <- as.numeric(
      str_split(Simulate_trt[e], "_")[[1]]
    )
    
    pH_value <- trt_vector[1]
    N_value  <- trt_vector[2]
    P_value  <- trt_vector[3]
    
   
    A <- inter_array[d, , ] +
      pH_array[d, , ] * pH_value +
      N_amount_array[d, , ] * N_value +
      P_array[d, , ] * P_value
    
    A <- matrix(
      A,
      nrow = n_sp,
      ncol = n_sp,
      dimnames = list(
        sp_all,
        sp_all
      )
    )
    
    alpha_modify[[d]][[e]] <- A
  }
}

intrinsic_modify <- vector("list", n_draws)

names(intrinsic_modify) <- paste0(
  "draw_", 1:n_draws
)

for (d in seq_len(n_draws)) {
  
  intrinsic_modify[[d]] <- vector(
    "list",
    length(Simulate_trt)
  )
  
  names(intrinsic_modify[[d]]) <- Simulate_trt
  
  for (e in seq_along(Simulate_trt)) {
    
    trt_vector <- as.numeric(
      str_split(Simulate_trt[e], "_")[[1]]
    )
    
    pH_value <- trt_vector[1]
    N_value  <- trt_vector[2]
    P_value  <- trt_vector[3]
    
    
    r_value <-
      intrinsic_draws[d, ] +
      pH_nl_draws[d, ] * (pH_value - 7)^2 +
      intrinsic_N_draws[d, ] * N_value +
      intrinsic_P_draws[d, ] * P_value
    
    r_df <- data.frame(
      intrinsic = as.numeric(r_value),
      pH = pH_value,
      N_amount = N_value,
      P = P_value,
      sp = sp_all,
      row.names = sp_all
    )
    
    intrinsic_modify[[d]][[e]] <- r_df
  }
}


n_draws <- length(intrinsic_modify)
env_names <- names(intrinsic_modify[[1]])

r_summary <- vector("list", length(env_names))
names(r_summary) <- env_names

for (env in env_names) {
  

  r_mat <- do.call(
    rbind,
    lapply(intrinsic_modify, function(x) {
      x[[env]]$intrinsic
    })
  )
  
  colnames(r_mat) <- sp_all
  
 
  r_summary[[env]] <- data.frame(
    sp = sp_all,
    r_mean = colMeans(r_mat, na.rm = TRUE),
    r_sd = apply(r_mat, 2, sd, na.rm = TRUE),
    r_negative_n = colSums(r_mat < 0, na.rm = TRUE),
    r_negative_prop = colMeans(r_mat < 0, na.rm = TRUE)
  )
}

r_summary_df <- do.call(
  rbind,
  lapply(names(r_summary), function(env) {
    
    dat <- r_summary[[env]]
    
    trt_vector <- as.numeric(
      str_split(env, "_")[[1]]
    )
    
    dat$pH <- trt_vector[1]
    dat$N_amount <- trt_vector[2]
    dat$P <- trt_vector[3]
    dat$env <- env
    
    dat
  })
)

rownames(r_summary_df) <- NULL

# intrinsic_modify_mean <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')
# plot(intrinsic_modify_mean$intrinsic, r_summary_df$r_mean)

alpha_summary <- vector("list", length(env_names))
names(alpha_summary) <- env_names

for (env in env_names) {
  
  A_array <- array(
    NA_real_,
    dim = c(
      n_draws,
      length(sp_all),
      length(sp_all)
    ),
    dimnames = list(
      paste0("draw_", 1:n_draws),
      sp_all,
      sp_all
    )
  )
  
  for (d in seq_len(n_draws)) {
    
    A_array[d, , ] <- alpha_modify[[d]][[env]]
    
  }
  
  
  A_mean <- apply(
    A_array,
    c(2, 3),
    mean,
    na.rm = TRUE
  )
  
 
  A_sd <- apply(
    A_array,
    c(2, 3),
    sd,
    na.rm = TRUE
  )
  
  dimnames(A_mean) <- list(sp_all, sp_all)
  dimnames(A_sd) <- list(sp_all, sp_all)
  
  alpha_summary[[env]] <- list(
    mean = A_mean,
    sd = A_sd
  )
}
alpha_modify_mean <- readRDS('brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')
plot(alpha_modify_mean[[1]], alpha_summary[[1]][[1]])
saveRDS(alpha_summary,'brm_ricker_log_pH_N_amount_P\\alpha_posterior_summary_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')
saveRDS(alpha_modify,'brm_ricker_log_pH_N_amount_P\\alpha_posterior_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')

saveRDS(r_summary_df,'brm_ricker_log_pH_N_amount_P\\intrinsic_posterior_summary_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')
saveRDS(intrinsic_modify,'brm_ricker_log_pH_N_amount_P\\intrinsic_posterior_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')


####  wzy less data  (back ) phnl7 structural-forecasting ########
pchange.all$pH_nl <- (pchange.all$pH - 7)^2
for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_stan <- list()
result_stan <- readRDS('brm_ricker_log_pH_N_amount_P/result_pH_N_amount_P_pHnl7_unlimite_lesswzy_back_fit.RDS')
options(mc.cores = 4)  # 或你想用的核心数

library(future.apply)
library(posterior)
draw_list <- lapply(result_stan, function(fit){
  as.matrix(as_draws_df(fit))
})
set.seed(123)

x <- sample(
  1:nrow(draw_list[[1]]),
  1000,
  replace = FALSE
)
library(parallel)

plan(multisession, workers = 3)
posterior_result <-
  future_lapply(
    seq_along(x),
    function(d){
      
      inter.mat <- matrix(NA_real_, length(sp_all), length(sp_all))
      pH.mat <- matrix(NA_real_, length(sp_all), length(sp_all))
      N_amount.mat <- matrix(NA_real_, length(sp_all), length(sp_all))
      P.mat <- matrix(NA_real_, length(sp_all), length(sp_all))
      intrinsic.mat <- matrix(NA_real_, length(sp_all), 4)
      
      for(i in seq_along(sp_all)){
        
        cc <- draw_list[[i]][x[d], ]
        
        inter.mat[i, ] <- cc[2:34]
        pH.mat[i, ] <- cc[35:67]
        N_amount.mat[i, ] <- cc[68:100]
        P.mat[i, ] <- cc[101:133]
        intrinsic.mat[i, ] <- cc[c(1,134,135,136)]
        
      }
      
      rownames(inter.mat) <- sp_all
      colnames(inter.mat) <- sp_all
      
      rownames(pH.mat) <- sp_all
      colnames(pH.mat) <- sp_all
      
      rownames(N_amount.mat) <- sp_all
      colnames(N_amount.mat) <- sp_all
      
      rownames(P.mat) <- sp_all
      colnames(P.mat) <- sp_all
      
      rownames(intrinsic.mat) <- sp_all
      colnames(intrinsic.mat) <- c(
        "Intrinsic",
        "pH",
        "N_amount",
        "P"
      )
      
      list(
        inter = inter.mat,
        pH = pH.mat,
        N = N_amount.mat,
        P = P.mat,
        intrinsic = intrinsic.mat
      )
      
    },
    future.seed = TRUE
  )
inter.list <- lapply(posterior_result, `[[`, "inter")
pH.list <- lapply(posterior_result, `[[`, "pH")
N_amount.list <- lapply(posterior_result, `[[`, "N")
P.list <- lapply(posterior_result, `[[`, "P")
intrinsic.list <- lapply(posterior_result, `[[`, "intrinsic")


library(stringr)

Simulate_trt <- sort(unique(
  paste(phdata$pH,
        phdata$N_amount,
        phdata$P,
        sep = "_")
))

species_names <- colnames(combined_df3)[4:ncol(combined_df3)]

alpha_modify <- vector("list", length(inter.list))

for(d in seq_along(inter.list)){
  
  alpha_draw <- vector("list", length(Simulate_trt))
  
  inter.mat <- inter.list[[d]]
  pH.mat <- pH.list[[d]]
  N_amount.mat <- N_amount.list[[d]]
  P.mat <- P.list[[d]]
  
  for(i in seq_along(Simulate_trt)){
    
    trt_vector <- as.numeric(
      str_split(Simulate_trt[i], "_")[[1]]
    )
    
    alpha <- inter.mat +
      pH.mat * trt_vector[1] +
      N_amount.mat * trt_vector[2] +
      P.mat * trt_vector[3]
    
    rownames(alpha) <- species_names
    colnames(alpha) <- species_names
    
    alpha_draw[[i]] <- alpha
  }
  
  alpha_modify[[d]] <- alpha_draw
  
  if(d %% 50 == 0)
    cat("Finished posterior draw", d, "\n")
}

saveRDS(
  alpha_modify,
  "brm_ricker_log_pH_N_amount_P/alpha_matrix_posterior_pHnl7_1000.RDS"
)
trt_matrix <- do.call(
  rbind,
  strsplit(Simulate_trt, "_", fixed = TRUE)
)

trt_matrix <- apply(trt_matrix, 2, as.numeric)

intrinsic_modify <- vector("list", length(intrinsic.list))

for(d in seq_along(intrinsic.list)){
  
  intrinsic_draw <- vector("list", nrow(trt_matrix))
  
  coef_mat <- intrinsic.list[[d]]
  
  for(i in seq_len(nrow(trt_matrix))){
    
    pH <- trt_matrix[i,1]
    N  <- trt_matrix[i,2]
    P  <- trt_matrix[i,3]
    
    xx <- data.frame(
      
      intrinsic =
        coef_mat[,1] +
        coef_mat[,2]*(pH-7)^2 +
        coef_mat[,3]*N +
        coef_mat[,4]*P,
      
      pH = pH,
      N_amount = N,
      P = P,
      sp = species_names,
      
      stringsAsFactors = FALSE
      
    )
    
    intrinsic_draw[[i]] <- xx
    
  }
  
  intrinsic_modify[[d]] <- intrinsic_draw
  
  if(d %% 50 == 0)
    cat("Finished posterior draw", d, "\n")
}
saveRDS(
  intrinsic_modify,
  "brm_ricker_log_pH_N_amount_P/intrinsic_posterior_pHnl7_1000.RDS"
)
lotka_volterra <- function(N, r, K, A, times, formalism) {
  if (formalism == "r") {
    # list of parameters
    pars <- list(r = r, A = A)
    # function that returns rate of change
    model <- function(t, N, pars) {
      dN_dt <- N * (pars$r + c(pars$A %*% log(N +1)))
      return(list(dN_dt))
    }
    # numerical integration
    out <- ode(y = N, times = times, func = model, parms = pars)
  }
  return(out)
}
lv_pruning <- function(N, r, K, A, times, formalism, extinct_tol = 0.00000001) {
  out <- lotka_volterra(N, r, K, A, times, formalism)
  eq <- out[nrow(out)-1, -1]
  which_surv_sp <- as.numeric(which(eq > extinct_tol))
  return(paste(which_surv_sp, collapse = "_"))
}
times <- seq(0, 50, 0.01)
formalism <- "r"
df_all <- list()

for(env in seq_len(nrow(trt_matrix))){
  
  cat("Environment", env, "\n")
  
  surv_sp <- vector("list", length(alpha_modify))
  
  r_mat <- matrix(
    NA,
    nrow = length(alpha_modify),
    ncol = length(sp_all)
  )
  
  for(draw in seq_along(alpha_modify)){
    # draw  = 1
    A <- alpha_modify[[draw]][[env]]
    
    r <- intrinsic_modify[[draw]][[env]]
    
    r_mat[draw, ] <- r$intrinsic
    
    surv_sp[[draw]] <-
      
      lv_pruning(
        
        r = r_mat[draw, ],
        
        A = A,          ## 如果需要负号
        
        N = runif(33, 0,1),
        
        times = times,
        
        formalism = formalism,
        
        extinct_tol = 1e-6
        
      )
    
  }
  
  r_df <- as.data.frame(r_mat)
  
  names(r_df) <- sp_all
  curr_df <- r_df
  
  curr_df$environment <- env
  curr_df$pH <- trt_matrix[env,1]
  curr_df$N_amount <- trt_matrix[env,2]
  curr_df$P <- trt_matrix[env,3]
  
  curr_df$surv_sp <- unlist(surv_sp)
  
  write.csv(curr_df,paste("brm_ricker_log_pH_N_amount_P/",'surv_sp_', 
                          trt_matrix[env,1],'_',trt_matrix[env,2],'_',trt_matrix[env,3],'.csv',sep = ''))
  
}

pers_prob_all <- data.frame()
for (env in 1:nrow(trt_matrix)) {
  # env = 2
  comb_df <- read.csv(paste("brm_ricker_log_pH_N_amount_P/",'surv_sp_', 
     trt_matrix[env,1],'_',trt_matrix[env,2],'_',trt_matrix[env,3],'.csv',sep = ''))
  comb_df$surv_sp_new <- gsub("_", ",", comb_df$surv_sp)
  comb_df$surv_sp_label <- sapply(
    strsplit(comb_df$surv_sp_new, ","),
    function(x) paste0("sp", x, collapse = "_,")
  )
  comb_df2 <- subset(comb_df, !(comb_df$surv_sp_label == 'sp'))
  
  init_cond <- unique(comb_df2$environment)
  sp_counts <- tapply(comb_df2$surv_sp_label, comb_df2$environment,  table)
  comb_df3 <- data.frame(matrix(unlist(sp_counts[1]), nrow = 1, byrow = TRUE))
  names(comb_df3) <- names(sp_counts[[1]])
  comb_df3 <- comb_df3 / nrow(comb_df2)
  sp_list <- lapply(1:33, function(i) {
    
    pattern <- paste0("sp", i, "_")
    cols <- grep(pattern, names(comb_df3))
    if (length(cols) == 0) {
      matrix(0, nrow = nrow(comb_df3), ncol = 1)
    } else {
      comb_df3[, cols, drop = FALSE]
    }
  })
  
  sp_list[[33]] <- comb_df3[, grep("sp33", names(comb_df3))]
  row_sum <- sapply(sp_list, function(x)
    sum(as.matrix(x))
  )
  row_sum_df <- data.frame(row_sum)
  colnames(row_sum_df) <- 'pers_prob'
  row_sum_df$species <- sp_all
  row_sum_df$pH <- trt_matrix[env,1]
  row_sum_df$N_amount <- trt_matrix[env,2]
  row_sum_df$P <- trt_matrix[env,3]
  pers_prob_all <- rbind(pers_prob_all, row_sum_df)
}
write.csv(pers_prob_all,"brm_ricker_log_pH_N_amount_P/pers_prob_all.csv")

pers_prob_all <- read.csv("brm_ricker_log_pH_N_amount_P/pers_prob_all.csv")
colnames(pers_prob_all)[3] <- 'species_nodot'
pers_prob_all$plot <- paste(pers_prob_all$pH,pers_prob_all$N_amount, pers_prob_all$P, sep = '_')
occourance <- read.csv('occourance.csv')
occourance <- occourance %>%
  mutate(species_nodot = gsub("\\.", "", species))
pers_prob_all2 <- merge(pers_prob_all, occourance, by = c('pH', 'N_amount', 'P', 'species_nodot'), all.x = T)
ggplot(pers_prob_all2, aes(x = pers_prob , y = occourance_rate))+
  geom_point()+
  facet_wrap( ~ species)

ggplot(pers_prob_all2, aes(x = pers_prob , y = occourance_rate))+
  geom_point()+
  facet_wrap( ~ plot)

####  wzy less data  (back ) phnl6.5 ####
pchange.all$pH_nl <- (pchange.all$pH - 6.5)^2

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH_nl + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl6.5_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl6.5_unlimite_lesswzy_back.RDS')
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl6.5_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")
#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl6.5_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-6)^2+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl6.5_unlimite_lesswzy_back.RDS')



####  wzy less data  (back ) phnl6 ####
pchange.all$pH_nl <- (pchange.all$pH - 6)^2

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH_nl + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl6_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl6_unlimite_lesswzy_back.RDS')
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl6_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")
#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl6_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-6)^2+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl6_unlimite_lesswzy_back.RDS')

intrinsic_modify2 <- merge(intrinsic_modify, combined_df5_long, by = c('sp','pH','N_amount','P'))
intrinsic_modify2$lg_bio_sum <- log10(intrinsic_modify2$bio_sum)
intrinsic_modify2[intrinsic_modify2 == -Inf] <- 0
intrinsic_modify3 <- subset(intrinsic_modify2, intrinsic_modify2$N_amount == 0 & intrinsic_modify2$P == 0)
p <- ggplot(intrinsic_modify3, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp)
p1 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ sp)
p2 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()+
  facet_wrap( ~ pH)
p3 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ sp)
p4 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()+
  facet_wrap( ~ pH)
p5 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = lg_bio_sum))+
  geom_point()
p6 <- ggplot(intrinsic_modify2, aes(x = intrinsic, y = no_zero_count))+
  geom_point()
alpha_matrix_pH_N_amount_P_lme <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/ricker_log_pH_N_amount_P/RICKER_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P.RDS")
alpha_matrix_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite[[8]],
     alpha_matrix_pH_N_amount_P_lme[[8]])

plot(intrinsic_pH_N_amount_P_unlimite_lessyq $intrinsic,intrinsic_pH_N_amount_P_unlimite_lesswzy $intrinsic )
hist(intrinsic_pH_N_amount_P_unlimite_lessyq $intrinsic, breaks = 1000)
hist(intrinsic_pH_N_amount_P_unlimite_lesswzy $intrinsic, breaks = 1000)


####  wzy less data  (back ) phnl5.5 ####
pchange.all$pH_nl <- (pchange.all$pH - 5.5)^2

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH_nl + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl5.5_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl5.5_unlimite_lesswzy_back.RDS')
loo(result_stan[[sp]] )
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl5.5_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")
#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl5.5_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-6)^2+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl5.5_unlimite_lesswzy_back.RDS')



####  wzy less data  (back ) phnl5 ####
pchange.all$pH_nl <- (pchange.all$pH - 5)^2

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH_nl + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl5_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl5_unlimite_lesswzy_back.RDS')
loo(result_stan[[sp]] )
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl5_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")
#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl5_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-6)^2+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl5_unlimite_lesswzy_back.RDS')




####  wzy less data  (back ) phnl7.5 ####
pchange.all$pH_nl <- (pchange.all$pH - 7.5)^2

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH_nl + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl7.5_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl7.5_unlimite_lesswzy_back.RDS')
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl7.5_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")
#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl7.5_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-6)^2+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl7.5_unlimite_lesswzy_back.RDS')



####  wzy less data  (back ) phnl8 ####
pchange.all$pH_nl <- (pchange.all$pH - 8)^2

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH_nl + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl8_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl8_unlimite_lesswzy_back.RDS')
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl8_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")
#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl8_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-6)^2+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl8_unlimite_lesswzy_back.RDS')




####  wzy less data  (back ) phnl 按照物种生物量所在最大的pH设置顶点 ####
# pchange.all$pH_nl <- (pchange.all$pH - 8)^2
pH_maxbiomass <- read.csv('pH_maxbiomass.csv')
pH_maxbiomass$species
row.names(pH_maxbiomass) <-  gsub("\\.", "", pH_maxbiomass$species)
for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  pchange.all_sp$pH_nl <- pH_maxbiomass[sp, 'pH']
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH_nl + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl_maxbiomass_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl_maxbiomass_unlimite_lesswzy_back.RDS')
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl_maxbiomass_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")
#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl_maxbiomass_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*(trt_vector[1]-pH_maxbiomass[row.names(intrinsic.pH_N_amount_P)[j], 'pH'])^2 
    + intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl_maxbiomass_unlimite_lesswzy_back.RDS')

ggplot(intrinsic_modify, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp, scales = 'free')
intrinsic_modify2 <-readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')
ggplot(intrinsic_modify2, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp, scales = 'free')

intrinsic_modify3 <-readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')
ggplot(intrinsic_modify3, aes(x = pH, y = intrinsic))+
  geom_point()+
  facet_wrap( ~ sp, scales = 'free')
intrinsic_pHlm_N_amount_P_unlimite_lesswzy_back.RDS
####  wzy less data  (back ) phnl_auto ####

for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in 1:length(sp_all)) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp_all[sp], "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp_all[sp], "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(
      sp_all[sp], "_delta1 ~ ",
      rhs_base, " + ",
      rhs_pH, " + ",
      rhs_N, " + ",
      rhs_P,
      " + pH + I(pH^2) + N_amount + P"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp_all[sp]]] <- bayes_fit_log_ricker
  result_w[[sp_all[sp]]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl_auto_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl_auto_unlimite_lesswzy_back.RDS')


result_stan <- readRDS("brm_ricker_log_pH_N_amount_P/result_pH_N_amount_P_pHnl_auto_unlimite_lesswzy_back_fit.RDS")
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl_auto_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 5) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136, 137),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH","pH2", 'N_amount','P')
# write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
# write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")

#Simulate r values of pH_N_amount_P
Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_pHnl_auto_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <-
      intrinsic.pH_N_amount_P[j,"Intrinsic"] +
      intrinsic.pH_N_amount_P[j,"pH"]*trt_vector[1] +
      intrinsic.pH_N_amount_P[j,"pH2"]*trt_vector[1]^2 +
      intrinsic.pH_N_amount_P[j,"N_amount"]*trt_vector[2] +
      intrinsic.pH_N_amount_P[j,"P"]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl_auto_unlimite_lesswzy_back.RDS')
intrinsic_modify_1 <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl_unlimite_lesswzy_back.RDS')
plot(intrinsic_modify_1$intrinsic, intrinsic_modify$intrinsic)




optimum_pH <- data.frame(
  sp = sp_all,
  optimum_pH = NA
)

for(i in seq_along(sp_all)){
  
  b1 <- intrinsic.pH_N_amount_P[i,"pH"]
  
  b2 <- intrinsic.pH_N_amount_P[i,"pH2"]
  
  optimum_pH$optimum_pH[i] <- -b1/(2*b2)
  
}
write.csv(
  optimum_pH,
  "brm_ricker_log_pH_N_amount_P/optimum_pH.csv",
  row.names = FALSE
)






###### 生物量求和再拟合 sum year biomass  wzy less data  (back )pHlm   ######
all0_abcd_sp_withfym = readRDS("all0_abcd_sp_withfym.RDS")
phdata = read.csv('01data2.csv')

phdata$plot[phdata$plot == '18_2_r'] = '18_2'
head(all0_abcd_sp_withfym)
combined_df = dplyr::bind_rows(all0_abcd_sp_withfym)
combined_df[is.na(combined_df)] = 0
combined_df = combined_df[,-c(4,5)]
combined_df <- combined_df %>%
  group_by(plot, year) %>%
  summarise(across(-rep, sum, na.rm = TRUE), .groups = "drop")
combined_df$rep <- 1
# 3. 调整列顺序：plot, year, rep, 其余列
combined_df <- combined_df[, c("plot", "year", "rep", 
                                 setdiff(names(combined_df), c("plot", "year", "rep")))]

nozero_counts = (colSums(combined_df != 0, na.rm = TRUE))
high_count_cols = names(nozero_counts[nozero_counts > 200])
low_count_cols = names(nozero_counts[nozero_counts < 200])

# 从原数据框中保留这些列
filtered_df = combined_df[, high_count_cols]
Rest = apply(combined_df[,4:ncol(combined_df)][, match(low_count_cols, names(combined_df[,4:ncol(combined_df)]))], 1, sum,na.rm=T)
combined_df3 = cbind(filtered_df, Rest)

# 3. 调整列顺序：plot, year, rep, 其余列
sp_cols <- setdiff(
  colnames(combined_df3),
  c("plot", "year", "rep")
)
sp_present_df <- combined_df3 %>%
  dplyr::group_by(plot) %>%
  dplyr::summarise(
    across(
      all_of(sp_cols),
      ~ as.integer(any(.x > 0, na.rm = TRUE))
    ),
    .groups = "drop"
  )
colnames(sp_present_df)[2:ncol(sp_present_df)] <- paste0(colnames(sp_present_df)[2:ncol(sp_present_df)], '_present')
colnames(sp_present_df) <- gsub("\\.", "", colnames(sp_present_df))

combined_df4 = merge(combined_df3, phdata[,c(2,4, 12,13)], by = 'plot', all.x = T)
# 创建pH区间
combined_df5 = combined_df4 %>%
  dplyr:: group_by(pH, N_amount, P) %>%
  dplyr:: summarise(across(4:(ncol(.)-3),  # 假设前3列是plot,year,rep，最后3列是pH, N_amount, P
                           list(
                             # biomass_sum = ~ sum(., na.rm = TRUE),
                             non_zero_count = ~ sum(. != 0, na.rm = TRUE),
                             zero_count = ~ sum(. == 0, na.rm = TRUE),
                             total_count = ~ sum(!is.na(.))
                             
                           ))) %>%
  ungroup()
combined_df_long <- combined_df5 %>%
  pivot_longer(
    cols      = ends_with("_count"),
    names_to  = c("species", ".value"),
    names_pattern = "(.*?)_(non_zero_count|zero_count|total_count)$"
  )
combined_df_long$occourance_rate <- combined_df_long$non_zero_count/combined_df_long$total_count
combined_df = combined_df3
pyear = split(combined_df, combined_df$year) #create a different dataset within a list for each year
pchange = list()

# This is to prepare the database in order to conduct the analyses where t+1/t (y axis) will be compared to t (x axis)
for(i in 1:(length(pyear) - 1)){
  # i = 1 
  xx = pyear[[i + 1]]
  names(xx) = paste(names(xx), "_delta", sep = "")
  pchange[[i]] = cbind(xx, pyear[[i]])
}

pchange.all = do.call("rbind", pchange)
pchange.all[,c(69:99)] = log((pchange.all[4:34]+0.01)/(pchange.all[38:68]+0.01))
colnames(pchange.all) <- gsub("\\.", "", colnames(pchange.all))
colnames(pchange.all[,c(38:68)])
sp_all <- colnames(pchange.all[, 38:68])
pchange.all[,c(100:130)] = log(pchange.all[38:68] + 1)
colnames(pchange.all)[100:130] <- paste0(colnames(pchange.all[,c(38:68)]), '_log')
pchange.all[,c(131:161)] = (pchange.all[4:34]+0.01)/(pchange.all[38:68]+0.01)
colnames(pchange.all)[131:161] <- paste0(colnames(pchange.all[,c(38:68)]), '_gro')
pchange.all[162:192] <- log(pchange.all[38:68] + 1.01)
colnames(pchange.all)[162:192] <- paste0(colnames(pchange.all[,c(38:68)]), '_log_nozero')
pchange.all = merge(pchange.all, phdata[,c(2,4, 12, 13)], by = 'plot', all.x = T)
pchange.all <- merge(pchange.all, sp_present_df, by = 'plot')
hist(pchange.all$Alopra_delta1)
plot((pchange.all$Alopra_log), (pchange.all$Alopra_delta1))
plot((pchange.all$Agrcap), (pchange.all$Agrcap_delta1), xlab = "Cover Poa_trivialis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Interspecific")
plot((pchange.all$Pimsax_log), (pchange.all$Pimsax_delta1), xlab = "Cover Poa_pratensis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Intraspecific")
plot((pchange.all$Agrcap_log), (pchange.all$Agrcap_delta1), xlab = "Cover Poa_trivialis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Interspecific")

#### fit
for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\31sumbio_result_pH_N_amount_P_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\31sumbio_result_pH_N_amount_P_unlimite_lesswzy_back.RDS')
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\31sumbio_result_pH_N_amount_P_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:32,'Estimate']
  pH.mat[i,] <- cc[33:63,'Estimate']
  N_amount.mat[i,] <- cc[64:94,'Estimate']
  P.mat[i,] <- cc[95:125,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 126, 127, 128),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')

Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\31sumbio_alpha_matrix_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*trt_vector[1]+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\31sumbio_intrinsic_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')

intrinsic_modify1 <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')
alpha_modify1 <- readRDS('brm_ricker_log_pH_N_amount_P\\alpha_matrix_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')
hist(intrinsic_modify$intrinsic)
hist(intrinsic_modify1$intrinsic)
hist(alpha_modify[[11]])
hist(alpha_modify1[[11]])
hist(alpha_modify[[51]])
hist(alpha_modify1[[51]])


###### 生物量求和再拟合 sum year biomass  wzy less data  (back )pHlm 33sp   ######
all0_abcd_sp_withfym = readRDS("all0_abcd_sp_withfym.RDS")
phdata = read.csv('01data2.csv')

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
combined_df3 <- combined_df3 %>%
  group_by(plot, year) %>%
  summarise(across(-rep, sum, na.rm = TRUE), .groups = "drop")
combined_df3$rep <- 1
# 3. 调整列顺序：plot, year, rep, 其余列
combined_df3 <- combined_df3[, c("plot", "year", "rep", 
                                 setdiff(names(combined_df3), c("plot", "year", "rep")))]
sp_cols <- setdiff(
  colnames(combined_df3),
  c("plot", "year", "rep")
)
sp_present_df <- combined_df3 %>%
  dplyr::group_by(plot) %>%
  dplyr::summarise(
    across(
      all_of(sp_cols),
      ~ as.integer(any(.x > 0, na.rm = TRUE))
    ),
    .groups = "drop"
  )
colnames(sp_present_df)[2:ncol(sp_present_df)] <- paste0(colnames(sp_present_df)[2:ncol(sp_present_df)], '_present')
colnames(sp_present_df) <- gsub("\\.", "", colnames(sp_present_df))

combined_df4 = merge(combined_df3, phdata[,c(2,4, 12,13)], by = 'plot', all.x = T)
# 创建pH区间
combined_df5 = combined_df4 %>%
  dplyr:: group_by(pH, N_amount, P) %>%
  dplyr:: summarise(across(4:(ncol(.)-3),  # 假设前3列是plot,year,rep，最后3列是pH, N_amount, P
                           list(
                             # biomass_sum = ~ sum(., na.rm = TRUE),
                             non_zero_count = ~ sum(. != 0, na.rm = TRUE),
                             zero_count = ~ sum(. == 0, na.rm = TRUE),
                             total_count = ~ sum(!is.na(.))
                             
                           ))) %>%
  ungroup()
combined_df_long <- combined_df5 %>%
  pivot_longer(
    cols      = ends_with("_count"),
    names_to  = c("species", ".value"),
    names_pattern = "(.*?)_(non_zero_count|zero_count|total_count)$"
  )
combined_df_long$occourance_rate <- combined_df_long$non_zero_count/combined_df_long$total_count
combined_df = combined_df3
pyear = split(combined_df, combined_df$year) #create a different dataset within a list for each year
pchange = list()

# This is to prepare the database in order to conduct the analyses where t+1/t (y axis) will be compared to t (x axis)
for(i in 1:(length(pyear) - 1)){
  # i = 1 
  xx = pyear[[i + 1]]
  names(xx) = paste(names(xx), "_delta", sep = "")
  pchange[[i]] = cbind(xx, pyear[[i]])
}

pchange.all = do.call("rbind", pchange)
pchange.all[,c(73:105)] = log((pchange.all[4:36]+0.01)/(pchange.all[40:72]+0.01))
colnames(pchange.all) <- gsub("\\.", "", colnames(pchange.all))
colnames(pchange.all[,c(40:72)])
sp_all <- colnames(pchange.all[, 40:72])
colnames(pchange.all[,c(73:105)])
pchange.all[,c(106:138)] = log(pchange.all[40:72] + 1)
colnames(pchange.all)[106:138] <- paste0(colnames(pchange.all[,c(40:72)]), '_log')
pchange.all[,c(139:171)] = (pchange.all[4:36]+0.01)/(pchange.all[40:72]+0.01)
colnames(pchange.all[,c(139:171)])
colnames(pchange.all)[139:171] <- paste0(colnames(pchange.all[,c(40:72)]), '_gro')
plot(log(pchange.all[,140]),pchange.all[,74])
pchange.all[172:204] <- log(pchange.all[40:72] + 1.01)
colnames(pchange.all[172:204] )
colnames(pchange.all)[172:204] <- paste0(colnames(pchange.all[,c(40:72)]), '_log_nozero')
pchange.all = merge(pchange.all, phdata[,c(2,4, 12, 13)], by = 'plot', all.x = T)
pchange.all <- merge(pchange.all, sp_present_df, by = 'plot')
hist(pchange.all$Alopra_delta1)
plot((pchange.all$Alopra_log), (pchange.all$Alopra_delta1))
plot((pchange.all$Agrcap), (pchange.all$Agrcap_delta1), xlab = "Cover Poa_trivialis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Interspecific")
plot((pchange.all$Pimsax_log), (pchange.all$Pimsax_delta1), xlab = "Cover Poa_pratensis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Intraspecific")
plot((pchange.all$Agrcap_log), (pchange.all$Agrcap_delta1), xlab = "Cover Poa_trivialis_year_t",
     ylab = "Cover Poa_pratensis_yeart+1/year_t", main="Interspecific")

#### fit
for (sp in sp_all) {
  # sp = 'Achmil'
  pchange.all[[paste0(sp, "_log_nozero_present")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_pH")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$pH *pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_N")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$N_amount * pchange.all[,paste0(sp, "_present")]
  
  pchange.all[[paste0(sp, "_log_P")]] <-
    pchange.all[[paste0(sp, "_log_nozero")]] * pchange.all$P* pchange.all[,paste0(sp, "_present")]
}
rhs_base <- paste0( sp_all, "_log_nozero_present_regu", collapse = " + ")
rhs_pH   <- paste0( sp_all, "_log_pH_regu", collapse = " + ")
rhs_N    <- paste0( sp_all, "_log_N_regu", collapse = " + ")
rhs_P    <- paste0( sp_all, "_log_P_regu", collapse = " + ")
result_w <- list()
result_stan <- list()

options(mc.cores = 4)  # 或你想用的核心数

for (sp in sp_all) {
  # sp = 'Sanmin'
  pchange.all_sp <- pchange.all
  
  d1 <- pchange.all_sp[, c(paste0(sp_all, "_log_nozero_present"), paste0(sp_all, "_log_pH"),
                           paste0(sp_all, "_log_N"),paste0(sp_all, "_log_P"))]*pchange.all_sp[,paste0(sp, "_present")]
  
  colnames(d1) <- paste0(colnames(d1), '_regu')
  pchange.all_sp <- cbind(pchange.all_sp, d1)
  present_plots <- sp_present_df$plot[
    sp_present_df[[paste0(sp, "_present")]] == 1
  ]
  pchange.all_sp <- subset(pchange.all_sp, pchange.all_sp$plot %in% present_plots)
  formula_lin_env <- as.formula(
    paste0(sp, "_delta1 ~ ",
           rhs_base, " + ",
           rhs_pH,   " + ",
           rhs_N,    " + ",
           rhs_P,
           " + pH + N_amount + P"
           # ,
           # " + (1|plot/rep)"
    )
  )
  seedpriors <- c(
    # 1. 截距 = log(lambda) 的先验
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2. 所有竞争项（a_ij）
    set_prior("normal(0, 1)", class = "b")
    # ,
    # 
    # # 3. 随机效应
    #  set_prior("exponential(1)", class = "sd")
  )
  bayes_fit_log_ricker = brm(formula_lin_env, family = gaussian(), 
                             data = pchange.all_sp, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  result_stan[[sp]] <- bayes_fit_log_ricker
  
  result_w[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result_stan, 'brm_ricker_log_pH_N_amount_P\\sumbio_result_pH_N_amount_P_unlimite_lesswzy_back_fit.RDS')
saveRDS(result_w, 'brm_ricker_log_pH_N_amount_P\\sumbio_result_pH_N_amount_P_unlimite_lesswzy_back.RDS')
result_w <- readRDS('brm_ricker_log_pH_N_amount_P\\sumbio_result_pH_N_amount_P_unlimite_lesswzy_back.RDS')
inter.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of species interactions.
pH.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
N_amount.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
P.mat <- matrix(nrow = length(sp_all), ncol = length(sp_all)) #matrix of how pH modify pairwise interactions.
intrinsic.pH_N_amount_P <- matrix(nrow = length(sp_all), ncol = 4) #matrix of intrinsic ability to growth and how pH modifies it.
for(i in 1:length(sp_all)){
  # i = 1
  cc <- result_w[[sp_all[i]]] ## extract coefficients
  inter.mat[i,] <- cc[2:34,'Estimate']
  pH.mat[i,] <- cc[35:67,'Estimate']
  N_amount.mat[i,] <- cc[68:100,'Estimate']
  P.mat[i,] <- cc[101:133,'Estimate']
  intrinsic.pH_N_amount_P[i,] <- cc[c(1, 134, 135, 136),'Estimate']
}
row.names(inter.mat) <- sp_all
colnames(inter.mat) <- sp_all
row.names(N_amount.mat) <- sp_all
colnames(N_amount.mat) <- sp_all
row.names(P.mat) <- sp_all
colnames(P.mat) <- sp_all
row.names(pH.mat) <- sp_all
colnames(pH.mat) <- sp_all
row.names(intrinsic.pH_N_amount_P) <- sp_all
colnames(intrinsic.pH_N_amount_P) <- c("Intrinsic", "pH", 'N_amount','P')

Simulate_trt <- sort(unique(paste(phdata$pH, phdata$N_amount, phdata$P, sep = '_')))
alpha_modify <- list()
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  alpha_modify[[i]] <- inter.mat + pH.mat*trt_vector[1] +N_amount.mat*trt_vector[2]  + P.mat*trt_vector[3]
  colnames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  rownames(alpha_modify[[i]]) <- colnames(combined_df3)[4:ncol(combined_df3)]
  
}
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\sumbio_alpha_matrix_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')

intrinsic_modify<- data.frame()
xx <- data.frame(intrinsic = NA, pH =  NA,N_amount =  NA, P =  NA,  sp = colnames(combined_df3)[4:ncol(combined_df3)])
library(stringr)
#to obtain all value of intrinsic abundance at different pH values
for(i in 1:(length(Simulate_trt))){
  # i = 1
  trt_vector <- as.numeric(str_split(Simulate_trt[i], "_")[[1]])
  for(j in 1:length(row.names(intrinsic.pH_N_amount_P))){
    # j = 1
    xx[j,1] <- intrinsic.pH_N_amount_P[j,1] + intrinsic.pH_N_amount_P[j,2]*trt_vector[1]+ intrinsic.pH_N_amount_P[j,3]*trt_vector[2]+ intrinsic.pH_N_amount_P[j,4]*trt_vector[3]
    xx[j,2:4] <- trt_vector
  }
  intrinsic_modify <- rbind(intrinsic_modify, xx)
}
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\sumbio_intrinsic_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')

intrinsic_modify1 <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')
alpha_modify1 <- readRDS('brm_ricker_log_pH_N_amount_P\\alpha_matrix_pHlm_N_amount_P_unlimite_lesswzy_back.RDS')

plot(intrinsic_modify$intrinsic, intrinsic_modify1$intrinsic)
plot(alpha_modify[[1]], alpha_modify1[[1]])
plot(alpha_modify[[11]], alpha_modify1[[11]])
plot(alpha_modify[[31]], alpha_modify1[[31]])

####  ELPD compare  ####
pHnl8_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl8_unlimite_lesswzy_back_fit.RDS')
pHnl7.5_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl7.5_unlimite_lesswzy_back_fit.RDS')
pHnl7_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl7_unlimite_lesswzy_back_fit.RDS')
pHnl6.5_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl6.5_unlimite_lesswzy_back_fit.RDS')
pHnl6_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl6_unlimite_lesswzy_back_fit.RDS')
pHnl5.5_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl5.5_unlimite_lesswzy_back_fit.RDS')
pHnl5_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl5_unlimite_lesswzy_back_fit.RDS')
pHlm_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite_lesswzy_back_fit.RDS')
pHauto_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl_auto_unlimite_lesswzy_back_fit.RDS')
pH_maxbiomass_stan <- readRDS('brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_pHnl_maxbiomass_unlimite_lesswzy_back_fit.RDS')

all_models <- list(
  pHnl8   = pHnl8_stan,
  pHnl7.5 = pHnl7.5_stan,
  pHnl7   = pHnl7_stan,
  pHnl6.5 = pHnl6.5_stan,
  pHnl6   = pHnl6_stan,
  pHnl5.5 = pHnl5.5_stan,
  pHnl5   = pHnl5_stan,
  pHlm    = pHlm_stan,
  pHauto  = pHauto_stan,
  pH_maxbiomass = pH_maxbiomass_stan
)
library(dplyr)
library(purrr)

loo_result <- imap_dfr(all_models, function(mod_list, method){
  
  map_dfr(names(mod_list), function(sp){
    
    loo_obj <- mod_list[[sp]]$criteria$loo
    
    tibble(
      method = method,
      species = sp,
      elpd_loo = loo_obj$estimates["elpd_loo","Estimate"],
      se_elpd = loo_obj$estimates["elpd_loo","SE"],
      looic = loo_obj$estimates["looic","Estimate"],
      se_looic = loo_obj$estimates["looic","SE"],
      p_loo = loo_obj$estimates["p_loo","Estimate"],
      se_p_loo = loo_obj$estimates["p_loo","SE"]
    )
  })
})

loo_result
write.csv(loo_result, 'brm_ricker_log_pH_N_amount_P\\loo_result.csv')
ggplot(loo_result, aes(x = method,y = elpd_loo)) +
  geom_boxplot(width = 0.7, outlier.shape = 16, outlier.size = 2) +
  geom_jitter(width = 0.15,  alpha = 0.6, size = 2) +
  theme_bw(base_size = 14) +
  facet_wrap(~ species, scales = 'free') +
  theme(axis.text.x = element_text(angle = 45,
                               hjust = 1),
    panel.grid = element_blank())
model <- lmer( elpd_loo ~ method + (1|species), data = loo_result)
plot_model(model, type = 'pred', terms = 'method')
p <- ggplot(loo_result, aes(x = method,y = elpd_loo)) +
  geom_point(width = 0.15,  alpha = 0.6, size = 2) +
  theme_bw(base_size = 14) +
  facet_wrap(~ species, scales = 'free') +
  labs(x = "Method", y = "ELPD-LOO") +
  theme(axis.text.x = element_text(angle = 45,
                                   hjust = 1),
        panel.grid = element_blank())
ggsave(
  filename = "brm_ricker_log_pH_N_amount_P\\elpd_loo_by_method.svg",
  plot = p,
  width = 20,
  height = 15,
  units = "in"
)
##### lme     #####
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

#### cor ####
intrinsic_pH_N_amount_P_unlimite_lessyq_back <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/intrinsic_pH_N_amount_P_unlimite_lessyq_back.RDS")
intrinsic_pH_N_amount_P_pHnl_unlimite_lessyq_back <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/intrinsic_pH_N_amount_P_pHnl_unlimite_lessyq_back.RDS")
plot(intrinsic_pH_N_amount_P_unlimite_lessyq_back$intrinsic, 
     intrinsic_pH_N_amount_P_pHnl_unlimite_lessyq_back$intrinsic)

intrinsic_pH_N_amount_P_unlimite_lesswzy_back <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/intrinsic_pH_N_amount_P_unlimite_lesswzy_back.RDS")
intrinsic_pH_N_amount_P_pHnl_unlimite_lesswzy_back <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/intrinsic_pH_N_amount_P_pHnl_unlimite_lesswzy_back.RDS")
plot(intrinsic_pH_N_amount_P_unlimite_lesswzy_back$intrinsic, 
     intrinsic_pH_N_amount_P_pHnl_unlimite_lesswzy_back$intrinsic)

intrinsic_pH_N_amount_P_unlimite_lessyq <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/intrinsic_pH_N_amount_P_unlimite_lessyq.RDS")
intrinsic_pH_N_amount_P_unlimite_lesswzy <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/intrinsic_pH_N_amount_P_unlimite_lesswzy.RDS")
intrinsic_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/intrinsic_pH_N_amount_P_unlimite.RDS")
plot(intrinsic_pH_N_amount_P_unlimite_lessyq_back$intrinsic,
     intrinsic_pH_N_amount_P_unlimite_lessyq$intrinsic)
plot(intrinsic_pH_N_amount_P_unlimite_lesswzy_back$intrinsic, intrinsic_pH_N_amount_P_unlimite_lesswzy$intrinsic)
plot(intrinsic_pH_N_amount_P_unlimite_lessyq$intrinsic, intrinsic_pH_N_amount_P_unlimite_lesswzy$intrinsic)
intrinsic_pH_N_amount_P_unlimite_lesswzy2 <- subset(intrinsic_pH_N_amount_P_unlimite_lesswzy,intrinsic_pH_N_amount_P_unlimite_lesswzy$intrinsic < 0)
plot(intrinsic_pH_N_amount_P_unlimite$intrinsic, intrinsic_pH_N_amount_P_unlimite_lessyq$intrinsic)
plot(intrinsic_pH_N_amount_P_unlimite_lesswzy_back2$intrinsic, 
     intrinsic_pH_N_amount_P_unlimite_lesswzy$intrinsic)

alpha_matrix_pH_N_amount_P_unlimite_lessyq_back <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite_lessyq_back.RDS")
alpha_matrix_pH_N_amount_P_unlimite_lessyq <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite_lessyq.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite_lessyq[[10]], alpha_matrix_pH_N_amount_P_unlimite_lessyq_back[[10]])

alpha_matrix_pH_N_amount_P_unlimite <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite.RDS")
alpha_matrix_pH_N_amount_P_unlimite_lesswzy_back <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite_lesswzy_back.RDS")
alpha_matrix_pH_N_amount_P_unlimite_lesswzy <- readRDS("D:/#PG/LUI_coexistence-master/for PG recent/brm_ricker_log_pH_N_amount_P/alpha_matrix_pH_N_amount_P_unlimite_lesswzy.RDS")
plot(alpha_matrix_pH_N_amount_P_unlimite_lesswzy[[30]], alpha_matrix_pH_N_amount_P_unlimite_lesswzy_back[[30]])

plot(alpha_matrix_pH_N_amount_P_unlimite_lessyq_back[[1]], alpha_matrix_pH_N_amount_P_unlimite[[1]])
plot(alpha_matrix_pH_N_amount_P_unlimite_lesswzy_back[[1]], alpha_matrix_pH_N_amount_P_unlimite[[1]])

plot(alpha_matrix_pH_N_amount_P_unlimite_lesswzy_back2[[1]], 
     alpha_matrix_pH_N_amount_P_unlimite_lesswzy[[1]])
plot(alpha_matrix_pH_N_amount_P_unlimite_lesswzy_back[[1]], 
     alpha_matrix_pH_N_amount_P_unlimite_lesswzy[[1]])
plot(alpha_matrix_pH_N_amount_P_unlimite_lesswzy_back2[[10]], 
     alpha_matrix_pH_N_amount_P_unlimite_lesswzy_back[[10]])
plot(alpha_matrix_pH_N_amount_P_unlimite_lessyq_back1 [[1]],
     alpha_matrix_pH_N_amount_P_unlimite_lessyq_back[[1]])
plot(alpha_matrix_pH_N_amount_P_unlimite_lessyq_back[[1]],
     alpha_matrix_pH_N_amount_P_unlimite_lesswzy_back[[1]])

#### Step 2  ####
###Step 2 Computing structural metrics for different species richness combos across the pH gradient

rm(list = ls())
library(ggplot2)
#1.Obtaining combinations to calculate niche and fitness diff.----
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




#### wzy less data (back) pHlogistic -- four parameter r(pH) ####
# 先运行本文件最前面的 step1，得到 pchange.all、sp_all、sp_present_df、phdata。
# 单独选中本 section 运行；不要 source 包含多个旧模型的整个主文件。
# r = low + exp(logamp) * inv_logit(exp(logk)*(pH-mid)) + betaN*Nc + betaP*Pc
# low 不限制符号；该模型假定 r 随 pH 单调增加，不保证适合全部物种。
# 本节保留原来的样方筛选和 +0.01 响应处理，以单独比较曲线形状。
# 因而没有解决全零样方的信息缺失；低端预测需检查先验敏感性。
library(brms)
stopifnot(exists('pchange.all'), exists('sp_all'), exists('sp_present_df'), exists('phdata'))
output_logistic <- 'brm_ricker_log_pH_N_amount_P/pHlogistic'
dir.create(output_logistic, recursive=TRUE, showWarnings=FALSE)
n_posterior_logistic <- 1000L
species_logistic <- sp_all  # 初次可改为 sp_all[1]；输出只包含这里拟合的物种
env_logistic <- unique(phdata[,c('pH','N_amount','P')])
env_logistic <- env_logistic[complete.cases(env_logistic),]
env_logistic$trt <- with(env_logistic,paste(pH,N_amount,P,sep='_'))
env_logistic <- env_logistic[order(env_logistic$trt),]
N_ref <- mean(env_logistic$N_amount)
N_scale <- sd(env_logistic$N_amount)
if (!is.finite(N_scale) || N_scale==0) N_scale <- 1
P_ref <- mean(env_logistic$P)
mid_prior <- mean(range(env_logistic$pH))
mid_prior_sd <- max(diff(range(env_logistic$pH))/2,0.5)
# 以下为起始先验，不是已知生态学参数；需检查先验预测和敏感性。
# exp(logamp)、exp(logk) 为正；low 可正可负；mid 不硬限制在观测范围内。
saveRDS(list(N_ref=N_ref,N_scale=N_scale,P_ref=P_ref,mid_prior=mid_prior,
             mid_prior_sd=mid_prior_sd,species=species_logistic),
        file.path(output_logistic,'settings.RDS'))

# 1. 相互作用设计列：沿用 pHlm 的命名和形式 ----
for (sp in sp_all) {
  pchange.all[[paste0(sp,'_log_nozero_present')]] <-
    pchange.all[[paste0(sp,'_log_nozero')]] * pchange.all[[paste0(sp,'_present')]]
  for (v in c('pH','N','P')) {
    env_name <- if (v=='N') 'N_amount' else v
    pchange.all[[paste0(sp,'_log_',v)]] <-
      pchange.all[[paste0(sp,'_log_nozero_present')]] * pchange.all[[env_name]]
  }
}
interaction_cols <- c(paste0(sp_all,'_log_nozero_present'),paste0(sp_all,'_log_pH'),
                      paste0(sp_all,'_log_N'),paste0(sp_all,'_log_P'))
rhs_interaction <- paste(paste0(interaction_cols,'_regu'),collapse=' + ')
result_stan_logistic <- list()
result_w_logistic <- list()
options(mc.cores=4)

# 2. 逐物种联合拟合 r 与 alpha ----
for (sp in species_logistic[16:32]) {
  pchange.all_sp <- as.data.frame(pchange.all)
  d1 <- pchange.all_sp[,interaction_cols] * pchange.all_sp[[paste0(sp,'_present')]]
  names(d1) <- paste0(interaction_cols,'_regu')
  pchange.all_sp[,names(d1)] <- d1
  present_plots <- sp_present_df$plot[sp_present_df[[paste0(sp,'_present')]]==1]
  pchange.all_sp <- pchange.all_sp[pchange.all_sp$plot %in% present_plots,]
  pchange.all_sp$Nc <- (pchange.all_sp$N_amount-N_ref)/N_scale
  pchange.all_sp$Pc <- pchange.all_sp$P-P_ref
  stopifnot(nrow(pchange.all_sp)>0)
  # eta 必须无截距，否则与 low 重复；eta 不再包含独立线性 pH 项。
  formula_logistic <- bf(
    as.formula(paste0(sp,'_delta1 ~ low + exp(logamp) * inv_logit(exp(logk) * (pH - mid)) + eta')),
    low ~ 1, logamp ~ 1, logk ~ 1, mid ~ 1,
    as.formula(paste0('eta ~ 0 + Nc + Pc + ',rhs_interaction)), nl=TRUE)
  seedpriors <- c(
    set_prior('normal(0, 2)',nlpar='low',class='b'),
    set_prior('normal(0, 1)',nlpar='logamp',class='b'),
    set_prior('normal(0, 1)',nlpar='logk',class='b'),
    set_prior(sprintf('normal(%.17g, %.17g)',mid_prior,mid_prior_sd),nlpar='mid',class='b'),
    set_prior('normal(0, 1)',nlpar='eta',class='b'))
  prior_available_logistic <- brms::get_prior(formula_logistic,data=pchange.all_sp,family=gaussian())
  bayes_fit_logistic <- brm(formula_logistic, data=pchange.all_sp, family=gaussian(),
                            prior=seedpriors, chains=4, cores=4, iter=2500,
                            control=list(adapt_delta=0.99),backend='cmdstanr',
                            seed=20261124+match(sp,sp_all))
  saveRDS(bayes_fit_logistic,file.path(output_logistic,paste0('fit_',sp,'.RDS')))
  result_stan_logistic[[sp]] <- bayes_fit_logistic
  result_w_logistic[[sp]] <- summary(bayes_fit_logistic)$fixed
  print(result_w_logistic[[sp]]) # 查看 Rhat、ESS；另检查 divergent transitions
}
saveRDS(result_w_logistic,file.path(output_logistic,'fixed_effects.RDS'))

# 3. 抽取后验：同一物种的 r 与 alpha 必须来自同一抽样行 ----
# 各物种是独立拟合；不同物种的随机抽样组合代表乘积后验，不包含跨物种参数相关。
draws_logistic <- list()
draw_ids_logistic <- list()
set.seed(20261124)
for (sp in species_logistic[1:15]) {
  dd <- posterior::as_draws_df(result_stan_logistic[[sp]])
  stopifnot(nrow(dd)>=n_posterior_logistic)
  ids <- sample.int(nrow(dd),n_posterior_logistic)
  draw_ids_logistic[[sp]] <- ids
  draws_logistic[[sp]] <- as.data.frame(dd[ids,,drop=FALSE])
}
saveRDS(draw_ids_logistic,file.path(output_logistic,'posterior_row_ids.RDS'))

# 格式与后续模拟脚本一致：最外层 draw，内层 trt。
intrinsic_posterior_logistic <- vector('list',n_posterior_logistic)
alpha_posterior_logistic <- vector('list',n_posterior_logistic)
for (d in seq_len(n_posterior_logistic)) {
  rr_draw <- list()
  aa_draw <- list()
  for (j in seq_len(nrow(env_logistic))) {
    ee <- env_logistic[j,]
    A <- matrix(NA_real_,length(species_logistic),length(species_logistic),
                dimnames=list(species_logistic,species_logistic))
    rr_tab <- data.frame(sp=species_logistic,pH=ee$pH,N_amount=ee$N_amount,P=ee$P,
                         intrinsic=NA_real_,pH_zero=NA_real_)
    for (sp in species_logistic[1:14]) {
      cc <- draws_logistic[[sp]][d,]
      low <- cc[['b_low_Intercept']]
      amp <- exp(cc[['b_logamp_Intercept']])
      k <- exp(cc[['b_logk_Intercept']])
      mid <- cc[['b_mid_Intercept']]
      shift <- cc[['b_eta_Nc']]*(ee$N_amount-N_ref)/N_scale + cc[['b_eta_Pc']]*(ee$P-P_ref)
      ii <- match(sp,species_logistic)
      rr_tab$intrinsic[ii] <- low + amp*plogis(k*(ee$pH-mid)) + shift
      # mid 是中点；仅上下平台跨越0时有有限零点。范围外的零点属于外推。
      if (low+shift<0 && low+amp+shift>0)
        rr_tab$pH_zero[ii] <- mid + log(-(low+shift)/(low+amp+shift))/k
      for (neighbor in species_logistic) {
        A[sp,neighbor] <- cc[[paste0('b_eta_',neighbor,'_log_nozero_present_regu')]] +
          cc[[paste0('b_eta_',neighbor,'_log_pH_regu')]]*ee$pH +
          cc[[paste0('b_eta_',neighbor,'_log_N_regu')]]*ee$N_amount +
          cc[[paste0('b_eta_',neighbor,'_log_P_regu')]]*ee$P
      }
    }
    stopifnot(all(is.finite(A)),all(is.finite(rr_tab$intrinsic)))
    rr_draw[[ee$trt]] <- rr_tab
    aa_draw[[ee$trt]] <- A
  }
  intrinsic_posterior_logistic[[d]] <- rr_draw
  alpha_posterior_logistic[[d]] <- aa_draw
}
saveRDS(intrinsic_posterior_logistic,file.path(output_logistic,'intrinsic_posterior_logistic.RDS'))
saveRDS(alpha_posterior_logistic,file.path(output_logistic,'alpha_posterior_logistic.RDS'))
saveRDS(env_logistic$trt,file.path(output_logistic,'Simulate_trt.RDS'))
# 后续模拟要同时读取这里的两个 posterior 文件和 Simulate_trt.RDS。
# 测试仅拟合部分物种时，不能把输出当作完整33物种群落。
# Original pHlogistic version: calculate r from saved posterior summaries.
# Run from 'for PG recent'. No sampling; does not alter fitted models.
input <- 'brm_ricker_log_pH_N_amount_P/pHlogistic'
output <- file.path(input,'completed_summary_r')
dir.create(output,recursive=TRUE,showWarnings=FALSE)
result_w <- readRDS(file.path(input,'fixed_effects.RDS'))
settings <- readRDS(file.path(input,'settings.RDS'))
species_done <- settings$species[settings$species %in% names(result_w)]
stopifnot(length(species_done)>=14)
phdata <- read.csv('01data2.csv')
env <- unique(phdata[,c('pH','N_amount','P')])
env <- env[complete.cases(env),]
env$trt <- with(env,paste(pH,N_amount,P,sep='_'))
env <- env[order(env$trt),]

# Verify that the saved scaling agrees with a fitted model's training data.
fit_check <- readRDS(file.path(input,paste0('fit_',species_done[1],'.RDS')))
# brms retains design columns, not the unused raw N_amount/P columns.
base_col <- fit_check$data[[paste0(species_done[1],'_log_nozero_present_regu')]]
raw_N <- fit_check$data[[paste0(species_done[1],'_log_N_regu')]]/base_col
raw_P <- fit_check$data[[paste0(species_done[1],'_log_P_regu')]]/base_col
stopifnot(all(is.finite(raw_N)),all(is.finite(raw_P)),
          isTRUE(all.equal(fit_check$data$Nc,
                           (raw_N-settings$N_ref)/settings$N_scale,check.attributes=FALSE)),
          isTRUE(all.equal(fit_check$data$Pc,raw_P-settings$P_ref,check.attributes=FALSE)))
rm(fit_check)

intrinsic_modify <- data.frame()
parameter_summary <- data.frame()
for (sp in species_done) {
  cc <- result_w[[sp]]
  required <- c('low_Intercept','logamp_Intercept','logk_Intercept',
                'mid_Intercept','eta_Nc','eta_Pc')
  stopifnot(all(required %in% rownames(cc)))
  low <- cc['low_Intercept','Estimate']
  amplitude <- exp(cc['logamp_Intercept','Estimate'])
  steepness <- exp(cc['logk_Intercept','Estimate'])
  pH_mid <- cc['mid_Intercept','Estimate']
  beta_N <- cc['eta_Nc','Estimate']
  beta_P <- cc['eta_Pc','Estimate']
  xx <- env
  xx$sp <- sp
  xx$intrinsic <- low + amplitude*plogis(steepness*(xx$pH-pH_mid)) +
    beta_N*(xx$N_amount-settings$N_ref)/settings$N_scale +
    beta_P*(xx$P-settings$P_ref)
  intrinsic_modify <- rbind(intrinsic_modify,xx[,c('sp','trt','pH','N_amount','P','intrinsic')])
  parameter_summary <- rbind(parameter_summary,
                             data.frame(sp=sp,parameter=required,cc[required,,drop=FALSE],row.names=NULL,check.names=FALSE))
}
stopifnot(all(is.finite(intrinsic_modify$intrinsic)),
          nrow(intrinsic_modify)==length(species_done)*nrow(env),
          !anyDuplicated(intrinsic_modify[,c('sp','trt')]))
intrinsic_first14 <- intrinsic_modify[intrinsic_modify$sp %in% species_done[seq_len(14)],]
write.csv(intrinsic_first14,file.path(output,'intrinsic_summary_first14.csv'),row.names=FALSE)
saveRDS(intrinsic_first14,file.path(output,'intrinsic_summary_first14.RDS'))
write.csv(intrinsic_modify,file.path(output,'intrinsic_summary_all_completed.csv'),row.names=FALSE)
saveRDS(intrinsic_modify,file.path(output,'intrinsic_summary_all_completed.RDS'))
write.csv(parameter_summary,file.path(output,'r_parameter_summary.csv'),row.names=FALSE)
saveRDS(list(settings=settings,species=species_done,summary=result_w,
             interpretation='r evaluated at posterior mean parameters; NOT posterior mean of r or P(r<0)'),
        file.path(output,'summary_snapshot.RDS'))
cat('Species:',length(species_done),'Environments:',nrow(env),'First14 rows:',nrow(intrinsic_first14),'\n')
cat('Species included:',paste(species_done,collapse=', '),'\n')
cat('r range:',range(intrinsic_modify$intrinsic),'\n')
cat('Maximum Rhat of r parameters:',max(parameter_summary$Rhat,na.rm=TRUE),'\n')
print(parameter_summary[parameter_summary$Rhat>1.01,c('sp','parameter','Rhat','Bulk_ESS')])




intrinsic_modify_nl7 <- readRDS('brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_pHnl7_unlimite_lesswzy_back.RDS')
# 去除 sp 列中的所有英文句点 .
intrinsic_modify_nl7$sp <- gsub(".", "", intrinsic_modify_nl7$sp, fixed = TRUE)
intrinsic_modify2 <- merge(intrinsic_modify, intrinsic_modify_nl7, by = c('sp', 'pH', 'N_amount', 'P'))
colnames(intrinsic_modify2)[6:7] <- c('r_4paralogistic', 'r_nl7')
table(intrinsic_modify2$r_4paralogistic < 0)
table(intrinsic_modify2$r_nl7 < 0)
plot(intrinsic_modify2$r_4paralogistic, intrinsic_modify2$r_nl7)

ggplot(intrinsic_modify2, aes(x = pH, y = r_4paralogistic))+
  geom_point()+
  facet_wrap( ~ sp)
ggplot(intrinsic_modify2, aes(x = pH, y = r_nl7))+
  geom_point()+
  facet_wrap( ~ sp)
