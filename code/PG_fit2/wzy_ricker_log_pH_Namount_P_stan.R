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





#####  unlimite a lm rickerlog ####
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
                             data = pchange.all, prior = seedpriors,
                             chains = 4, 
                             iter = 2500, control = list(adapt_delta = 0.99),
                             backend = 'cmdstanr') %>% add_criterion("loo")
  
  result[[sp]] <- summary(bayes_fit_log_ricker)$fixed
}
saveRDS(result, 'brm_ricker_log_pH_N_amount_P\\result_pH_N_amount_P_unlimite.RDS')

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
write.csv(inter.mat, "brm_ricker_log_pH_N_amount_P\\interaction_matrix_pH_N_amount_P_unlimite.csv")
write.csv(pH.mat, "brm_ricker_log_pH_N_amount_P\\pH_matrix_pH_N_amount_P_unlimite.csv")
write.csv(N_amount.mat, "brm_ricker_log_pH_N_amount_P\\N_amount_matrix_pH_N_amount_P_unlimite.csv")
write.csv(P.mat, "brm_ricker_log_pH_N_amount_P\\P_matrix_pH_N_amount_P_unlimite.csv")
write.csv(intrinsic.pH_N_amount_P, "brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.csv")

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
saveRDS(alpha_modify, 'brm_ricker_log_pH_N_amount_P\\alpha_matrix_pH_N_amount_P_unlimite.RDS')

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
saveRDS(intrinsic_modify, 'brm_ricker_log_pH_N_amount_P\\intrinsic_pH_N_amount_P_unlimite.RDS')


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
all_models <- list(
  pHnl8   = pHnl8_stan,
  pHnl7.5 = pHnl7.5_stan,
  pHnl7   = pHnl7_stan,
  pHnl6.5 = pHnl6.5_stan,
  pHnl6   = pHnl6_stan,
  pHnl5.5 = pHnl5.5_stan,
  pHnl5   = pHnl5_stan,
  pHlm    = pHlm_stan,
  pHauto  = pHauto_stan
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
  labs(x = "Method", y = "ELPD-LOO") +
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
  height = 12,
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


