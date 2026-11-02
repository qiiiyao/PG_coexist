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
library(deSolve)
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
result_stan <- readRDS('result_pH_N_amount_P_unlimite_lesswzy_back_fit.RDS')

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
  "alpha_matrix_posterior_pHlm1000.RDS"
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
  "intrinsic_posterior_pHlm_1000.RDS"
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
  eq <- out[nrow(out), -1]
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
        
        A = A,         
        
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

 