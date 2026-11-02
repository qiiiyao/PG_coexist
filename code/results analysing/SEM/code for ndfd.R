library("stringr")
library("lavaan")
library("DiagrammeR")
library("dplyr")
library("semPlot")
library('lavaanPlot')
## import data
inter_all_merge_sp_clear_compare_half1 = read.csv('D:/Work place for R/results analysing lme/merge_sp_results_analyzing/inter_all_merge_sp_clear_compare_half1.csv') 

str(inter_all_merge_sp_clear_compare_half1)
sr_ndfd_mean_all = inter_all_merge_sp_clear_compare_half1 %>%
  group_by(plot) %>%
  summarise_at(c( 'dim', 'pH', 'N_amount','P','K', 'NaMg',
                  "r_i", 'nd','lgfd','ablgfd','diff_nf','sr'), mean)
sr_ndfd_mean_all = arrange(sr_ndfd_mean_all, sr_ndfd_mean_all$plot)
N_type_all = vector()
inter_all_merge_sp_clear_compare_half1 = arrange(inter_all_merge_sp_clear_compare_half1, inter_all_merge_sp_clear_compare_half1$plot)
for (i in 1:length(unique(inter_all_merge_sp_clear_compare_half1$plot))) {
  N_type_1 = unique(inter_all_merge_sp_clear_compare_half1[inter_all_merge_sp_clear_compare_half1$plot == unique(inter_all_merge_sp_clear_compare_half1$plot)[i],]$N_type)
  N_type_all = c(N_type_all, N_type_1)
}

sr_ndfd_mean_all = cbind(sr_ndfd_mean_all, N_type = N_type_all)
sr_ndfd_mean_all$fN_type = as.factor(sr_ndfd_mean_all$N_type)
sr_ndfd_mean_all$fN_type = as.numeric(sr_ndfd_mean_all$fN_type)
#inter_all_merge_sp_clear_compare_half1$fN_type = as.factor(inter_all_merge_sp_clear_compare_half1$N_type)
#inter_all_merge_sp_clear_compare_half1$fN_type = as.numeric(inter_all_merge_sp_clear_compare_half1$fN_type)
str(sr_ndfd_mean_all)
model_1<-'sr ~ r_i + ablgfd + nd + r_i:nd + nd:ablgfd + r_i:ablgfd
          r_i ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH
          ablgfd ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH
          nd ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH'

fit_1 <- cfa(model_1, data = sr_ndfd_mean_all) 

model_2<-'sr ~ r_i + ablgfd + nd 
          r_i ~ dim + fN_type+N_amount+P+K+NaMg+pH
          ablgfd ~ dim + fN_type+N_amount+P+K+NaMg+pH
          nd ~ dim + fN_type+N_amount+P+K+NaMg+pH'

fit_2 <- cfa(model_2, data = sr_ndfd_mean_all) 

model_3<-'sr ~ r_i + ablgfd + nd 
          r_i ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH
          ablgfd ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH
          nd ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH'

fit_3 <- cfa(model_3, data = sr_ndfd_mean_all) 

AIC(fit_1, fit_2, fit_3)

x <- summary(fit_1, standardized = TRUE)

lavaanPlot(model = fit_3,
           node_options = list(shape = "box", fontname = "Helvetica"),
           edge_options = list(color = "grey"), coefs = T,
           stars = 'regress')#, stand = T)