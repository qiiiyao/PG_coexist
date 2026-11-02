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
inter_all_merge = read.csv('D:/Work place for R/results analysing lme/merge_sp_results_analyzing/inter_all_merge_sp_clear_compare_half1.csv',
                           header = T)

#inter_all_merge = subset(inter_all_merge, transient %in% c(NA, 0))

sr_ndfd_mean_all = inter_all_merge %>%
  group_by(plot) %>%
  summarise_at(c('dim', 'pH', 'N_amount', 'P', 'K', 'NaMg',
                  'r_i', 'r_j', 'nd','lgfd','ablgfd', 'diff_nf', 'sr'),
               mean)

sr_ndfd_mean_all$r_i_j = (sr_ndfd_mean_all$r_i + sr_ndfd_mean_all$r_j)/2
sr_ndfd_mean_all = arrange(sr_ndfd_mean_all, sr_ndfd_mean_all$plot)
N_type_all = vector()
inter_all_merge = arrange(inter_all_merge, inter_all_merge$plot)
for (i in 1:length(unique(inter_all_merge$plot))) {
  N_type_1 = unique(inter_all_merge[inter_all_merge$plot == unique(inter_all_merge$plot)[i],]$N_type)
  N_type_all = c(N_type_all, N_type_1)
}

sr_ndfd_mean_all = cbind(sr_ndfd_mean_all, N_type = N_type_all)
sr_ndfd_mean_all$fN_type = as.factor(sr_ndfd_mean_all$N_type)
sr_ndfd_mean_all$fN_type = as.numeric(sr_ndfd_mean_all$fN_type)
sr_ndfd_mean_all_s = sr_ndfd_mean_all %>%
  mutate_at(c('dim', 'pH', 'N_amount','P','K', 'NaMg',
              'r_i', 'r_j', 'r_i_j', 'nd','lgfd','ablgfd','diff_nf',
              'sr'), ~(scale(.) %>% as.vector))
#inter_all_merge$fN_type = as.factor(inter_all_merge$N_type)
#inter_all_merge$fN_type = as.numeric(inter_all_merge$fN_type)
str(sr_ndfd_mean_all)

model_1 = psem(lm(sr ~ r_i_j + ablgfd + nd + r_i_j:nd +
                    nd:ablgfd + r_i_j:ablgfd + dim +
                    fN_type+N_amount+P+K+NaMg+pH+
                    fN_type:P+fN_type:K+fN_type:NaMg+
                    P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all),
               lm(r_i_j ~ dim + fN_type+N_amount+P+K+NaMg+pH
                  +fN_type:P+fN_type:K+fN_type:NaMg+P:K
                  +dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all),
               lm(ablgfd ~ dim + fN_type+N_amount+P+K+NaMg+pH
                  +fN_type:P+fN_type:K+fN_type:NaMg+P:K
                  +dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all),
               lm(nd ~ dim + fN_type+N_amount+P+K+NaMg+pH
                  +fN_type:P+fN_type:K+fN_type:NaMg+P:K
                  +dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all))

model_2 = psem(lm(sr ~ r_i_j + ablgfd + nd + r_i_j:nd +
                    nd:ablgfd + r_i_j:ablgfd + dim +
                    fN_type+N_amount+P+K+NaMg+pH,
                  sr_ndfd_mean_all),
               lm(r_i_j ~ dim + fN_type+N_amount+P+K+NaMg+pH
                  +fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH
                  +fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all),
               lm(ablgfd ~ dim + fN_type+N_amount+P+K+NaMg+pH
                  +fN_type:P+fN_type:K+fN_type:NaMg+P:K
                  +dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all),
               lm(nd ~ dim + fN_type+N_amount+P+K+NaMg+pH
                  +fN_type:P+fN_type:K+fN_type:NaMg+P:K
                  +dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all))

model_3 = psem(lm(sr ~ r_i_j + ablgfd +
                    r_i_j:ablgfd + dim +
                    fN_type+N_amount+P+K+NaMg+pH,
                  sr_ndfd_mean_all),
               lm(r_i_j ~ dim + fN_type+N_amount+P+K+NaMg+pH+
                    fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH
                  +fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all),
               lm(ablgfd ~ dim + fN_type+N_amount+P+K+NaMg+pH
                  +fN_type:P+fN_type:K+fN_type:NaMg+P:K
                  +dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all))

model_3 = psem(lm(sr ~ r_i_j+ablgfd+nd+dim+
                    fN_type+N_amount+P+K+NaMg+pH,
                  sr_ndfd_mean_all),
               lm(r_i_j ~ dim + fN_type+N_amount+P+K+NaMg+pH,
                  #+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH
                  #+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all),
               lm(ablgfd ~ dim + fN_type+N_amount+P+K+NaMg+pH,
                  #+fN_type:P+fN_type:K+fN_type:NaMg+P:K
                  #+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all),
               lm(nd ~ dim + fN_type+N_amount+P+K+NaMg+pH,
                  #+fN_type:P+fN_type:K+fN_type:NaMg+P:K
                  #+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all))

model_3 = psem(lm(sr ~ r_i_j+ablgfd+dim+
                    fN_type+N_amount+pH+P+K+NaMg,
                  sr_ndfd_mean_all),
               lm(r_i_j ~ dim + fN_type+N_amount+pH+P+K+NaMg,
                  #+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH
                  #+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all),
               lm(ablgfd ~ dim + fN_type+N_amount+pH+P+K+NaMg,
                  #+fN_type:P+fN_type:K+fN_type:NaMg+P:K
                  #+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH,
                  sr_ndfd_mean_all))

AIC(model_1,
    model_2)

AIC(model_2,
    model_3)

summary(model_1, .progressBar = F)
summary(model_2, .progressBar = F)
summary(model_3, .progressBar = F)
summary(model_4, .progressBar = F)
