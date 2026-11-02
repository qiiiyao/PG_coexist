library("stringr")
library("lavaan")
library("DiagrammeR")
library("dplyr")
library("semPlot")
library('lavaanPlot')
## import data
struapproa_all = read.csv('D:/Work place for R/structural approach/struapproa_all.csv') 

str(struapproa_all)
struapproa_all = struapproa_all[!struapproa_all$snd == -Inf,]
struapproa_all = arrange(struapproa_all, struapproa_all$plot)

struapproa_all$fN_type = as.factor(struapproa_all$N_type)
struapproa_all$fN_type = as.numeric(struapproa_all$fN_type)
#inter_all_merge_sp_clear_compare_half1$fN_type = as.factor(inter_all_merge_sp_clear_compare_half1$N_type)
#inter_all_merge_sp_clear_compare_half1$fN_type = as.numeric(inter_all_merge_sp_clear_compare_half1$fN_type)
str(struapproa_all)
model_1<-'sr ~ r_mean + sfd + snd + r_mean:snd + snd:sfd + r_mean:sfd
          r_mean ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH
          sfd ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH
          snd ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH'

fit_1 <- cfa(model_1, data = struapproa_all) 

model_2<-'sr ~ r_mean + sfd + snd 
          r_mean ~ dim + fN_type+N_amount+P+K+NaMg+pH
          sfd ~ dim + fN_type+N_amount+P+K+NaMg+pH
          snd ~ dim + fN_type+N_amount+P+K+NaMg+pH'

fit_2 <- cfa(model_2, data = struapproa_all) 

model_3<-'sr ~ r_mean + sfd + snd 
          r_mean ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH
          sfd ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH
          snd ~ dim + fN_type+N_amount+P+K+NaMg+pH+fN_type:P+fN_type:K+fN_type:NaMg+P:K+dim:pH+fN_type:pH+N_amount:pH+P:pH+K:pH+NaMg:pH'

fit_3 <- cfa(model_3, data = struapproa_all) 



AIC(fit_1, fit_2, fit_3)


x <- summary(fit_1, stasndardized = TRUE)

lavaanPlot(model = fit_3,
           node_options = list(shape = "box", fontname = "Helvetica"),
           edge_options = list(color = "grey"), coefs = T,
           stars = 'regress')#, stasnd = T)