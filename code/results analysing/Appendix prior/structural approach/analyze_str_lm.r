struapproa_all = read.csv('struapproa_all_end_newer.csv',
                          header = T)

str(struapproa_all)
struapproa_all$fP = as.factor(struapproa_all$P)
struapproa_all$fK = as.factor(struapproa_all$K)
struapproa_all$fNaMg = as.factor(struapproa_all$NaMg)
struapproa_all$fN_type = as.factor(struapproa_all$N_type)
struapproa_all_cl = struapproa_all %>% filter(snd != -Inf)

mod_snd = lm(snd ~ fN_type + fP + fK + fNaMg + pH + sr,
             data = struapproa_all_cl)
op = par(mfrow = c(2,2))
plot(mod_snd)
drop1_me(mod_snd,
         test = 'Chisq')

snd_single = drop1_me(mod_snd,
                      test = 'Chi')
write.csv(snd_single,
          'snd_single.csv')
library('sjPlot')
plot_model(mod_snd, type = 'pred', terms = c('fN_type'))
#plot_model(mod_snd, type = 'pred', terms = c('N_amount'))
plot_model(mod_snd, type = 'pred', terms = c('pH'))
plot_model(mod_snd, type = 'pred', terms = c('sr'))


# snd interaction 
mod_snd = lm(snd ~ fN_type + fP + fK + fNaMg +pH +sr +fN_type:fP +
               fN_type:fK +fN_type:fNaMg +fP:fK +pH:fN_type +
               pH:fP + pH:fK +pH:fNaMg, data = struapproa_all_cl)

op = par(mfrow = c(2,2))
plot(mod_snd)

snd_interac = drop1_me(mod_snd,
                       test="Chi")
write.csv(snd_interac,
          'snd_interac.csv')
summary(mod_snd)

## sfd
# sfd ~ single
mod_sfd = lm(sfd ~ fN_type + fP + fK + fNaMg + pH + sr,
             data = struapproa_all_cl)

op = par(mfrow = c(2,2))
plot(mod_sfd)

drop1_me(mod_sfd,
         test = 'Chisq')

sfd_single = drop1_me(mod_sfd,
                      test = 'Chi')
write.csv(sfd_single,
          'sfd_single.csv')
library('sjPlot')
plot_model(mod_sfd, type = 'pred', terms = c('fN_type'))
#plot_model(mod_sfd, type = 'pred', terms = c('N_amount'))
plot_model(mod_sfd, type = 'pred', terms = c('pH'))
plot_model(mod_sfd, type = 'pred', terms = c('sr'))

# sfd ~ interaction
mod_sfd = lm(sfd ~ fN_type + fP + fK + fNaMg +pH +sr +fN_type:fP +
               fN_type:fK +fN_type:fNaMg +fP:fK +pH:fN_type +
               pH:fP + pH:fK +pH:fNaMg, data = struapproa_all_cl)

drop1_me(mod_sfd,
         test = 'Chisq')
plot_model(mod_sfd, type = 'pred', terms = c('fNaMg', 'pH'))
#plot_model(mod_sfd, type = 'pred', terms = c('N_amount'))
plot_model(mod_sfd, type = 'pred', terms = c('pH'))
plot_model(mod_sfd, type = 'pred', terms = c('sr'))
sfd_interac = drop1_me(mod_sfd,
                       test = 'Chi')
write.csv(sfd_interac,
          'sfd_interac.csv')




### Solve the variance heterogeneity
op <- par(mfrow = c(2, 3), mar = c(4, 4, 2, 2))
plot(mod_snd, which = c(1), col = 1, add.smooth = FALSE, caption = "")  
plot(struapproa_all_cl$pH, resid(mod_snd), xlab = "pH", ylab = "Residuals")  
plot(struapproa_all_cl$N_amount, resid(mod_snd), xlab = "N_amount", ylab = "Residuals") 
plot(struapproa_all_cl$fN_type, resid(mod_snd), xlab = "N_type", ylab = "Residuals")
plot(struapproa_all_cl$sr, resid(mod_snd), xlab = "sr", ylab = "Residuals")
plot(struapproa_all_cl$dim, resid(mod_snd), xlab = "dim", ylab = "Residuals")
par(op)

library(nlme) 
M.snd.lm = gls(snd ~ dim + fN_type + N_amount + fP + fK + fNaMg + pH + sr,
               data=struapproa_all_cl,
               method = 'ML') 
vf1Fixed = varFixed(~pH) 
M.snd.gls1 = gls(snd ~ dim + fN_type + N_amount + fP + fK + fNaMg + pH + sr,
                 weights = vf1Fixed, data = struapproa_all_cl,
                 method = 'ML') 
vf2 = varPower(form =~ pH) 
M.snd.gls2 = gls(snd ~ dim + fN_type + N_amount + fP + fK + fNaMg + pH + sr,
                 weights = vf2, data = struapproa_all_cl,
                 method = 'ML') 
anova(M.snd.lm, M.snd.gls1, M.snd.gls2)
vf3 = varIdent(form =~ 1|fN_type) 
M.snd.gls3 = gls(snd ~ dim + fN_type + N_amount + fP + fK + fNaMg + pH + sr,
                 weights = vf3, data = struapproa_all_cl,
                 method = 'ML') 
anova(M.snd.lm, M.snd.gls1, M.snd.gls2, M.snd.gls3)

vf4 = varComb(varIdent(form =~ 1|fN_type),
              varFixed(~pH))
M.snd.gls4 = gls(snd ~ dim + fN_type + N_amount + fP + fK + fNaMg + pH + sr,
                 weights = vf4, data = struapproa_all_cl,
                 method = 'ML') 

vf5 = varFixed(~sr)
M.snd.gls5 = gls(snd ~ dim + fN_type + N_amount + fP + fK + fNaMg + pH + sr,
                 weights = vf5, data = struapproa_all_cl,
                 method = 'ML')

vf6 = varIdent(form =~ 1|dim) 
M.snd.gls6 = gls(snd ~ dim + fN_type + N_amount + fP + fK + fNaMg + pH + sr,
                 weights = vf6, data = struapproa_all_cl,
                 method = 'ML')

vf7 = varComb(varIdent(form =~ 1|dim),
              varFixed(~sr))
M.snd.gls7 = gls(snd ~ dim + fN_type + N_amount + fP + fK + fNaMg + pH + sr,
                 weights = vf7, data = struapproa_all_cl,
                 method = 'ML')

anova(M.snd.lm, M.snd.gls1, M.snd.gls2, M.snd.gls3, M.snd.gls4, M.snd.gls5,
      M.snd.gls6, M.snd.gls7)

plot(M.snd.gls7)
plot(M.snd.gls4)
plot(M.snd.lm)
## Using Variance combined structure 
drop1_me(M.snd.lm,
         test = 'Chi')
drop1_me(M.snd.gls5,
         test = 'Chi')

snd_single = drop1_me(mod_snd,
                      test = 'Chi')
write.csv(snd_single,
          'snd_single.csv')
library('sjPlot')
plot_model(M.snd.gls5, type = 'pred', terms = c('N_amount'))
plot_model(M.snd.gls5, type = 'pred', terms = c('pH'))
plot_model(M.snd.gls5, type = 'pred', terms = c('sr'))

plot_model(mod_snd, type = 'pred', terms = c('N_amount'))
plot_model(mod_snd, type = 'pred', terms = c('pH'))
plot_model(mod_snd, type = 'pred', terms = c('sr'))