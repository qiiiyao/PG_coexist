
n_spec <- 25
A <- matrix(runif(n_spec * n_spec, 0, 0.7), n_spec, n_spec)
diag(A) <- 1
lambda <- runif(n_spec, 100, 200)
s <- runif(n_spec, 0,1)
g <- runif(n_spec, 0,1)

annual_plant <- function(N, lambda, s, g, A) {
  log((1-g)*s + lambda*g/(1 + A%*%(g*N)))
}

jacobian_annual_plant <- function(N, lambda, s, g, A){
  n_spec <- length(N)
  jac <- matrix(NA, n_spec, n_spec)
  basic <- ((1/((1-g)*s + lambda*g/(1 + A%*%(g*N))) # log part of derivative
             *(-lambda*g)/(1 + A%*%(g*N))^2)) # derivative of fraction
  for (i in 1:n_spec){
    for (j in 1:n_spec){
      jac[i,j] <- basic[i]*A[i,j]*g[j]
    }
  }
  return(jac)
}

args = list(lambda, s, g, A)
pars_up <- NFD_model_upgrade(annual_plant, n_spec, args = args, plot =T)
# compare to community with given jacobian
pars_up2 <- NFD_model_upgrade(annual_plant, n_spec, f_jacobian = jacobian_annual_plant,
                             dN_dt = 1e-6, equi_time = seq(100000), plot =T,
                             args = args)

# compute all invasion growth rates
r_i_all = matrix(NA, n_spec, n_spec)
for (i in 1:n_spec){
  r_i_all[i,] = annual_plant(pars_up$N_star[i,], lambda, s, g, A)
}

# growth rate of all present species must be small
print(max(abs(r_i_all[pars_up$N_star>0]))<1e-5)

# growth rate of all surving absent species must be negative, unless on diagonal
absent = pars_up$N_star == 0
diag(absent) = F
absent[, !pars_up$surv] = F
if (!any(absent)) print(max(r_i_all[absent])<1e-5)

# actual invasion growth rates must be according to survival
print(all((diag(r_i_all)>0) == pars_up$surv))

# check whether manual and automatic jacobian lead to same result
print(max(abs(pars_up$ND - pars_up2$ND))<1e-5)
print(max(abs(pars_up$FD - pars_up2$FD))<1e-5)
