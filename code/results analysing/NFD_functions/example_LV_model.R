
n_spec <- 25
A <- matrix(runif(n_spec * n_spec, 0, 1), n_spec, n_spec)
diag(A) <- 1
mu <- rep(1, n_spec)

LV_model <- function(N, mu, A) {
  mu - A %*% N
}

A_jac = A
LV_jacobian<- function(N, mu = 0, A = A_jac) return(A)

pars = new.env()
args = list(mu, A)
pars_up2 <- NFD_model_upgrade(LV_model, n_spec, args = args, f_jacobian = LV_jacobian,
                             plot =T, N_min = 0.1, equi_dN_dt = 1e-5,
                             full_equi = c(0.1, 5))

pars <- pars_up

# compute all invasion growth rates
r_i_all = matrix(NA, n_spec, n_spec)
for (i in 1:n_spec){
  r_i_all[i,] = LV_model(pars_up$N_star[i,], mu, A)
}

# growth rate of all present species must be small
print(max(abs(r_i_all[pars_up$N_star>0]))<1e-5)

# growth rate of all surving absent species must be negative, unless on diagonal
absent = pars_up$N_star == 0
diag(absent) = F
absent[, !pars$surv] = F
print(max(r_i_all[absent])<1e-5)

# actual invasion growth rates must be according to survival
print(all((diag(r_i_all)>0) == pars_up$surv))

c_ij = matrix(NA, n_spec, n_spec)
# compute conversion factors manually
for (i in seq_len(n_spec)){
  for (j in seq_len(n_spec)){
    c_ij[i,j] = sqrt(abs(A[i, j]/A[j, i] / A[i, i] * A[j, j]))
  }
}
# are conversion factors computed correctly for all cases where species are present
print(max(abs((c_ij - pars_up$c)[pars$N_star*t(pars$N_star)!=0]))<1e-5)
print(max(abs((c_ij - pars_up$c)))<1e-5)

# compute eta manually
eta <- rep(NA, n_spec)
for (i in 1:n_spec){
  eta[i] = mu[i] - sum(pars_up$N_star[i,]*c_ij[i,])*A[i,i]
}

print(all(abs(eta - pars_up$eta)<1e-5)) # compare eta
print(all(abs(mu - pars_up$mu)<1e-5)) # compare mu

ND = (diag(r_i_all) - eta)/(mu - eta)
FD = (0 - eta)/(mu - eta)

print(all(abs(ND - pars_up$ND)<1e-5))
print(all(abs(FD - pars_up$FD)<1e-5))

