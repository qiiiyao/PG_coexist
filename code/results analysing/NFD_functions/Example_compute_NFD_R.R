# Author: J.W.Spaak
# Example how to compute the ND and FD for a given differential equation setting

# Number of species
n_spec <- 2
set.seed(6)

# Lotka–Volterra model
A <- matrix(runif(n_spec * n_spec, 0, 1), n_spec, n_spec)
diag(A) <- runif(n_spec, 1, 2)
mu <- runif(n_spec, 1, 2)

test_f <- function(N) {
  mu - A %*% N
}

# Compute relevant parameters with software (assuming NFD_model is available)
pars <- NFD_model(test_f, n_spec)
ND <- pars$ND
NO <- pars$NO
FD <- pars$FD
c <- pars$c

# Manual check for 2-species case
NO_check <- sqrt(c(A[1,2]*A[2,1]/A[2,2]/A[1,1],
                   A[1,2]*A[2,1]/A[2,2]/A[1,1]))
ND_check <- 1 - NO
FD_check <- 1 - rev(mu)/mu * sqrt(c(A[1,2]*A[1,1]/A[2,1]/A[2,2],
                                    A[2,1]*A[2,2]/A[1,2]/A[1,1]))
c_check <- sqrt(c(A[1,2]*A[2,2]/A[2,1]/A[1,1],
                  A[2,1]*A[1,1]/A[1,2]/A[2,2]))

# Print results
prec <- 4
cat("Results of two species case:\n\n")
cat("\tSoftware\t\tManual check\t\tRel. Difference\n\n")

cat("ND:\t", round(ND, prec), "\t", round(ND_check, prec), "\t",
    abs(ND - ND_check)/ND_check, "\n")
cat("NO:\t", round(NO, prec), "\t", round(NO_check, prec), "\t",
    abs(NO - NO_check)/NO_check, "\n")
cat("FD:\t", round(FD, prec), "\t", round(FD_check, prec), "\t",
    abs(FD - FD_check)/FD_check, "\n")
cat("c:\t", round(c[cbind(1:2, 2:1)], prec), "\t", round(c_check, prec), "\t",
    abs(c[cbind(1:2, 2:1)] - c_check)/c_check, "\n")


###############################################################################
# Multi-species case
n_spec <- 10
A <- matrix(runif(n_spec * n_spec, 0, 1), n_spec, n_spec)
diag(A) <- runif(n_spec, n_spec, n_spec + 1)
mu <- runif(n_spec, 1, 2)

test_f <- function(N, mu, A) {
  mu - A %*% N
}

pars <- NFD_model(test_f, n_spec, args = list(mu, A))
ND_m <- pars$ND
NO_m <- pars$NO
FD_m <- pars$FD
c_m <- pars$c

NO_check_m <- numeric(n_spec)
FD_check_m <- numeric(n_spec)

for (i in seq_len(n_spec)) {
  numerator <- 0
  denominator <- 0
  for (j in seq_len(n_spec)) {
    if (i == j) next
    numerator <- numerator + pars$N_star[i, j] * A[i, j]
    denominator <- denominator + pars$N_star[i, j] *
      sqrt(A[i, j]/A[j, i] * A[i, i] * A[j, j])
  }
  NO_check_m[i] <- numerator / denominator
  FD_check_m[i] <- 1 - denominator / mu[i]
}

print_function <- function(var, var_check, name, prec = 4) {
  rel_diff <- round(abs(var - var_check)/var_check, prec)
  var_r <- round(var, prec)
  var_check_r <- round(var_check, prec)
  cat(name, ":\t", var_r[1:2], "\t", var_check_r[1:2], "\t", rel_diff[1:2], "\n")
  for (i in seq(2, length(var) %/% 2)) {
    ind <- c(2*i - 1, 2*i)
    cat("\t", var_r[ind], "\t", var_check_r[ind], "\t", rel_diff[ind], "\n")
  }
  if (length(var) %% 2 == 1) {
    cat("\t", var_r[length(var)], "\t\t", var_check_r[length(var)], "\t\t",
        rel_diff[length(var)], "\n")
  }
  cat("\n")
}

cat("\n\nResults of multi species case:\n\n")
cat("\tSoftware\t\tManual check\t\tRel. Difference\n\n")
print_function(NO_m, NO_check_m, "NO", prec)
print_function(FD_m, FD_check_m, "FD", prec)
