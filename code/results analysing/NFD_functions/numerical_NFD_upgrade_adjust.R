## Numerical NFD in R
#
# @author: J.W.Spaak
# Numerically compute ND and FD for a model
# 

library(nleqslv)
library(numDeriv)
library(deSolve)

#### Main function: NFD_model ####

NFD_model_upgrade = function(f, n_spec = 2, args = c(), monotone_f = TRUE,
                             pars = NULL, f_jacobian = NULL,
                             xtol = 1e-8, equi_time = seq(1000), dN_dt = 1e-2,
                             N_min = 1e-3, full_equi = NULL, N_tol = 1e-3,
                             plot = F){
  ##### Description ####
  #   Compute the ND and FD for a differential equation f
  #   
  #   Compute the niche difference (ND), niche overlap (NO), 
  #   fitness difference(FD) and conversion factors (c)
  #   
  #   Parameters
  #   -----------
  #   f : callable ``f(N, *args)``
  #       Percapita growth rate of the species.
  #       1/N dN/dt = f(N)
  #       
  #   n_spec : int, optional, default = 2
  #       number of species in the system
  #   args : tuple, optional
  #       Any extra arguments to `f`
  #   monotone_f : boolean or array of booleans (length: n_spec), default = True
  #       Whether ``f_i(N_i,0)`` is monotonely decreasing in ``N_i``
  #       Can be specified for each function separately by passing an array.
  #   pars : dict, default {}
  #       A dictionary to pass arguments to help numerical solvers.
  #       The entries of this dictionary might be changed during the computation
  #       
  #       ``N_star`` : ndarray (shape = (n_spec, n_spec))
  #           N_star[i] starting guess for equilibrium density with species `i`
  #           absent. N_star[i,i] is set to 0 
  #       ``r_i`` : ndarray (shape = n_spec)
  #           invsaion growth rates of the species
  #       ``c`` : ndarray (shape = (n_spec, n_spec))
  #           Starting guess for the conversion factors from one species to the
  #           other. `c` is assumed to be symmetric an only the uper triangular
  #           values are relevant
  #   xtol: float, default 1e-10
  #       Precision requirement of solving
  #   equi_time: vector, default seq(1000)
  #       Time for which ode maximally tries to find equilibrium
  #       Increase this if equilibrium is not found automatically
  #    dN_dt: float, default 1e-2
  #       Precision after which ode solver thinks equilibrium is found
  #       Decrease if equilibrium is not found automatically
  #    N_min, float, default 1e-3
  #        Exctintion threshhold, species below this density are assumed to be
  #        extinct. Change if you expect very low or very high equilibrium densities
  #    full_equi, array of float or NULL, default NULL
  #        Initial guess for equilibrium of full community.
  #    plot, boolean, default = FALSE
  #        If set to TRUE, will plot the resulting niche and fitness differences
  #   Returns
  #   -------
  #   pars : dict
  #       A dictionary with the following keys: 
  #           
  #   ``N_star`` : ndarray (shape = (n_spec, n_spec))
  #       N_star[i] equilibrium density with species `i`
  #       absent. N_star[i,i] is 0
  #   ``r_i`` : ndarray (shape = n_spec)
  #       invasion growth rates of the species
  #   ``c`` : ndarray (shape = (n_spec, n_spec))
  #       The conversion factors from one species to the
  #       other. 
  #   ``ND`` : ndarray (shape = n_spec)
  #       Niche difference of the species to the other species
  #       ND = (r_i - eta)/(mu -eta)
  #   ``FD`` : ndarray (shape = n_spec)
  #       Fitness difference according to Spaak et al. 2021
  #       FD = (0 - eta)/(mu - eta)
  #   ``eta``: ndarray (shape = n_spec)
  #       no-niche growth rate f(\sum c_j^i N_j^(-i),0)
  #       eta and fc are identical, but both are maintained for compatibility
  #   ``mu``: ndarray (shape = n_spec)
  #       intrinsic growth rate f(0,..., 0)
  #   ``surv``: ndarray (shape = n_spec, type = bool)
  #       Boolean array which is TRUE for surviving species and F for absent species
  #   
  #   Raises:
  #       InputError:
  #           Is raised if system cannot automatically solve equations.
  #           Starting estimates for N_star and c should be passed.
  #   
  #   Examples:
  #       See "Example,compute NFD.R"
  #   
  #   Debugging:
  #       If an Error is raised the problem causing information is saved in
  #       pars.
  #       To access it rerun the code in the following way (or similar)
  #           
  #       pars = new.env()
  #       pars = NFD_model(f, pars = pars)
  #       print(as.list(pars))
  #       
  #       pars will then contain additional information
  #       
  #   Literature:
  #   "Intuitive and broadly applicable definitions of 
  # niche and fitness differences", J.W.Spaak, F. deLaender
  #   DOI: https://doi.org/10.1101/482703 
  #   

  ##### Code ####
  if (n_spec == 1){
    # species case, single species are assumed to have ND = 1
    stop(
      paste("ND and FD are not (properly) defined for a single",
            "species community.",
            "If needed assign manualy ND = 1 and FD = 0 for this case", 
            sep = "\n"))
  }
  
  # check whether all input is parsed correctly
  input_check(n_spec, f, args)
  
  pars <- preconditioner_upgrade(f, args, n_spec, pars, xtol, monotone_f)
  pars$xtol <- xtol
  pars$n_spec = n_spec
  equi_args <- list(time = equi_time,
                    dN_dt = dN_dt,
                    N_min = N_min,
                    xtol = xtol)
  
  # if no equilibrium estimate is provided, guess all being 1
  if (is.null(full_equi)) full_equi <- rep(1, n_spec)
  equi <- find_equi(full_equi, rep(T, n_spec), pars, equi_args)
  # did we find the equilibrium
  surv <- equi$equi != 0 # all surviving species
  
  # store which species survive
  pars$surv <- surv
  pars$equi <- equi
  
  # invasion community for all non-surviving species is the full community
  if (any(!surv)){
    pars$N_star[!surv,] = matrix(equi$equi, sum(!surv), n_spec, byrow =T)
  }
  ind_surv <- seq(n_spec)[surv] # indices of surviving species
  # find other equilibria
  for (i in ind_surv){
    # find the resident community of the absent species
    pres_temp <- surv
    pres_temp[i] = F # remove focal species
    equi_temp <- find_equi(pars$N_star[i,pres_temp], pres_temp, pars, equi_args)
    pars$N_star[i,] = equi_temp$equi
  }
  
  # for each species compute the invasion growth rate
  for (i in 1:n_spec){
    pars$r_i[i] = pars$f(pars$N_star[i,])[i]
  }
  if (any((pars$r_i>0) != surv)) stop(paste0(
    "Automatically computed equilibria lead to wrong coexistence.",
    "To solve this problem, please provide equilibrium estimates ",
    "via `pars$N_star` argument. Alternatively, please increase equi_time, ",
    "decrease N_min, and/or decrease dN_dt."))
  
  if (any((pars$N_star >0) & (pars$N_star<N_min))){
    warning(paste0("Some species have equilibrium density below proposed minimal density ",
            "`N_min`. This may be fine but please double check.",
            "Decreasing `N_min` will likely get rid of this warning."))
  }
  # list of all species
  l_spec <- 1:n_spec
  # compute conversion factors
  conversions <- matrix(1, nrow = n_spec, ncol = n_spec)  # Initialize with ones
  
  for (i in 1:n_spec) {
    for (j in 1:n_spec) {
      if (i >= j) {  # c is assumed to be symmetric, c[i,i] = 1
        next  # Equivalent to 'continue' in Python
      }
      
      # if one species is absent, use jacobian method
      if ((pars$N_star[i,j] == 0) ||
          (pars$N_star[j,i] == 0)){
        conversion <- solve_c_absent(pars, c(i,j), monotone_f, f_jacobian, args)
      }
      else{
        conversion <- solve_c(pars, c(i, j), monotone_f, xtol = xtol)
      }
      conversions[i,j] <- conversion[1]
      conversions[j,i] <- conversion[2]
    }
  }
  pars$c <- conversions
  
  ## Compute NO and FD
  pars$eta <- numeric(n_spec)
  
  for (i in l_spec) {
    sp <- c(i, l_spec[l_spec != i])
    pars$eta[i] <- pars$f(switch_niche(pars$N_star[i,], sp,
                                       pars$c[i,-i]))[i]
  }
  
  # prepare returning values
  pars$ND = (pars$r_i - pars$eta)/(pars$mu - pars$eta)
  pars$FD = (0-pars$eta)/(pars$mu - pars$eta)
  
  if (plot) plot_NFD(pars)
  
  return(pars)
  
  
}

#### Supplementary functions ####

##### preconditioner() function #####
preconditioner_upgrade = function(f, args, n_spec, pars, xtol, monotone_f){
  ###### Description ######
  
  # Returns equilibria densities and invasion growth rates for system `f`
  #   
  #   Parameters
  #   -----------
  #   same as `find_NFD`
  #           
  #   Returns
  #   -------
  #   pars : dict
  #       A dictionary with the keys:
  #       
  #       ``N_star`` : ndarray (shape = (n_spec, n_spec))
  #           N_star[i] is the equilibrium density of the system with species 
  #           i absent. The density of species i is set to 0.
  #       ``r_i`` : ndarray (shape = n_spec)
  #           invsaion growth rates of the species
  #   
  
  
  if(is.null(pars)){
    pars = list()
  }
  pars$n_spec = n_spec
  pars_def = list("c" = matrix(1, n_spec, n_spec),
                  "r_i" = numeric(n_spec),
                  "N_star" = matrix(1, n_spec,n_spec))
  
  
  warn_string <- "pars[%s] must be array with shape %s. The values will be computed automatically"
  
  # check given keys of pars for correctness
  for (key in names(pars_def)) {
    tryCatch({
      if (is.null(pars[[key]])) {
        # key not present in `pars`
        pars[[key]] <- pars_def[[key]]
      } else if (!is.numeric(pars[[key]])) {
        # `pars[[key]]` isn't an array 
        pars[[key]] <- pars_def[[key]]
        warning(sprintf(warn_string, key, paste(dim(pars_def[[key]]), collapse = " ")))
      } else if (!all(dim(as.matrix(pars[[key]])) == dim(as.matrix(pars_def[[key]])))) {
        # `pars` doesn't have expected shape
        pars[[key]] <- pars_def[[key]]
        warning(sprintf(warn_string, key, paste(dim(pars_def[[key]]), collapse = " ")))
      }
    }, error = function(e) {
      # Handle unexpected errors
      pars[[key]] <- pars_def[[key]]
      warning(sprintf(warn_string, key, paste(dim(pars_def[[key]]), collapse = " ")))
    })
  }
  
  
  pars$f <- function(N) {
    # Allow passing infinite species densities to per capita growth rate
    if (any(is.infinite(N))) {
      return(rep(-Inf, length(N)))
    } else {
      N <- N
      N[N < 0] <- 0 # Function might be undefined for negative densities
      growth  = do.call(f, c(list(N = N), args))
      if(!(all(is.finite(growth)))){
        pars$N_error <- N
        pars$f_error <- growth
        stop(paste0("Function returns non-finite values at densities: (",
                    paste(N, collapse = ", "),
                    ")"))
      }
      return(do.call(f, c(list(N = N), args)))
    }
  }
  
  # Monoculture growth rate
  pars$mu <- pars$f(rep(0, n_spec))
  
  # c must be a positive real number
  if (any((!is.finite(pars$c)) |
          (pars$c <= 0))) {
    warning("Some entries in pars[['c']] were not positive real numbers. These are replaced with 1")
    pars[["c"]] <- Re(pars[["c"]])
    pars[["c"]][pars[["c"]] <= 0] <- 1
    pars[["c"]][!is.finite(pars[["c"]])] <- 1
  }
  
  # N_star initial guess must be a positive real number
  if (any((!is.finite(pars$N_star)) 
          | (pars$N_star < 0))){
    warning("Some entries in pars[['N_star']] were not positive real numbers. These are replaced with 1")
    pars[["N_star"]] <- Re(pars[["N_star"]])
    pars[["N_star"]][pars[["N_star"]] <= 0] <- 1
    pars[["N_star"]][!is.finite(pars[["N_star"]])] <- 1
  }
  
  
  
  
  return(pars)
  
}

find_equi <- function(N_start, present, pars, equi_args){
  
  # when to stop numerical integration
  stop_ode <- function(t, N, parms){
    N_all <- rep(0, pars$n_spec) # add densities of absent species
    N_all[present] = N
    stop_cond <- (abs(pars$f(N_all))<equi_args$dN_dt |# is species close to equilibrium?
                    (N_all<equi_args$N_min & # or low density and negative growth rate
                       pars$f(N_all)<0) |
                    (!present)) # or simply absent
    # returns 0 if all species are at equilibrium        
    1 - min(stop_cond)
  }
  
  # convert per-capita growth rate to actual growth rate
  ode_fun <- function(t, N, nothing ){
    N_all <- rep(0, pars$n_spec) # add densities of absent species
    N_all[present] = N
    # use actual growth rates, not per-capita
    return(list(pars$f(N_all)[present]*N)) # only return present species
  }
  
  if (!stop_ode(0, N_start, nothing)){
    # initial estimate already close to equilibrium
    N_pre = rep(0, pars$n_spec)
    N_pre[present] = N_start
  }
  else{
    out <- ode(N_start, equi_args$time, ode_fun, parms = list(),
               rootfun = stop_ode)
    # fill in approximate equilibrium
    N_pre = rep(0, pars$n_spec)
    N_pre[present] = out[nrow(out), 2:ncol(out)]
  }
  
  # remove all absent species from equilibrium
  present_new = N_pre>equi_args$N_min
  N_pre[!present_new] <- 0 # remove species that went extinct
  fsolve_fun <- function(N){
    N_all <- rep(0, pars$n_spec) # add densities of absent species
    N_all[present_new] = N
    # use actual growth rates, not per-capita
    return(N*pars$f(N_all)[present_new]) # only return present species
  }
  
  # check result using root finder close to end of ODE function
  fsolve_result <- nleqslv(N_pre[present_new], fsolve_fun,
                           control = list(ftol = equi_args$xtol,
                                          xtol = equi_args$xtol))
  
  # estimate for equilibrium when species i is absent
  N_pre[present_new] <- fsolve_result$x
  
  # Calculate the Jacobian manually using numerical differentiation
  # jacobian of the differential equation (not the per-capita growth rates)
  jac <- numDeriv::jacobian(fsolve_fun, N_pre[present_new])
  
  # species that were present in simulation, but went extinct
  extinct = !present_new # all species absent in N_pre
  # species that were initially not present are removed from extinct
  extinct[!present] = F 
  equi_found <- (max(abs(pars$f(N_pre)[present_new])<equi_args$xtol) # is an equilibrium
                 & all(N_pre[present_new] > 0) # is feasible
                 & all(is.finite(N_pre)) # isn't nonsense
                 & max(Re(eigen(jac)$values)) < 0 # is stable
                 & all(pars$f(N_pre)[extinct] < 0) # absent species can't invade
  )
  
  if (!(equi_found)){
    plot_equi(out, N_pre, present_new, present, equi_args)
    com = ifelse(all(present), "full-",
                 paste0("-", (1:pars$n_spec)[!present], " "))
    stop(paste0("Could not find automatical equilibrium for ", com, "community. ",
                "Please check plot. To solve this problem, please provide ",
                "equilibrium estimates via `pars$N_star` or `full_equi` argument. ",
                "Alternatively, please increase equi_time, decrease N_min,
                and/or decrease dN_dt."))
  }
  
  return(list(equi = N_pre, equi_found = equi_found, jac = jac,
              no_invasion = pars$f(N_pre),
              present = present))
  
}

plot_equi <- function(out, equi, present_new, present, equi_args){
  com = ifelse(all(present), "full-",
               paste0("-", (1:pars$n_spec)[!present], " "))
  plot(NA, xlim = range(out[,1]),
       ylim = c(equi_args$N_min/100, max(out[,2:ncol(out)])*1.5),
       log = "y", main = paste0(com, "community"), xlab = "Time", ylab = "Density")
  for (i in 2:ncol(out)){
    lines(out[,1], out[,i], col = ifelse(present_new[i-1], "black", "red"))
    points(max(out[,1]), equi[i])
  }
  abline(h = equi_args$N_min, col = "red")
}

solve_c_absent <- function(pars, sp, monotone_f, f_jacobian, args){
  # first define niche overlap function
  if (pars$N_star[sp[1], sp[2]] == 0){
    # compute jacobian at invasion growth rate
    if (is.null(f_jacobian)){
      side = rep(NA, pars$n_spec)
      side[sp] = 1 # avoid evaluating negative densities
      jac = numDeriv::jacobian(pars$f, pars$N_star[sp[1],], side = NULL)}
    else jac = do.call(f_jacobian, c(list(N = pars$N_star[sp[1],]), args))
    NO_fun_i <- function(c_ij){
      return(1/c_ij*jac[sp[1], sp[2]]/jac[sp[1], sp[1]])
    }
  }
  else{
    NO_fun_i <- function(c_ij){
      NO_fun(pars, c_ij, sp)
    }
  }
  
  if (pars$N_star[sp[2], sp[1]] == 0){
    # compute jacobian at invasion growth rate
    if (is.null(f_jacobian)){
      side = rep(NA, pars$n_spec)
      side[sp] = 1 # avoid evaluating negative densities
      jac = numDeriv::jacobian(pars$f, pars$N_star[sp[2],], side = side)}
    else jac = do.call(f_jacobian, c(list(N = pars$N_star[sp[2],]), args))
    NO_fun_j <- function(c_ij){
      return(1/c_ij*jac[sp[2], sp[1]]/jac[sp[2], sp[2]])
    }
  }
  else{
    NO_fun_j <- function(c_ij){
      NO_fun(pars, c_ij, rev(sp))
    }
  }
  
  inter_fun <- function(conversion) {
    return(abs(NO_fun_i(conversion)) - abs(NO_fun_j(1/conversion)))
  }
  
  # find solution to niche overlap
  conversion <- nleqslv(pars$c[sp[1], sp[2]], inter_fun, control = list(xtol = pars$xtol))$x
  
  return(c(conversion, 1/conversion))
}

####### identical to other code:
input_check = function(n_spec, f, args) {
  # check input on (semantical) correctness
  if (!(n_spec %% 1 == 0)) {
    stop("Number of species (`n_spec`) must be an integer")
  }
  
  # check whether `f` is a function
  tryCatch({
    mu <- do.call(f, c(list(rep(0, n_spec)), args))
    if (length(mu) != n_spec) {
      stop("`f` must return an array of length `n_spec`")
    }
  }, error = function(e) {
    message("function call of `f` did not work properly")
    stop(e)
  })
  
  if (any(!is.finite(mu))) {
    stop("For some species f(0) seems to be not defined.")
  }
  
  # returns nothing
  return()
}
##### solve_c() function #####
solve_c <- function(pars, sp = c(1, 2), monotone_f = TRUE, xtol = 1e-10) {
  
  ###### Description ######
  
  # Find the conversion factor c for species sp
  #   
  #   Parameters
  #   ----------
  #   pars : dict
  #       Containing the N_star and r_i values, see `preconditioner`
  #   sp: array-like
  #       The two species to convert into each other
  #       
  #   Returns
  #   -------
  #   c : float, the conversion factor c_sp[0]^sp[1]
  # 
  
  ###### Code ######
  # Check for special cases first
  NO_values <- c(NO_fun(pars, 1, sp), NO_fun(pars, 1, rev(sp)))
  # Do species interact?
  if (any(NO_values == c(0,0))) {
    return(special_case(NO_values == c(0,0), sp))
  }
  
  
  # Has one species reached minimal growth rate?
  if (any(is.infinite(NO_values))) {
    return(special_case_mort(is.infinite(NO_values), sp))
  }
  
  # Define the function to be solved
  inter_fun <- function(conversion) {
    NO_ij <- abs(NO_fun(pars, conversion, sp))
    NO_ji <- abs(NO_fun(pars, 1 / conversion, rev(sp)))
    return(NO_ij - NO_ji)
  }
  
  # Use a generic numerical solver when `f` is not monotone
  if (!monotone_f) {
    conversion <- nleqslv(pars$c[sp[1], sp[2]], inter_fun, control = list(xtol = xtol))$x
    if (abs(inter_fun(conversion)) > xtol) {
      pars$`c found by nleqslv` <- conversion
      stop(paste0("Not able to find c_", sp[1], "^", sp[2], ".",
                  " Please pass a better guess for c_i^j via the `pars` argument"))
    }
    return(c(conversion, 1/conversion))
  }
  
  # If `f` is monotone, then the solution is unique, find it with a more robust method
  
  # Find interval for uniroot method
  a <- pars$c[sp[1], sp[2]]
  direction <- sign(inter_fun(a))
  if (direction == 0) {
    return(c(a, 1/a)) # initial c_value is correct
  }
  
  fac <- 2^direction
  if (!is.finite(direction)) {
    pars$`function inputs` <- lapply(list(sp, rev(sp)), function(es) {
      sapply(c(0, a, 1 / a), function(conversion) switch_niche(pars$N_star[es[1]], es, conversion))
    })
    pars$`function outputs` <- sapply(pars$`function inputs`, function(inp) pars$f(inp))
    stop("Function `f` seems to be returning nonfinite values")
  }
  
  b <- as.numeric(a * fac)
  
  while (sign(inter_fun(b)) == direction) {
    a <- b
    b <- b * fac
    if (!((2 * a == b) || (2 * b == a)) || sign(b - a) != direction) {
      stop(paste0("Not able to find c_", sp[1], "^", sp[2], ".",
                  " Please pass a better guess for c_i^j via the `pars` argument",
                  ". Please also check for non-positive entries in pars$c"))
    }
  }
  
  # Solve the equation using uniroot
  conversion <- tryCatch({
    uniroot(inter_fun, interval = c(a, b), tol = xtol)$root
  }, error = function(e) {
    stop("Function does not seem to be monotone. Please run with `monotone_f = FALSE`")
  })
  
  # Test whether c actually is correct
  if (conversion == 0 || inter_fun(conversion) > xtol) {
    pars$c[sp[1], sp[2]] <- conversion
    stop(paste0("Not able to find c_", sp[1], "^", sp[2], ".",
                " Please pass a better guess for c_i^j via the `pars` argument"))
  }
  return(c(conversion, 1/conversion)) # Return c_i and c_j = 1/c_i
}

##### switch_niche() function #####
switch_niche <- function(N, sp, conversion = 0) {
  # switch the niche of sp[2:length(sp)] into niche of sp[1]
  N <- N # copy N to avoid modifying the original data
  N[sp[1]] <- N[sp[1]] + sum(conversion * N[sp[-1]], na.rm = TRUE)
  N[sp[-1]] <- 0
  return(N)
}

##### NO_fun() function #####
NO_fun <- function(pars, conversion, sp) {
  # Compute NO for species sp and conversion factor c
  f0 <- pars$f(switch_niche(pars$N_star[sp[1],], sp))[sp[1]]
  fc <- pars$f(switch_niche(pars$N_star[sp[1],], sp, conversion))[sp[1]]
  
  # lower than detection limit?
  if ((abs(f0-fc)< pars$xtol) && (abs(f0 - pars$r_i[sp[1]])<pars$xtol)){return(NaN)}
  if(abs(f0-fc) < pars$xtol){
    return(sign(f0 - pars$r_i[sp[1]])[sp[1]] * Inf)
  }
  return((f0 - pars$r_i[sp[1]]) / (f0 - fc))
}


##### special_case() function #####
special_case <- function(no_comp, sp) {
  # Return c for special case where one species is not affected by competition
  
  # Print warning message
  warning(sprintf("Species %d and %d do not seem to interact. This may result in nonfinite c, ND and FD values.", sp[1], sp[2]))
  if (all(no_comp)) {
    return(c(0, 0))  # Species do not interact at all, c set to zero
  } else if (all(no_comp == c(TRUE, FALSE))) {
    return(c(0, Inf))  # Only first species affected
  } else if (all(no_comp == c(FALSE, TRUE))) {
    return(c(Inf, 0))  # Only second species affected
  }
}

##### special_case_mort() function #####
special_case_mort <- function(mort, sp) {
  # Return c for special case where one species is not affected by itself
  
  # Print warning message
  warning(sprintf("Species %d or %d reached mortality rate. This may result in nonfinite c, ND and FD values.", sp[1], sp[2]))
  
  if (all(mort)) {
    return(c(0, 0))  # Both species have reached mortality rate
  } else if (all(mort == c(TRUE, FALSE))) {
    return(c(Inf, 0))  # Only first species affected
  } else if (all(mort == c(FALSE, TRUE))) {
    return(c(0, Inf))  # Only second species affected
  }
}

plot_NFD <- function(pars){
  xlim = range(c(pars$ND, -0.1, 1.1))
  
  plot(pars$ND, pars$FD, xlim = range(c(pars$ND, -0.1, 1.1)),
       ylim = range(c(pars$FD, -0.1, 1.1)),
       xlab = "Niche differences", ylab = "Fitness differences",
       col = "red")
  points(pars$ND[pars$surv], pars$FD[pars$surv], col = "black")
  abline(h = c(0,1))
  abline(v = c(0,1))
  abline(0, 1, col = "red")
}
