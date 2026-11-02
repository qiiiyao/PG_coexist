## Numerical NFD in R

#
# @author: J.W.Spaak
# Numerically compute ND and FD for a model
# 

library(nleqslv)
library(numDeriv)

#### Main function: NFD_model ####

NFD_model = function(f, n_spec = 2, args = c(), monotone_f = TRUE, pars = NULL,
                     xtol = 1e-5){
  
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
  #       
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
  #       ND = (r_i - eta)/(\mu -eta)
  #   ``NO`` : ndarray (shape = n_spec)
  #       Niche overlapp of the species (NO = 1-ND)
  #   ``FD`` : ndarray (shape = n_spec)
  #       Fitness difference according to Spaak and De Laender 2020
  #       FD = fc/f0
  #   ``f0``: ndarray (shape = n_spec)
  #       no-competition growth rate, f(0)
  #   ``fc``: ndarray (shape = n_spec)
  #       no-niche growth rate f(\sum c_j^i N_j^(-i),0)
  #   ``eta``: ndarray (shape = n_spec)
  #       no-niche growth rate f(\sum c_j^i N_j^(-i),0)
  #       eta and fc are identical, but both are maintained for compatibility
  #   ``mu``: ndarray (shape = n_spec)
  #       intrinsic growth rate f(0,0)
  #       mu and f0 are identical, but both are maintained for compatibility
  #   ``F``: Fitness differences according to Spaak, Godoy and DeLaender
  #       F = -eta/(mu - eta)
  #   
  #   Raises:
  #       InputError:
  #           Is raised if system cannot automatically solve equations.
  #           Starting estimates for N_star and c should be passed.
  #   
  #   Examples:
  #       See "Example,compute NFD.py" and "Complicated examples for NFD.py"
  #       for applications for models
  #       See "Exp_plots.py" for application to experimental data
  #   
  #   Debugging:
  #       If InputError is raised the problem causing information is saved in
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

  pars <- preconditioner(f, args, n_spec, pars, xtol, monotone_f)

  # list of all species
  l_spec <- 1:n_spec  # In R, 1-based indexing
  
  # compute conversion factors
  conversions <- matrix(1, nrow = n_spec, ncol = n_spec)  # Initialize with ones
  
  for (i in l_spec) {
    for (j in l_spec) {
      if (i >= j) {  # c is assumed to be symmetric, c[i,i] = 1
        next  # Equivalent to 'continue' in Python
      }
      # Adjust the indexing for R (1-based indexing)
      conversion <- solve_c(pars, c(i, j), monotone_f, xtol = xtol)
      conversions[i,j] <- conversion
      conversions[j,i] <- 1/conversion
    }
  }
  
  
  ## Compute NO and FD
  NO <- numeric(n_spec)
  FD <- numeric(n_spec)
  
  for (i in l_spec) {
    sp <- c(i, l_spec[l_spec != i])
    
    if (all(conversions[i, sp[-1]] == 0)) {
      NO[i] <- 0
    } else {
      NO[i] <- NO_fun(pars, conversions[i, sp[-1]], sp)
    }
    
    FD[i] <- FD_fun(pars, conversions[i, sp[-1]], sp)
  }
  
  
  # prepare returning values
  pars$NO = NO
  pars$ND = 1-NO
  pars$FD = FD
  pars$c = conversions
  pars$f0 = pars$f(rep(0, n_spec)) # monoculture growth rate
  pars$fc = FD*pars$f0 # no niche growth rate
  
  # add new parameters according to Spaak, Godoy and De Laender 2021
  pars$eta = pars$fc
  pars$mu = pars$f0
  pars$F = -pars$eta/(pars$mu - pars$eta)
  
  return(pars)
  
  
}

#### Supplementary functions ####

##### preconditioner() function #####
preconditioner = function(f, args, n_spec, pars, xtol, monotone_f){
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
        stop(paste0("Function returns non-finite values at densities: (",
                    paste(N, collapse = ", "),
                    ")"))
      }
      return(do.call(f, c(list(N = N), args)))
    }
  }

  # Monoculture growth rate
  pars[["f0"]] <- pars$f(rep(0, n_spec))

  


  # c must be a positive real number
  if (any(!is.finite(pars[["c"]])) || any(pars[["c"]] <= 0) || !is.numeric(pars[["c"]])) {
    warning("Some entries in pars[['c']] were not positive real numbers. These are replaced with 1")
    pars[["c"]] <- Re(pars[["c"]])
    pars[["c"]][pars[["c"]] <= 0] <- 1
    pars[["c"]][!is.finite(pars[["c"]])] <- 1
  }
  
  # N_star initial guess must be a positive real number
  if (any(!is.finite(pars[["N_star"]])) || any(pars[["N_star"]] <= 0) || !is.numeric(pars[["N_star"]])) {
    warning("Some entries in pars[['c']] were not positive real numbers. These are replaced with 1")
    pars[["N_star"]] <- Re(pars[["N_star"]])
    pars[["N_star"]][pars[["N_star"]] <= 0] <- 1
    pars[["N_star"]][!is.finite(pars[["N_star"]])] <- 1
  }
  
  # numerically solve N_star equation
  for (i in 1:n_spec) {
    ind <- seq_len(n_spec) != i
    
    fn <- function(N) {
      N_full <- rep(0, n_spec)
      N_full[ind] <- N
      return(pars$f(N_full)[ind])
    }
    
    fsolve_result <- nleqslv(pars[["N_star"]][i, ind], fn, control = list(xtol = xtol))
    
    # estimate for equilibrium when species i is absent
    N_pre <- fsolve_result$x
    
    
    # Calculate the Jacobian manually using numerical differentiation
    # jacobian of the differential equation (not the per-capita growth rates)
    jac <- diag(x = N_pre, n_spec-1, n_spec-1)%*%jacobian(fn, N_pre)
    
    # check whether we found equilibrium
    if (max(abs(fsolve_result$fvec)) > xtol) {
      pars[[paste0("equilibrium found with spec", i, " absent")]] <- N_pre
      pars[["growth at found equilibrium"]] <- fsolve_result$fvec
      pars[["eigenvalues equilibrium"]] <- eigen(jac)$values
      pars[["fsolve output"]] <- fsolve_result
      stop(paste0("Not able to find resident equilibrium density, with species ", i, " absent. ",
                  "Please provide manually via the `pars` argument"))
    }
  
    # Check whether equilibrium is feasible, i.e. positive
    if (!all(N_pre > 0) || !all(is.finite(N_pre))) {
      pars[[paste0("equilibrium found with spec", i, " absent")]] <- N_pre
      pars[["growth at found equilibrium"]] <- info$fvec
      pars[["eigenvalues equilibrium"]] <- eigen(jac)$values
      pars[["fsolve output"]] <- info
      stop(paste0("Found equilibrium is not feasible (i.e. N* > 0), with species ", i, " absent. ",
                  "Please provide manually via the `pars` argument"))
    }
    
    # Check whether real part of eigenvalues is negative
    if (max(Re(eigen(jac)$values)) > 0) {
      pars[[paste0("equilibrium found with spec", i, " absent")]] <- N_pre
      pars[["growth at found equilibrium"]] <- info$fvec
      pars[["eigenvalues equilibrium"]] <- eigen(jac)$values
      pars[["fsolve output"]] <- info
      stop(paste0("Found equilibrium is not stable, with species ", i, " absent. ",
                  "Please provide manually via the `pars` argument"))
    }
    
    # Save equilibrium density and invasion growth rate
    pars[["N_star"]][i, ] <- append(N_pre, 0, i-1)
    pars[["r_i"]][i] <- pars$f(pars[["N_star"]][i, ])[i]
  }

  return(pars)
  
}


##### input_check() function #####

input_check = function(n_spec, f, args) {
  # check input on (semantical) correctness
  if (!(n_spec %% 1 == 0)) {
    stop("Number of species (`n_spec`) must be an integer")
  }
  
  # check whether `f` is a function
  tryCatch({
    f0 <- do.call(f, c(list(rep(0, n_spec)), args))
    if (length(f0) != n_spec) {
      stop("`f` must return an array of length `n_spec`")
    }
  }, error = function(e) {
    message("function call of `f` did not work properly")
    stop(e)
  })
  
  if (any(!is.finite(f0))) {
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
  if (pars$N_star[sp[1], sp[2]] == 0 || pars$N_star[sp[2], sp[1]] == 0) {
    return(c(0, 0))
  }
  NO_values <- c(NO_fun(pars, 1, sp), NO_fun(pars, 1, rev(sp)))
  # Do species interact?
  if (any(isTRUE(all.equal(NO_values, c(0, 0))))) {
    return(special_case(all.equal(NO_values, c(0, 0)), sp))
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
    return(c(conversion))
  }
  
  # If `f` is monotone, then the solution is unique, find it with a more robust method
  
  # Find interval for uniroot method
  a <- pars$c[sp[1], sp[2]]
  direction <- sign(inter_fun(a))
  
  if (direction == 0) {
    return(c(a)) # initial c_value is correct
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
  return(conversion) # Return c_i and c_j = 1/c_i
}

##### switch_niche() function #####
switch_niche <- function(N, sp, conversion = 0) {
    # switch the niche of sp[2:length(sp)] into niche of sp[1]
    N <- N # copy N to avoid modifying the original data
    N[sp[1]] <- N[sp[1]] + sum(conversion * N[sp[-1]], na.rm = TRUE)
    N[sp[-1]] <- 0
    return(N)
  }
  



##### FD_fun() function #####
FD_fun <- function(pars, conversion, sp) {
  # Compute the FD for species sp and conversion factor c
  f0 <- pars$f(switch_niche(pars$N_star[sp[1],], sp))[sp[1]]
  fc <- pars$f(switch_niche(pars$N_star[sp[1],], sp, conversion))[sp[1]]
  
  return(fc / f0)
}





##### NO_fun() function #####
NO_fun <- function(pars, conversion, sp) {
  # Compute NO for species sp and conversion factor c
  f0 <- pars$f(switch_niche(pars$N_star[sp[1],], sp))[sp[1]]
  fc <- pars$f(switch_niche(pars$N_star[sp[1],], sp, conversion))[sp[1]]
  
  if (f0 == fc) {
    return(sign(f0 - pars$r_i)[sp[1]] * Inf)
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