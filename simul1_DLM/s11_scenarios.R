################################################################################
#
# Simulation study 1: DLM
# 1. Define simulation scenarios
#
################################################################################

source("packages.R")

#---------------------
# General simulation parameters
#---------------------

# Exposure variable to use
varname <- "o3"

# Number of simulations
nsim <- 10000

# Number of cases
n <- 1000

# Confidence interval level
al <- .05
z <- qnorm(1 - al/2)

# Number of curves to show
nsamp <- 20

# Folder to store results
respath <- "simul1_DLM/results"

#--------------------
# True lag-response functions
#--------------------

# Put functions into a list
lrfs <- list(
  
  # First one: short decay
  Short = function(lag) exp(-lag) / 3,
  
  # Second one: short peak
  Peak = function(lag) dnorm(lag, 2, 1.4) / 2,
  
  # Third one: longer lag
  Long = function(lag) exp(-lag / 10) / 11 - 0.022
  # Long = function(lag) log(14 - lag + 1) / 55
)


#--------------------
# Models specification
#--------------------

#----- Cross-basis specification

cbpars <- list(lag = 14, argvar = list(fun = "lin"),
    arglag = list(fun = "ns", knots = c(1, 3, 7)))

#----- Constraints specification

# Put specification into list
conslist <- list(
  # Unconstrained
  Unconstrained = NULL,
  
  # Null from lag 7
  Bound = ~ bound(cb, dim = "lag", thr = 7),
  
  # Decreasing lags
  Decreasing = ~ shape(cb, dim = "lag", shape = "dec")
)
