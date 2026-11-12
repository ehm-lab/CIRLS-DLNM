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
nsim <- 5000

# Confidence interval level
al <- .05
z <- qnorm(1 - al/2)

# Number of curves to show
nsamp <- 15

# Folder to store results
respath <- "simul1_DLM/results"

#--------------------
# Data-generating mechanism
#--------------------

#----- Parameters

# Lag range
maxlag <- 14

# Varying data-generating mechanism scenarios
dgmpars <- list(
  n = c(100, 1000, 10000, 100000),
  rr = c(1, 1.1, 1.2)
)

#----- Define some lag function families

# Decaying function
decay <- function(lag, maxlag, rr){
  y <- (lag <= maxlag) * (lag - maxlag)^2
  log(rr) * y / sum(y)
}

# Function with a peak
peak <- function(lag, pk, maxlag, rr){
  y <- (lag <= maxlag) * dnorm(lag, pk, (maxlag - pk) / 3.5)
  log(rr) * y / sum(y)
}

#----- Define the true LRFs used in the simulations

# Put functions into a list
lrfs <- list(
  
  # First one: short decay
  Short = function(lag, rr) decay(lag, maxlag = 3, rr),
  
  # Second one: short peak
  Peak = function(lag, rr) peak(lag, pk = 2, maxlag = maxlag, rr),
  
  # Third one: longer lag
  Long = function(lag, rr) decay(lag, maxlag = maxlag, rr)
)

#----- Initialise exposure variable

# Get exposure from london data (in cirls), and standardise
X <- london[[varname]]
X <- (X - min(X, na.rm = T)) / diff(range(X, na.rm = T)) * 10

# Get exposure history
seqlag <- 0:maxlag
Xhist <- sapply(seqlag, dplyr::lag, x = X)

#--------------------
# Models specification
#--------------------

#----- Cross-basis specification

# Parameters
cbpars <- list(lag = maxlag, argvar = list(fun = "lin"),
    arglag = list(fun = "ns", knots = c(1, 3, 7)))

# Expand crossbasis
cb <- do.call(crossbasis, c(list(x = X), cbpars))

#----- Constraints specification

# Put specification into list
conslist <- list(
  # Unconstrained
  Unconstrained = NULL,
  
  # Null from lag 7
  Bound = ~ bound(cb, dim = "lag", thr = 3),
  
  # Decreasing lags
  Decreasing = ~ shape(cb, dim = "lag", shape = "dec")
)
