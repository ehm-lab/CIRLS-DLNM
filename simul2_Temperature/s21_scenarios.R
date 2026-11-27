################################################################################
#
# Simulation study 2
# 1. Define simulation scenarios
#
################################################################################

source("packages.R")

#---------------------
# General parameters
#---------------------

#----- For simulations

# Number of simulations
nsim <- 5000

# Confidence interval level
al <- .05
z <- qnorm(1 - al/2)

# Number of curves to show
nsamp <- 15

# Where to save results
respath <- "simul2_Temperature/results"

#--------------------
# Data-generating mechanism
#--------------------

#----- Parameters

# Exposure and lag range
varres <- 56
maxlag <- 21

# Varying data-generating mechanism scenarios
dgmpars <- list(
  n = c(100, 1000, 10000, 100000)
)

#----- Exposure

# We scale temperature on -20 - 35 range
X <- london$tmean
X <- (X - min(X, na.rm = T)) / diff(range(X, na.rm = T)) * 55 - 20

#----- Functions to generate association

# Exposure-response function (assumes X is on -20 to 35 C)
erf <- function(x) ifelse(x > 20,((x - 20) / 2.4)^2.5 / 450,
  ((20 - x) / 200)^1.5)

# Lag-response functions
ldecay <- function(lag) exp(-lag / 0.7)
lpeak <- function(lag) 4 * dchisq(lag, 6)

# Bi-dimensional exposure-lag-response
fassoc <- function(x, lag) erf(x) * 
  ifelse(x > 20, ldecay(lag), lpeak(lag))

#----- True surface

# Sequences
seqlag <- 0:maxlag
seqvar <- seq(-20, 35, length.out = varres)

# True surface
true <- outer(seqvar, seqlag, fassoc)
truelong <- c(true)

# True overall cumulative
ovtrue <- rowSums(true)

#----- Linear predictor

# Exposure history
Xhist <- sapply(seqlag, dplyr::lag, x = X)
  
# Compute cumulative effect
pred <- apply(Xhist, 1, function(hist) sum(fassoc(hist, seqlag)))

# #----- Add seasonal baseline
# 
# # Basis for time
# timebasis <- ns(london$date, df = round(8 * nrow(london) / 365.25))
# 
# # Baseline mortality
# m <- glm(death ~ timebasis, family = poisson, na.action = na.exclude, 
#   data = london)
# timeeff <- predict(m)
# 
# # Add to linear predictor
# pred <- pred + timeeff

#--------------------
# Model specification
#--------------------

#----- Cross-basis specification

# Basic specification
cbpars <- list(lag = maxlag, 
  argvar = list(fun = "bs", degree = 2),
  arglag = list(fun = "ns", knots = logknots(maxlag, nk = 3)))

# Varying specification
cblist <- list(
  Classic = list(knots = quantile(X, c(.1, .75, .9), na.rm = T)),
  # '5 df' = list(df = 5),
  # '7 df' = list(df = 7),
  '10 df' = list(df = 10)
)

# Centering for prediction
cen <- 20

#----- Constraints specification

# Put specification into list
conslist = list(
  
  # Unconstrained
  Unconstrained = NULL,
  
  # Increasing
  'Surface:increase' = ~ shape(cb, dim = "var", shape = "inc"),
  
  # Convex
  'Surface:convex' = ~ shape(cb, dim = "var", shape = "cvx"),
  
  # Convex but overall only
  'Overall:convex' = ~ shape(cb, dim = "var", shape = "cvx", overall = T)
  
)


