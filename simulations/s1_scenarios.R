################################################################################
#
# Simulation study
# 1. Define simulation scenarios
#
################################################################################

#---------------------
# General parameters
#---------------------

# Number of simulations
nsim <- 5

# Common parameters
parlist <- list(
  n = c(500, 1000, 5000, 10000), # Number of cases
  s2 = c(50), # Noise level
  gamma = seq(-1, 1, by = .25), # Feasibility parameter
  conf = c(T, F), # Whether to add a confounder to the generated data
  df = c(3, 5, 10)
)

# Maximum lag used in all simulations
maxlag <- 21

# Confidence interval level
al <- .05
z <- qnorm(1 - al/2)

#--------------------
# Define possible associations
#--------------------

#----- Exposure-response functions

# Linear
xlin <- function(x) x

# Levelling off (air pollution)
xpoll <- function(x)

# Convex (temperature)
xtemp <- function(x) {
  coef <- c(0.2118881, 0.1406585, -0.0982663, 0.0153671, -0.0006265)
  as.numeric(outer(x,0:4,'^') %*% coef)
}

#----- Lag-response functions

# Decaying association
ldecay <- function(lag) exp(-lag / 2)

#----- Confounder model

# Estimate a seasonality with splines
m <- glm(death ~ ns(date, df = round(7 * nrow(london) / 365)), data = london, 
  family = "quasipoisson")

# Create a confounder predictor
conf <- predict(m, type = "terms") |> drop()

#--------------------
# Data-generating mechanisms
#--------------------

# Initialise lists containing data generating mechanisms
dgmlist <- list()

#----- DGM 1: distributed-lag LINEAR model
dgmlist[["dlm"]] <- quote(list(
  
  # Label for plotting
  lab = "DLM",
  
  # Exposure
  getX = "o3",
  
  # Specification of true association
  # fassoc = function(x, l, gamma = 1){
  #   feas <- (gamma + 1) * 21 / 2
  #   0.01 * xlin(x) * ldecay(feas * l / maxlag)
  # },
  fassoc = function(x, l, gamma = 1){
    0.01 * xlin(x) * ldecay(l) * gamma
  },
  
  # Crossbasis specification
  cbpars = list(lag = maxlag, argvar = list(fun = "lin"),
    arglag = list(fun = "ns", knots = logknots(maxlag, df = sc$df))),
  
  # Specification of the constraint
  cons = list(Unconstrained = NULL,
    Decreasing = ~ shape(cb, dim = "lag", shape = "dec"), 
    Bound = ~ bound(cb, dim = "lag")),
  
  # For prediction
  cen = 0, at = 1
))

