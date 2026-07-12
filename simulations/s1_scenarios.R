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
nsim <- 500

# Common parameters
parlist <- list(
  n = c(100, 1000, 10000, 100000),# Number of cases
  # fpar = -1:0:1,# seq(-1, 1, by = .25), # Feasibility parameter
  conf = F, # Whether to add a confounder to the generated data
  df = c(3, 5, 7, 10) # Degrees of freedom of the fitted model
)

# Maximum lag used in all simulations
maxlag <- 21

# Confidence interval level
al <- .05
z <- qnorm(1 - al/2)

# Number of curves to show
nsamp <- 10

#--------------------
# Define possible associations
#--------------------

#----- Exposure-response functions

# Linear
xlin <- function(x) x

# Levelling off (air pollution)
xpoll <- function(x) log(x + 1)

# Convex (temperature)
# xtemp <- function(x) {
#   coef <- c(0.2118881, 0.1406585, -0.0982663, 0.0153671, -0.0006265)
#   as.numeric(outer(x,0:4,'^') %*% coef)
# }
# xtemp <- function(x) ifelse(x > 8,((x - 8)/2.4)^2.5 / 90, ((8 - x)/ 200)^1.5)
xtemp <- function(x, cvx){
  basis <- bs(x, df = 7, degree = 2, int = T, Boundary.knots = c(0, 10))
  # b <- c(NA, .2, .05, 0, 0, .2, NA)
  b <- c(NA, NA, .05, 0, 0, .2, NA)
  b[2] <- cvx + 2 * b[3] - b[4]
  b[1] <- cvx + 2 * b[2] - b[3]
  b[7] <- cvx + 2 * b[6] - b[5]
  basis %*% b
}

#----- Lag-response functions

# Decaying association
ldecay <- function(lag) exp(-lag / 2)

# Long lag 
# lpeak1 <- function(lag, mu = 2, sc = 5) 5 * dnorm(lag, mu, sc)
lpeak1 <- function(lag, maxlag = 10) dbeta(
  (lag + maxlag / 10) / (1.1 * maxlag), 2, 5)
lpeak2 <- function(lag, pk = 0) 4 * dchisq(lag, pk + 2)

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
dgmlist[["DLM"]] <- quote(list(
  
  # Exposure
  getX = "o3",
  
  # Specification of true association
  # fassoc = function(x, l, gamma = 1){
  #   0.01 * xlin(x) * ldecay(l) * gamma
  # },
  # fassoc = function(x, l, gamma = 1){
  #   0.01 * xlin(x) * (lpeak1(l, sc = 7^(1 - gamma)))
  # },
  fassoc = function(x, l, fpar){
    0.01 * xlin(x) * lpeak1(l, fpar) / fpar
  },
  
  # Definition of "feasibility"
  fpar = list(lab = "Max Lag", ref = 10, dir = -1, 
    values = c(2, 5, 8, 10, 12, 15, 20)),
    # map = function(fpar) -8 * fpar + 10)
  
  # Crossbasis specification
  cbpars = list(lag = 10, argvar = list(fun = "lin"),
    arglag = list(fun = "ns", knots = logknots(10, df = sc$df))),
  
  # Specification of the constraint
  cons = list(Unconstrained = NULL,
    # Decreasing = ~ shape(cb, dim = "lag", shape = "dec"), 
    Bound = ~ bound(cb, dim = "lag")),
  
  # For prediction
  cen = 0, at = 1
))

#----- DGM 2: supralinear association
dgmlist[["Supralinear"]] <- quote(list(

  # Exposure
  getX = "o3",

  # Specification of true association
  # fassoc = function(x, l, fpar) 0.1 * (1 + gamma * xpoll(x)) * ldecay(l),
  fassoc = function(x, l, fpar) 0.01 * fpar * xpoll(x) * ldecay(l),
  
  # Definition of "feasibility"
  fpar = list(lab = "Increase", ref = 0, dir = 1, 
    values = seq(-1, 1, by = .25)),

  # Crossbasis specification
  cbpars = list(lag = 10, argvar = list(fun = "ns", df = sc$df),
    arglag = list(fun = "ns", knots = logknots(maxlag, nk = 3))),

  # Specification of the constraint
  cons = list(Unconstrained = NULL,
    Increasing = ~ shape(cb, dim = "var", shape = "inc"),
    'Overall increasing' = ~ shape(cb, dim = "var", shape = "inc", overall = T)),

  # For prediction
  cen = 0, at = seq(0, 10, by = .25)
))


#----- DGM 3: temperature association
dgmlist[["Temperature"]] <- quote(list(

  # Exposure
  getX = "tmean",

  # Specification of true association
  fassoc = function(x, l, fpar){
    0.1 * xtemp(x, fpar) *
      ifelse(x > 6, ldecay(l), lpeak2(l, pk = 4) / 4)
  },
  
  # Definition of "feasibility"
  fpar = list(lab = "Convexity", ref = 0, dir = 1, 
    values = seq(-1, 1, by = .25)),

  # Crossbasis specification
  cbpars = list(lag = maxlag, argvar = list(fun = "bs", df = sc$df),
    arglag = list(fun = "ns", knots = logknots(maxlag, nk = 3))),

  # Specification of the constraint
  cons = list(Unconstrained = NULL,
    Convex = ~ shape(cb, dim = "var", shape = "cvx"),
    'Overall convex' = ~ shape(cb, dim = "var", shape = "cvx", overall = T)),

  # For prediction
  cen = 6, at = seq(0, 10, by = .25)
))

