################################################################################
#
# Application
#
################################################################################

source("packages.R")
source("functions.R")

#------------------
# Data loading
#------------------

# Load the data, with appropriate classes
d <- read.csv("applications/Ancona.csv", check.names = "F",
  colClasses = c(date = "Date"))

# Number of years of data
ny <- round(nrow(d) / 365.25)

#------------------
# General parameters
#------------------

#----- Analysis

# Outcome variable
y <- select(d, starts_with("deaths")) |> rowSums()

# Number of degrees of freedom / year for seasonal component
dfs <- 7

# To predict temperature
per <- quantile(d$tmean, 
  c(seq(0, 1, by = .1), 2:98, seq(99, 100, by = .1)) / 100)

# For MMT
mmtrng <- quantile(d$tmean, c(.25, .99))
mmtind <- which(between(per, mmtrng[1], mmtrng[2]))

#------------------
# Fit various models
#------------------

#----- Model specification

# Put models in list
modlist <- list(

  # Fully unconstrained "classic" model
  'Unconstrained' = list(
    dlp = crossbasis(d$pm10, lag = 7, argvar = list(fun = "lin"), 
      arglag = list(fun = "ns", knots = logknots(7, nk = 2))),
    cbt = crossbasis(d$tmean, lag = 21, argvar = list(fun = "bs", degree = 2, 
        knots = quantile(d$tmean, c(.1, .75, .9))),
      arglag = list(fun = "ns", knots = logknots(21, nk = 3))),
    cons = NULL,
    nmp = "Natural splines (2 log-knots)\nUnconstrained",
    nmt = "Classic parametrisation\nUnconstrained"
  ),
  
  # Constrained model with "classic" parametrisation
  'Constrained - Classic' = list(
    dlp = crossbasis(d$pm10, lag = 7, argvar = list(fun = "lin"), 
      arglag = list(fun = "ns", knots = logknots(7, nk = 2))),
    cbt = crossbasis(d$tmean, lag = 21, argvar = list(fun = "bs", degree = 2, 
        knots = quantile(d$tmean, c(.1, .75, .9))),
      arglag = list(fun = "ns", knots = logknots(21, nk = 3))),
    cons = ~ bound(dlp, dim = "lag") + 
      shape(cbt, dim = "var", shape = "cvx", overall = T),
    nmp = "Natural splines (2 log-knots)\nBoundary",
    nmt = "Classic parametrisation\nOverall:convex"
  ),
  
  # Constrained highly complex models
  'Constrained - Complex' = list(
    dlp = crossbasis(d$pm10, lag = 14, argvar = list(fun = "lin"), 
      arglag = list(fun = "ns", knots = logknots(14, nk = 3))),
    cbt = crossbasis(d$tmean, lag = 21, 
      argvar = list(fun = "bs", degree = 2, df = 10),
      arglag = list(fun = "ns", knots = logknots(21, nk = 3))),
    cons = ~ bound(dlp, dim = "lag") + 
      shape(cbt, dim = "var", shape = "cvx", overall = T),
    nmp = "Natural splines (3 log-knots)\nBoundary",
    nmt = "ERF: 10 degrees of freedom\nOverall:convex"
  ),
  
  # Alternative constraints on highly complex models
  'Alternative - Complex' = list(
    dlp = crossbasis(d$pm10, lag = 14, argvar = list(fun = "lin"), 
      arglag = list(fun = "strata", breaks = c(1, 3, 7, 11))),
    cbt = crossbasis(d$tmean, lag = 21, 
      argvar = list(fun = "bs", degree = 2, df = 7),
      arglag = list(fun = "ns", knots = logknots(21, nk = 3))),
    cons = ~ shape(dlp, dim = "lag", shape = "pos") + 
      shape(cbt, dim = "var", shape = "inc", overall = T, range = c(25, Inf)) + 
      shape(cbt, dim = "var", shape = "dec", overall = T, range = c(-Inf, 10)),
    nmp = "Strata (4 breaks)\nPositive",
    nmt = "ERF: 10 degrees of freedom\nOverall:Decreasing/Increasing"
  )
)

#----- Loop to fit

# Go through constraints
modres <- foreach(mod = modlist) %do% {
  
  # Extract crossbasis objects
  dlp <- mod$dlp
  cbt <- mod$cbt
  
  # Fit model
  m <- glm(y ~ dlp + cbt + ns(date, df = round(dfs * ny)) + dow, data = d, 
    family = "quasipoisson", method = "cirls.fit", constr = mod$cons)
  
  # Extract LRF for poll
  lrfp <- crosspred(dlp, m, at = 10)
  
  # Extract surface for temperature
  cpt <- crosspred(cbt, m, at = per, cen = 15)
  cen <- cpt$predvar[mmtind][which.min(cpt$allfit[mmtind])]
  cpt <- crosspred(cbt, m, at = per, cen = cen)
  
  # Degrees of freedom and AIC
  nuisdf <- sum(!is.na(coef(m)[!grepl("(dlp)|(cbt)", names(coef(m)))]))
  df <- edf(m)
  aic <- qAIC(m)
  
  # Return
  list(lrfp = lrfp, cpt = cpt, df = df[3] - nuisdf - 1, qaic = aic)
}

#----- Some results

# Check dfs
sapply(modres, "[[", "df")

# Check qAIC
sapply(modres, "[[", "qaic")

#------------------
# Plot
#------------------

#----- Parameters and initialisation

# Color palette
modpal <- scico(length(modlist), palette = "glasgow", end = .8)

# Limits of plots
lrfplim <- c(0.98, 1.03)
ovtlim <- c(.7, 5)

# Initialise pdf
pdf("manuscript/figures/Fig4.pdf", height = 10, width = 6)

# Matrix of plots
layout(matrix(seq_len(length(modres) * 2), ncol = 2, byrow = T))

# Loop over models
for (i in seq_along(modres)){
  
  #----- Plot PM LRF
  
  # Plot type
  # tp <- if(attr(modlist[[i]]$dlp, "arglag")$fun == "strata"){
  #     list(type = "p", ci = "bars", 
  #       ci.arg = list(col = adjustcolor(modpal[i], alpha = .5)))
  #   } else {
  #     list(type = "l", ci = "area", 
  #       ci.arg = list(col = adjustcolor(modpal[i], alpha = .2)))
  #   }
  
  # Plot
  plot(modres[[i]]$lrfp, ptype = "slice", var = 10, 
    main = expression(paste("Lag-response function (", PM[10], ")")),
    ylab = expression(paste("RR (", 10, mu, "g/", m^3, ")")),
    xlab = "Lag",
    ylim = lrfplim, col = modpal[i], lwd = 3, 
    cex.main = 1, cex.axis = .8, cex.lab = .9,
    ci = "bars", type = "p", pch = 16, cex = 1.3,
    ci.arg = list(col = modpal[i], lwd = 1.5))
  
  # Add some elements
  mtext(modlist[[i]]$nmp, cex = .5, line = 0, padj = 0)
  box()
  
  #----- Temperature overall cumulative ERF
  plot(modres[[i]]$cpt, ptype = "overall", 
    main = expression("Overall cumulative ERF (temperature)"),
    ylim = ovtlim, col = modpal[i], lwd = 3, 
    xlab = "Temperature (C)",
    cex.main = 1, cex.axis = .8, cex.lab = .9,
    ci.arg = list(col = adjustcolor(modpal[i], alpha = .2)),
    main = names(modlist), ylab = "RR")
  
  # Add some elements
  mtext(modlist[[i]]$nmt, cex = .5, line = 0, padj = 0)
  box()
}

dev.off()

