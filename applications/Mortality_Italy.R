################################################################################
#
# Application
#
################################################################################

#------------------
# Data loading
#------------------

# Load the data, with appropriate classes
d <- read.csv("applications/Milano.csv", check.names = "F",
  colClasses = c(date = "Date"))

#------------------
# Parameters
#------------------

#----- "Main" crossbasis parameters

# Temperature dimension
varfun <- "bs"
vardeg <- 2
varkn <- quantile(d$tmean, c(.1, .75, .9))

# Lag dimension
lag <- 21
lagfun <- "ns"
lagkn <- logknots(lag, nk = 2)

# For prediction
at <- quantile(d$tmean, 
  c(seq(0, 1, by = .1), 2:98, seq(99, 100, by = .1)) / 100)

# For mmt
mmtrng <- quantile(d$tmean, c(.25, .99))
mmtind <- which(between(at, mmtrng[1], mmtrng[2]))

#----- List of models

# List of constraints
conslist <- list(
  Unconstrained = NULL,
  Convex = ~ shape(cb, shape = "cvx", dim = "var"),
  'Overall convex' = ~ shape(cb, shape = "cvx", dim = "var", overall = T)
)

# list of outcomes
outlist <- grep("death", names(d), value = T)

# DF to try
dflist <- c(3, 5, 7, 9, 11)

#----- For plotting

# Color palettes
outpal <- viridis(length(outlist), direction = -1)
modpal <- viridis(length(conslist), direction = -1)
dfpal <- cividis(length(dflist), direction = -1)

#------------------
# Comparison of unconstrained vs constrained
#------------------

# Define crossbasis
cb <- crossbasis(d$tmean, lag = lag, 
  argvar = list(fun = varfun, knots = varkn, degree = vardeg),
  arglag = list(fun = lagfun, knots = lagkn))

# Time confounding
tc <- ns(d$date, df = round(NROW(d) * 7/365.25))

#----- Go through the different models

# # Initialise grid
# layout(matrix(seq_along(conslist), nrow = 1))
# 
# # loop
# for (i in seq_along(conslist)){
#   
#   # Initialise plot
#   plot(NA, xlim = range(d$tmean), ylim = c(.9, 3), 
#     xlab = "Temperature", ylab = "RR", main = names(conslist)[i])
#   
#   # Go through the age groups
#   for (a in seq_along(outlist)){
#     
#     # Extract outcome
#     y <- d[[outlist[a]]]
#     
#     # Fit model
#     mod <- glm(y ~ cb + dow + tc, family = "quasipoisson", data = d,
#       method = "cirls.fit", constr = conslist[[i]])
#     
#     # Extract crossbasis
#     fcp <- crosspred(cb, mod, at = at)
#     cen <- fcp$predvar[mmtind][which.min(fcp$allfit[mmtind])]
#     fcp <- crosspred(cb, mod, at = at, cen = cen)
#     
#     # Plot
#     lines(fcp, col = outpal[a], lwd = 2, ci = "area", 
#       ci.arg = list(col = adjustcolor(outpal[a], alpha = .1)))
#   }
#   
#   # Add last plot elements
#   abline(h = 1)
#   if (i == 1) legend("topleft", horiz = T, 
#     legend = gsub("deaths_", "", outlist), col = outpal, lty = 1, bty = "n",
#     cex = .8)
# }
# 
# # Export plot
# dev.print(pdf, "figures/app_age_erfs.pdf", width = 15, height = 5)



# Initialise grid
par(mfrow = rev(n2mfrow(length(outlist))))

# loop
for (a in seq_along(outlist)){
  
  # Extract outcome
  y <- d[[outlist[a]]]
  
  # Initialise plot
  plot(NA, xlim = range(d$tmean), ylim = c(.9, 2.5), 
    xlab = "Temperature", ylab = "RR", main = gsub("deaths_", "", outlist[a]))
  
  # Go through the models
  for (i in seq_along(conslist)){
    
    # Fit model
    mod <- glm(y ~ cb + dow + tc, family = "quasipoisson", data = d,
      method = "cirls.fit", constr = conslist[[i]])
    
    # Extract crossbasis
    fcp <- crosspred(cb, mod, at = at)
    cen <- fcp$predvar[mmtind][which.min(fcp$allfit[mmtind])]
    fcp <- crosspred(cb, mod, at = at, cen = cen)
    
    # Plot
    lines(fcp, col = modpal[i], lwd = 2, ci = "area", 
      ci.arg = list(col = adjustcolor(modpal[i], alpha = .1)))
  }
  
  # Add last plot elements
  abline(h = 1)
  # if (a == 1) legend("topleft", horiz = T, 
  #   legend = names(conslist), col = modpal, lty = 1, bty = "n",
  #   cex = .8)
}

# Add legend
plot.new()
legend("topleft", legend = names(conslist), col = modpal, lty = 1, bty = "n")

# Export plot
dev.print(pdf, "figures/app_model_erfs.pdf", width = 12, height = 4 * nrow(lm))


#------------------
# Model selection and edf
#------------------

# Outcome
ydf <- "deaths_85+"

#----- Loop through dfs

# To keep the results
edfres <- aicres <- matrix(NA, nrow = length(dflist), ncol = length(conslist))

# Initialise grid and plot
pdf("figures/app_erf_df.pdf", width = 12, height = 4)
layout(rbind(1:3, 4), heights = c(9, 1))

# loop over models
for (i in seq_along(conslist)){
  
  # Initialise plot
  plot(NA, xlim = range(d$tmean), ylim = c(.9, 2.5), 
    xlab = "Temperature", ylab = "RR", main = names(conslist)[i])
  
  # Loop of dfs
  for (j in seq_along(dflist)){
    
    # Crossbasis
    cb <- crossbasis(d$tmean, lag = lag, 
      argvar = list(fun = varfun, degree = vardeg, df = dflist[j]),
      arglag = list(fun = lagfun, knots = lagkn))
    
    # Outcome
    y <- d[[ydf]]
    
    # Fit model
    mod <- glm(y ~ cb + dow + tc, family = "quasipoisson", data = d,
      method = "cirls.fit", constr = conslist[[i]])
    
    # Extract crossbasis
    fcp <- crosspred(cb, mod, at = at)
    cen <- fcp$predvar[mmtind][which.min(fcp$allfit[mmtind])]
    fcp <- crosspred(cb, mod, at = at, cen = cen)
    
    # Plot
    lines(fcp, col = dfpal[j], lwd = 2)
    
    # Save result
    edfres[j, i] <- edf(mod)[3]
    aicres[j, i] <- qAIC(mod)
  }
  
  # Add best aic
  best <- which.min(aicres[,i])
  text(x = mean(par("usr")[1:2]), y = par("usr")[4], 
    labels = sprintf("Best qAIC: %i df", dflist[best]),
    adj = c(.5, 1.5), col = dfpal[best])
  
  # Add line
  abline(h = 1)
}

# Add legend
par(mar = rep(0, 4))
plot.new()
legend("center", legend = dflist, title = "Degrees of freedom", 
  col = dfpal, lty = 1, bty = "n", horiz = T)

# Export plot
dev.off()
# dev.print(pdf, "figures/app_erf_df.pdf", width = 12, height = 5)

# #----- qAIC results
# 
# # Plot
# matplot(dflist, aicres)
# 
# #----- edf results
# 
# # Remove unconstrained dfs of covariates
# edfcorr <- edfres - NCOL(tc) - 7
# 
# # Plot
# matplot(dflist * 4, edfcorr - 1)
# abline(a = 0, b = 1)

