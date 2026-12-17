################################################################################
#
# Illustration of reduced constraints
#
################################################################################

# Get scenarios used in the DLNM simulations
source("2_simulationsDLNM/s21_scenarios.R")

#-------------------
# Generate one dataset
#-------------------

# Parameters
n <- 1e5
mod <- "10 df"

# Recentre linear predictor according to wanted number of cases
scpred <- scale(pred, scale = FALSE) + log(n / sum(complete.cases(pred)))

# Generate response
y <- rpois(length(pred), exp(scpred))

#-------------------
# Fit the different types of constraints
#-------------------

# Add the specification
cbmod <- cbpars
cbmod$argvar <- modifyList(cbmod$argvar, cblist[[mod]])

# Compute crossbasis
cb <- do.call(crossbasis, c(list(x = X), cbmod))

# Initialise to store exposure-lag-response surfaces
cp <- list()

#----- Unconstrained model

# Fit GLM
um <- glm(y ~ cb, family = "poisson")

# Predict surface
cp$Unconstrained <- crosspred(cb, um, cen = cen)

#----- The whole surface

# Fit GLM
cm <- glm(y ~ cb, family = "poisson", method = "cirls.fit", 
  cons = ~ shape(cb, shape = "cvx", overall = F))

# Predict surface
cp[["Full surface"]] <- crosspred(cb, cm, cen = cen)

#----- Overall cumulative

# Fit GLM
ovm <- glm(y ~ cb, family = "poisson", method = "cirls.fit", 
  cons = ~ shape(cb, shape = "cvx", overall = T))

# Predict surface
cp[["Overall cumulative"]] <- crosspred(cb, ovm, cen = cen)

#----- Sub-domain on the temperature dimension

# Fit GLM
srm <- glm(y ~ cb, family = "poisson", method = "cirls.fit", 
  cons = ~ shape(cb, shape = "cvx", range = c(10, Inf)))

# Predict surface
cp[["Sub-range: above 10"]] <- crosspred(cb, srm, cen = cen)

#----- Sub-domain on the opposite dimension (i.e. lags)

# Fit GLM
chm <- glm(y ~ cb, family = "poisson", method = "cirls.fit", 
  cons = ~ shape(cb, shape = "cvx", odrng = c(0, 2)))

# Predict surface
cp[["Sub-domain opposite: lags 0 to 2"]] <- crosspred(cb, chm, cen = cen)



#-------------------
# Plot the curves
#-------------------

# Lags to display
lags <- c(0, 14)
nl <- length(lags)

# Color scale
pal <- scico(length(cp), palette = "batlow", begin = .2, end = .9)

# Initialise plot
pdf("0_manuscript/figures/FigS1.pdf", height = 15, width = 10)
par(mfrow = c(length(cp), 2 + nl))

#----- Loop through models

for (i in seq_along(cp)){
  
  # Full surface
  plot(cp[[i]], col = pal[[i]],
    xlab = "Temperature", ylab = "Lag", zlab = "RR", 
    main = names(cp)[i], border = NA, shade = 1,
    ticktype = "detailed", theta = 210, phi = 35, ltheta = 170,
    r = sqrt(3), d = 5, cex.axis = 0.5, cex.lab = .8)
  mtext("Exposure-lag-response surface", cex = .8)
  
  # Overall cumulative
  plot(cp[[i]], ptype = "overall", col = pal[[i]], lwd = 2,
    xlab = "Temperature", ylab = "RR", cex.axis = .9)
  mtext("Overall cumulative ERF", cex = .8)
  
  # For specific lags
  for (l in seq_len(nl)){
    plot(cp[[i]], ptype = "slices", lag = lags[l], col = pal[[i]], lwd = 2,
      xlab = "Temperature", ylab = "RR", cex.axis = .9)
    mtext(sprintf("Lag = %i", lags[l]), cex = .8)
  }
}

dev.off()