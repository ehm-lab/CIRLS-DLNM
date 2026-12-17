################################################################################
#
# Application
# Part 2: main models
#
################################################################################

#------------------
# Initialisation
#------------------

#----- Model setup

# Air pollution: DLM with ns and two internal knots (log-regular)
dlp <- crossbasis(d$pm10, lag = 7, argvar = list(fun = "lin"), 
  arglag = list(fun = "ns", knots = logknots(7, nk = 2)))

# Temperature: DLNM with quadratic bs (erf) and three knots and ns (lags)
cbt <- crossbasis(d$tmean, lag = 21, argvar = list(fun = "bs", degree = 2, 
        knots = quantile(d$tmean, c(.1, .75, .9))),
      arglag = list(fun = "ns", knots = logknots(21, nk = 3)))

# Define model formula
modform <- y ~ dlp + cbt + ns(date, df = round(dfs * ny)) + dow

#----- Prepare plot

# Limits of plots
lrfplim <- c(0.98, 1.03)
ovtlim <- c(.7, 5)

# Color palette
modpal <- scico(2, palette = "glasgow", begin = .6, end = .8, direction = -1)

# Initialise grid
layout(matrix(1:4, nrow = 2))

#------------------
# Unconstrained
#------------------

#----- Model fitting

# Fit model
um <- glm(modform, data = d, family = "quasipoisson")

# qAIC
udf <- edf(um)[1]
uaic <- qAIC(um, df = "udf")

#----- Plot LRF of PM10

# Extract LRF at 10ug/m3
ulrf <- crosspred(dlp, um, at = 10)

# Plot with points
plot(ulrf, ptype = "slice", var = 10, 
  xlab = "Lag", ylab = expression(paste("RR (", 10, mu, "g/", m^3, ")")),
  ylim = lrfplim, col = modpal[1], lwd = 3, 
  cex.axis = .8, cex.lab = .9,
  ci = "bars", type = "p", pch = 16, cex = 1.3,
  ci.arg = list(col = modpal[1], lwd = 1.5))

# Add title and subtitle
mtext("Unconstrained", line = 2.5, cex = 1.2)
mtext(expression(paste("Lag-response function (", PM[10], ")")), 
  cex = .8, line = 0, padj = 0)

# A nice box around the plot
box()

#----- Plot overall cumulative of temperature

# Extract surface and center at MMT
ucp <- crosspred(cbt, um, at = per, cen = 15)
cen <- ucp$predvar[mmtind][which.min(ucp$allfit[mmtind])]
ucp <- crosspred(cbt, um, at = per, cen = cen)

# Plot overall cumulative 
plot(ucp, ptype = "overall", ylim = ovtlim, col = modpal[1], lwd = 3, 
  xlab = "Temperature (C)", ylab = "RR",
  cex.main = 1, cex.axis = .8, cex.lab = .9,
  ci.arg = list(col = adjustcolor(modpal[1], alpha = .2)))

# Add subtitle
mtext("Overall cumulative ERF (temperature)", cex = .8, line = 0, padj = 0)

# A nice box around the plot
box()

#------------------
# Constrained model
#------------------

#----- Fit the model

# Define the constraints: boundary for PM and convex for temperature
consform <- ~ bound(dlp, dim = "lag") + 
  shape(cbt, dim = "var", shape = "cvx", overall = T)

# Fit model with constraints
cm <- glm(modform, data = d, family = "quasipoisson", 
  method = "cirls.fit", constr = consform)

# degrees of freedom and qAIC
cdf <- edf(cm)[3]
caic <- qAIC(cm)

#----- Plot LRF of PM10

# Extract LRF at 10ug/m3
clrf <- crosspred(dlp, cm, at = 10)

# Plot with points
plot(clrf, ptype = "slice", var = 10, 
  xlab = "Lag", ylab = expression(paste("RR (", 10, mu, "g/", m^3, ")")),
  ylim = lrfplim, col = modpal[2], lwd = 3, 
  cex.axis = .8, cex.lab = .9,
  ci = "bars", type = "p", pch = 16, cex = 1.3,
  ci.arg = list(col = modpal[2], lwd = 1.5))

# Add subtitles
mtext("Constrained", line = 2.5, cex = 1.2)
mtext(expression(paste("Lag-response function (", PM[10], ")")), 
  cex = .8, line = 0, padj = 0)
mtext("Boundary", cex = .8, line = .9, padj = 0)

# A nice box around the plot
box()

#----- Plot overall cumulative of temperature

# Extract surface and center at MMT
ccp <- crosspred(cbt, cm, at = per, cen = 15)
cen <- ccp$predvar[mmtind][which.min(ccp$allfit[mmtind])]
ccp <- crosspred(cbt, cm, at = per, cen = cen)

# Plot overall cumulative 
plot(ccp, ptype = "overall", ylim = ovtlim, col = modpal[2], lwd = 3, 
  xlab = "Temperature (C)", ylab = "RR",
  cex.main = 1, cex.axis = .8, cex.lab = .9,
  ci.arg = list(col = adjustcolor(modpal[2], alpha = .2)))

# Add subtitle
mtext("Overall cumulative ERF (temperature)", 
  cex = .8, line = 0, padj = 0)
mtext("Convex", cex = .8, line = .9, padj = 0)

# A nice box around the plot
box()

#------------------
# Save
#------------------

dev.print(pdf, file = "0_manuscript/figures/Fig4.pdf", width = 7, height = 6)
