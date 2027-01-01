################################################################################
#
# Application
# Part 3: Additional models
#
################################################################################

##########################################
# Other models for PM10 LRF
##########################################

# Prepare plots
layout(t(1:2))

#------------------
# Non-negative "unconstrained" LRF
#------------------

#----- Fit model

# New crossbasis
dlpint <- crossbasis(d$pm10, lag = 7, argvar = list(fun = "lin"), 
  arglag = list(fun = "integer"))

# Model formula - we keep the classic specification for temperature
newform <- y ~ dlpint + cbt + ns(date, df = round(dfs * ny)) + dow

# Constraint
conspos <- ~ shape(dlpint, dim = "lag", shape = "pos") + 
  shape(cbt, dim = "var", shape = "cvx", overall = T)

# Fit model
posm <- glm(newform, data = d, family = "quasipoisson", 
  method = "cirls.fit", constr = conspos)

# degrees of freedom and qAIC
posdf <- edf(posm)[3]
posaic <- qAIC(posm)

#----- Plot

# Extract LRF at 10ug/m3
poslrf <- crosspred(dlpint, posm, at = 10)

# Plot with points
plot(poslrf, ptype = "slice", var = 10, 
  xlab = "Lag", ylab = expression(paste("RR (", 10, mu, "g/", m^3, ")")),
  ylim = lrfplim, col = modpal[2], lwd = 3, 
  cex.axis = .8, cex.lab = .9,
  ci = "bars", type = "p", pch = 16, cex = 1.3,
  ci.arg = list(col = modpal[2], lwd = 1.5))

# Add subtitles
mtext("Non-negative LRF", cex = .8, line = .9, padj = 0)

# A nice box around the plot
box()

#------------------
# Strata non-negative LRF
#------------------

#----- Fit model

# New crossbasis
dlpstrat <- crossbasis(d$pm10, lag = 7, argvar = list(fun = "lin"), 
  arglag = list(fun = "strata", breaks = c(1, 3, 5)))

# Model formula - we keep the classic specification for temperature
newform <- y ~ dlpstrat + cbt + ns(date, df = round(dfs * ny)) + dow

# Constraint
conspos <- ~ shape(dlpstrat, dim = "lag", shape = "pos") + 
  shape(cbt, dim = "var", shape = "cvx", overall = T)

# Fit model
stratm <- glm(newform, data = d, family = "quasipoisson", 
  method = "cirls.fit", constr = conspos)

# degrees of freedom and qAIC
stratdf <- edf(stratm)[3]
strataic <- qAIC(stratm)

#----- Plot

# Extract LRF at 10ug/m3
stratlrf <- crosspred(dlpstrat, stratm, at = 10)

# Plot with points
plot(stratlrf, ptype = "slice", var = 10, 
  xlab = "Lag", ylab = expression(paste("RR (", 10, mu, "g/", m^3, ")")),
  ylim = lrfplim, col = modpal[2], lwd = 3, 
  cex.axis = .8, cex.lab = .9,
  ci = "bars", type = "p", pch = 16, cex = 1.3,
  ci.arg = list(col = modpal[2], lwd = 1.5))

# Add subtitles
mtext("Non-negative strata LRF", cex = .8, line = .9, padj = 0)

# A nice box around the plot
box()

#------------------
# Save
#------------------

dev.print(pdf, file = "0_manuscript/figures/FigS3.pdf", width = 7, height = 4)


##########################################
# Other models for temperature ERF
##########################################

# A complex parametrisation
cbcomp <- crossbasis(d$tmean, lag = 21, 
  argvar = list(fun = "bs", degree = 2, df = 10),
  arglag = list(fun = "ns", knots = logknots(21, nk = 3)))

# Update formula
compform <- update(modform, ~ cbcomp + . - cbt )

# Prepare plots
layout(t(1:2))

#------------------
# Overall convex
#------------------

#----- Fit model

# Constraint
conscvx <- ~ bound(dlp, dim = "lag") + 
  shape(cbcomp, dim = "var", shape = "cvx", overall = T)

# Fit model
cvxm <- glm(compform, data = d, family = "quasipoisson", 
  method = "cirls.fit", constr = conscvx)

# degrees of freedom and qAIC
cvxdf <- edf(cvxm)[3]
cvxaic <- qAIC(cvxm)

#----- Plot overall cumulative of temperature

# Extract surface and center at MMT
cvxcp <- crosspred(cbcomp, cvxm, at = per, cen = 15)
cen <- cvxcp$predvar[mmtind][which.min(cvxcp$allfit[mmtind])]
cvxcp <- crosspred(cbcomp, cvxm, at = per, cen = cen)

# Plot overall cumulative 
plot(cvxcp, ptype = "overall", ylim = ovtlim, col = modpal[2], lwd = 3, 
  xlab = "Temperature (C)", ylab = "RR",
  cex.main = 1, cex.axis = .8, cex.lab = .9,
  ci.arg = list(col = adjustcolor(modpal[2], alpha = .2)))

# Add subtitle
mtext("Convex", cex = .8, line = .9, padj = 0)

# A nice box around the plot
box()

#------------------
# Decreasing then increasing
#------------------

#----- Fit model

# Constraint
consushp <- ~ bound(dlp, dim = "lag") + 
  shape(cbcomp, dim = "var", shape = "inc", overall = T, range = c(25, Inf))

# Fit model
ushpm <- glm(compform, data = d, family = "quasipoisson", 
  method = "cirls.fit", constr = consushp)

# degrees of freedom and qAIC
ushpdf <- edf(ushpm)[3]
ushpaic <- qAIC(ushpm)

#----- Plot overall cumulative of temperature

# Extract surface and center at MMT
ushpcp <- crosspred(cbcomp, ushpm, at = per, cen = 15)
cen <- ushpcp$predvar[mmtind][which.min(ushpcp$allfit[mmtind])]
ushpcp <- crosspred(cbcomp, ushpm, at = per, cen = cen)

# Plot overall cumulative 
plot(ushpcp, ptype = "overall", ylim = ovtlim, col = modpal[2], lwd = 3, 
  xlab = "Temperature (C)", ylab = "RR",
  cex.main = 1, cex.axis = .8, cex.lab = .9,
  ci.arg = list(col = adjustcolor(modpal[2], alpha = .2)))

# Add subtitle
mtext("Increasing - heat", cex = .8, line = .9, padj = 0)

# A nice box around the plot
box()

#------------------
# Save
#------------------

dev.print(pdf, file = "0_manuscript/figures/FigS4.pdf", width = 7, height = 4)

##########################################
# Constraint on lag of temperature
##########################################

#----- Create the constraint matrix
# Decreasing LRF at 95th percentile

# Marginal basis for temperature
varbasis <- do.call(dlnm::onebasis, c(list(x = per["95.0%"]), 
  attr(cbt, "argvar")))

# Center the basis by a grid of centering values
cengrid <- seq(10, 20, 2)
cenbases <- sapply(cengrid, \(cen) scale(varbasis, center = do.call(
    dlnm::onebasis, c(list(x = cen), attr(cbt, "argvar"))), scale = F)
  ) |> t()

# Create constraint matrix for lag
lagvec <- seq(0, 21, by = 1)
lagbasis <- do.call(dlnm::onebasis, c(list(x = lagvec), attr(cbt, "arglag")))
Clag <- shapeConstr(lagbasis, shape = "dec")

# Create full constraint matrix
Cmat <- cenbases %x% Clag$Cmat

#----- Fit constrained model

# Fit model with constraint matrix (no constraint on pollutant)
# We use the matrix interface for easier constraint
lrfm <- glm(modform, data = d, family = "quasipoisson", 
  method = "cirls.fit", Cmat = list(cbt = Cmat))

# Compute surface and center at MMT
Xpred <- dlnm:::mkXpred(type = "cb", basis = cbt, at = per, predvar = per,
  predlag = lagvec, cen = 0)
ind <- grep("cbt", names(coef(lrfm)))
matfit <- matrix(Xpred %*% coef(lrfm)[ind], length(per), length(lagvec))
cen <- per[mmtind][which.min(rowSums(matfit)[mmtind])]
Xpredcen <- dlnm:::mkXpred(type = "cb", basis = cbt, at = per, predvar = per,
  predlag = lagvec, cen = cen)
matfit <- matrix(Xpredcen %*% coef(lrfm)[ind], length(per), length(lagvec))

# Extract LRF at 95th percentile
lrf95 <- matfit[per == per["95.0%"],]

# Extract EDF and qAIC
lrfdf <- edf(lrfm)[3]
lrfaic <- qAIC(lrfm)

#----- Plot

# Layout for two plots
layout(t(1:2))

# Plot unconstrained
plot(ucp, ptype = "slice", var = per["95.0%"], 
  xlab = "Lag", ylab = "RR",
  col = modpal[1], lwd = 3, 
  cex.axis = .8, cex.lab = .9, cex.main = 1,
  ci = "bars", type = "p", pch = 16,
  ci.arg = list(col = modpal[2], lwd = 1.5),
  main = "Lag-response function\nat 95th percentile")

# Add constrained
points(lagvec + .2, exp(lrf95), col = modpal[2], pch = 15)

# Add legend
legend("topright", legend = c("Unconstrained", "Decreasing"), pch = c(16, 15),
  col = modpal, horiz = F, bty = "n", cex = .6)

# New plot of overall cumulative
plot(ucp, ptype = "overall", ylim = ovtlim, col = modpal[1], lwd = 3, 
  xlab = "Temperature (C)", ylab = "RR",
  cex.axis = .8, cex.lab = .9, cex.main = 1,
  ci.arg = list(col = adjustcolor(modpal[1], alpha = .2)),
  main = "Overall cumulative ERF")

# Add from the constrained model
lines(per, exp(rowSums(matfit)), lwd = 3, lty = 2, col = modpal[2])

# Add legend
legend("topright", legend = c("Unconstrained", "LRF Decreasing"), lty = 1:2,
  col = modpal, horiz = F, bty = "n", lwd = 2, cex = .6)

# Save
dev.print(pdf, file = "0_manuscript/figures/FigS5.pdf", width = 7, height = 4)

##########################################
# Collate AICs
##########################################

#----- Create data.frame

# Put into list
qaicvec <- list(Unconstrained = c(uaic, udf), "Main constrained" = c(caic, cdf), 
  "Positive LRF" = c(posaic, posdf), "Strata LRF" = c(strataic, stratdf), 
  "Complex convex" = c(cvxaic, cvxdf), "Complex U-shaped" = c(ushpaic, ushpdf),
  "Decreasing heat LRF" = c(lrfaic, lrfdf))

# Data.frame
qaicdf <- lapply(qaicvec, \(x) as.data.frame(unname(t(x)))) |> 
  bind_rows(.id = "Model") |>
  rename(qAIC = "V1", df = "V2")

#----- Create Latex table

# Initialise table and add names
tab <- kbl(qaicdf, format = "latex", digits = 1, booktabs = T)

# Add bold
tab <- column_spec(tab, column = 2, bold = qaicdf$qAIC == min(qaicdf$qAIC))

# Save
writeLines(tab, "0_manuscript/figures/TabS4.txt")


