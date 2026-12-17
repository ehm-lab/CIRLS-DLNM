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
# Deacresing then increasing
#------------------

#----- Fit model

# Constraint
consushp <- ~ bound(dlp, dim = "lag") + 
  shape(cbcomp, dim = "var", shape = "inc", overall = T, range = c(25, Inf)) + 
  shape(cbcomp, dim = "var", shape = "dec", overall = T, range = c(-Inf, 15))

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
# Collate AICs
##########################################

#----- Create data.frame

# Put into list
qaicvec <- list(Unconstrained = c(uaic, udf), "Main constrained" = c(caic, cdf), 
  "Positive LRF" = c(posaic, posdf), "Strata LRF" = c(strataic, stratdf), 
  "Complex convex" = c(cvxaic, cvxdf), "Complex U-shaped" = c(ushpaic, ushpdf))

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
writeLines(tab, "0_manuscript/figures/TabS3.txt")


