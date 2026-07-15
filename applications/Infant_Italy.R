################################################################################
#
# Application
#
################################################################################

# Test: load Italian data
load("V:/VolumeQ/AGteam/ISTAT/cities/processed/italy_cities_2022-10-07.RData")

#----- Parameters

# City code to select
city <- "IT004C"
# Nice results with IT004C (Torino)

# Outcome
out <- "all_0000"

#----- Extract components

# Select data
d <- dlist[[city]]

# Outcome
y <- d[[out]]
# y <- d[["all_0000"]] + d[["all_0104"]]


#----- Models with typical knot specs

# Crossbasis
cb <- crossbasis(d$tmean, lag = 21, argvar = list(fun = "bs", 
  knots = quantile(d$tmean, c(.1, .75, .9)), degree = 2),
  arglag = list(fun = "ns", knots = logknots(21, nk = 2)))

# Unconstrained
um <- glm(y ~ cb + dow + ns(date, df = NROW(d) * 7/365.25), 
  family = "quasipoisson", data = d)
ucp <- crosspred(cb, um)

# Constrained whole surface
fcm <- glm(y ~ cb + dow + ns(date, df = NROW(d) * 7/365.25), 
  family = "quasipoisson", data = d,
  method = "cirls.fit", constr = ~ shape(cb, shape = "cvx", dim = "var"))
fccp <- crosspred(cb, fcm)

# Constrained overall
ocm <- glm(y ~ cb + dow + ns(date, df = NROW(d) * 7/365.25), 
  family = "quasipoisson", data = d, method = "cirls.fit", 
  constr = ~ shape(cb, shape = "cvx", dim = "var", overall = T))
occp <- crosspred(cb, ocm)

# Plot
plot(ucp, ptype = "overall", col = 2, ylim = c(.5, 20), 
  ylab = "RR", xlab = "Temperature", lwd = 2, ci = "lines")
lines(fccp, ptype = "overall", col = 4, lwd = 2, ci = "lines")
lines(occp, ptype = "overall", col = 3, lwd = 2, ci = "lines")
legend("topleft", col = c(2, 4, 3), lty = 1, horiz = T,
  legend = c("Unconstrained", "Convex", "Overall convex"), cex = .8)
dev.print(pdf, "figures/application_erfs.pdf", height = 7, width = 10)

# Degrees of freedom
edf(fcm)
edf(ocm)

#----- Varying degrees of freedom

allplots <- lapply(3:10, \(df){
  cb <- crossbasis(d$tmean, lag = 21, argvar = list(fun = "bs", df = df),
    arglag = list(fun = "ns", knots = logknots(21, nk = 2)))
  m <- glm(y ~ cb + dow + ns(date, df = NROW(d) * 7/365.25), 
    family = "quasipoisson", data = d,
    method = "cirls.fit", constr = ~ shape(cb, shape = "cvx", dim = "var"))
  crosspred(cb, m)$allRRfit
})

allplots <- do.call(cbind, allplots)

matplot(allplots, type = "l", col = "grey")
