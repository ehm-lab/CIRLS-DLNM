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
d <- read.csv("applications/Venezia.csv", check.names = "F",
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

# For MMT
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
outlabs <- str_extract(outlist, "[[:digit:]]+.*")
stri_sub(outlabs[-length(outlabs)], 3, 2) <- "-"
names(outlabs) <- outlist

# DF to try
dflist <- c(3, 5, 7, 9, 11)

#----- For plotting

# Color palettes
# outpal <- viridis(length(outlist), direction = -1)
modpal <- inferno(n = length(conslist), direction = -1, end = .9)
names(modpal) <- names(conslist)
# dfpal <- cividis(length(dflist), direction = -1)

#------------------
# Fit models
#------------------

# Define crossbasis
cb <- crossbasis(d$tmean, lag = lag, 
  argvar = list(fun = varfun, knots = varkn, degree = vardeg),
  arglag = list(fun = lagfun, knots = lagkn))

# Time confounding
tc <- ns(d$date, df = round(NROW(d) * 7/365.25))

#----- Fit each model on each age group

plan(multisession)
futpars <- list(seed = 1310, packages = c(pkgs, "cirls"), globals = ls())

# Loop on outcomes and constraints
modres <- foreach(y = d[outlist], .options.future = futpars, 
    .final = \(x){names(x) <- outlist; x}) %:% 
  foreach(cons = conslist, .options.future = futpars, 
    .final = \(x){names(x) <- names(conslist); x}) %dofuture% 
{
  
  # Fit model
  mod <- glm(y ~ cb + dow + tc, family = "quasipoisson", data = d,
    method = "cirls.fit", constr = cons)
  
  # Predicted surface with dynamic centering
  fcp <- crosspred(cb, mod, at = at)
  cen <- fcp$predvar[mmtind][which.min(fcp$allfit[mmtind])]
  fcp <- crosspred(cb, mod, at = at, cen = cen)
  
  # # Compute tensor product basis matrix for prediction
  # Xpred <- dlnm:::mkXpred("cb", cb, at, at, 0:lag, cen)
  # Xpredall <- array(Xpred, c(length(at), lag + 1, ncol(Xpred))) |>
  #   apply(c(1,3), sum)
  # 
  # # Coefs
  # ind <- grep("cb", names(coef(mod)))
  # coefs <- coef(mod)[ind]
  # coefsim <- simulCoef(mod, nsim = 10000)[,ind]
  # 
  # # Predict
  # rrcurve <- exp(Xpredall %*% coefs)
  # rrsims <- Xpredall %*% t(coefsim)
  # rrcis <- exp(apply(rrsims, 1, quantile, c(.025, .975)))
  # rownames(rrcis) <- c("low", "high")
  
  # EDF and qAIC
  dfs <- edf(mod)
  qaic <- qAIC(mod)
  
  # Return
  list(cp = fcp, perf = c(dfs["edf"], qaic = unname(qaic)))
}

#------------------
# Plot
#------------------

#----- Prepare dataset

# Extract data
rrlist <- lapply(modres, 
  \(x) lapply(x, \(y) y$cp[c("predvar", "allRRfit", "allRRlow", "allRRhigh")] |> 
    as.data.frame() |> remove_rownames()) |> bind_rows(.id = "mod")
)

# Organise in tidy data.frame
rrdf <- bind_rows(rrlist, .id = "agegroup") |>
  mutate(agegroup = outlabs[agegroup], mod = factor(mod, levels = unique(mod)))

#----- Plot curves

# Initialise and theme
plout <- ggplot(rrdf) + theme_bw() + 
  theme(panel.grid.minor = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "right", legend.direction = "vertical") +
  
  # Add line, labels and limits
  geom_hline(yintercept = 1, linetype = 2) + 
  labs(x = "Temperature (C)", y = "RR") + 
  
  # Color scales
  scale_colour_manual(values = modpal, name = "Model") + 
  scale_fill_manual(values = modpal, name = "Model")
 
# For each agegroup
allplots <- lapply(unique(rrdf$agegroup), \(a){
  
  # Select data
  ad <- subset(rrdf, agegroup == a)
  
  # Add curves and CIS
  plout + geom_ribbon(aes(x = predvar, ymin = allRRlow, ymax = allRRhigh, 
      fill = mod, group = mod), alpha = .2, data = ad) +
    geom_line(aes(x = predvar, y = allRRfit, col = mod, group = mod), 
      linewidth = 1.2, data = ad) + 
    
    # Coordinates
    coord_cartesian(ylim = range(ad$allRRfit))
})

# Put plots together
wrap_plots(c(allplots, list(guide_area())), guides = "collect")

# Save
ggsave("manuscript/figures/Fig4.pdf", height = 5, width = 8)


#------------------
# Table
#------------------

#----- Prepare performance table

# Extract performances
perfdf <- lapply(modres, 
    \(x) lapply(x, "[[", "perf") |> bind_rows(.id = "mod")) |>
  bind_rows(.id = "agegroup") |>
  mutate(agegroup = outlabs[agegroup], mod = factor(mod, levels = unique(mod)))

# Remove nuisance parameter from edf
nuisdf <- ncol(tc) + 7
perfdf <- mutate(perfdf, edf = edf - nuisdf - 1)

# Widen data
tabdf <- pivot_wider(perfdf, names_from = "mod", 
    values_from = c("edf", "qaic"))

#----- Create latex table

# Initialise and add header
tab <- kbl(tabdf, format = "latex", booktabs = T, digits = 1,
    col.names = c("Age-group", rep(names(conslist), 2))) |>
  add_header_above(c("", "edf" = length(conslist), "qAIC" = length(conslist)))

# Add bold for lowest qAIC
qaiccols <- grep("qaic", names(tabdf))
mincol <- qaiccols[apply(as.matrix(tabdf[,qaiccols]), 1, which.min)]
for (j in qaiccols) tab <- column_spec(tab, j, bold = j == mincol)

# Export table
writeLines(tab, "manuscript/figures/Tab2.txt")


# #----- Fit convex and vanishing lag
# 
# # # Quasi-Poisson regression
# # olcm <- glm(deaths_0044 ~ cb + dow + tc, family = "quasipoisson", data = d,
# #   method = "cirls.fit", 
# #   constr = ~ shape(cb, shape = "cvx", dim = "var", overall = T) + 
# #     bound(cb, dim = "lag", odrng = c(at["95.0%"], Inf)))
# # 
# # # Predict surface
# # olcp <- crosspred(cb, olcm, at = at)
# # cen <- olcp$predvar[mmtind][which.min(olcp$allfit[mmtind])]
# # olcp <- crosspred(cb, olcm, at = at, cen = cen)
# # 
# # 
# # aa <- glm(deaths_0044 ~ cb + dow + tc, family = "quasipoisson", data = d,
# #   method = "cirls.fit", 
# #   constr = ~ shape(cb, dim = "lag", shape = "dec", odrng = c(at["90.0%"], Inf)))
# 
# #------------------
# # Comparison by age group
# #------------------
# 
# 
# #----- Go through the different models
# 
# # # Initialise grid
# # layout(matrix(seq_along(conslist), nrow = 1))
# # 
# # # loop
# # for (i in seq_along(conslist)){
# #   
# #   # Initialise plot
# #   plot(NA, xlim = range(d$tmean), ylim = c(.9, 3), 
# #     xlab = "Temperature", ylab = "RR", main = names(conslist)[i])
# #   
# #   # Go through the age groups
# #   for (a in seq_along(outlist)){
# #     
# #     # Extract outcome
# #     y <- d[[outlist[a]]]
# #     
# #     # Fit model
# #     mod <- glm(y ~ cb + dow + tc, family = "quasipoisson", data = d,
# #       method = "cirls.fit", constr = conslist[[i]])
# #     
# #     # Extract crossbasis
# #     fcp <- crosspred(cb, mod, at = at)
# #     cen <- fcp$predvar[mmtind][which.min(fcp$allfit[mmtind])]
# #     fcp <- crosspred(cb, mod, at = at, cen = cen)
# #     
# #     # Plot
# #     lines(fcp, col = outpal[a], lwd = 2, ci = "area", 
# #       ci.arg = list(col = adjustcolor(outpal[a], alpha = .1)))
# #   }
# #   
# #   # Add last plot elements
# #   abline(h = 1)
# #   if (i == 1) legend("topleft", horiz = T, 
# #     legend = gsub("deaths_", "", outlist), col = outpal, lty = 1, bty = "n",
# #     cex = .8)
# # }
# # 
# # # Export plot
# # dev.print(pdf, "figures/app_age_erfs.pdf", width = 15, height = 5)
# 
# 
# 
# # Initialise grid
# par(mfrow = rev(n2mfrow(length(outlist))))
# 
# # loop
# for (a in seq_along(outlist)){
#   
#   # Extract outcome
#   y <- d[[outlist[a]]]
#   
#   # Initialise plot
#   plot(NA, xlim = range(d$tmean), ylim = c(.9, 2.5), 
#     xlab = "Temperature", ylab = "RR", main = gsub("deaths_", "", outlist[a]))
#   
#   # Go through the models
#   for (i in seq_along(conslist)){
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
#     lines(fcp, col = modpal[i], lwd = 2, ci = "area", 
#       ci.arg = list(col = adjustcolor(modpal[i], alpha = .1)))
#   }
#   
#   # Add last plot elements
#   abline(h = 1)
#   # if (a == 1) legend("topleft", horiz = T, 
#   #   legend = names(conslist), col = modpal, lty = 1, bty = "n",
#   #   cex = .8)
# }
# 
# # Add legend
# plot.new()
# legend("topleft", legend = names(conslist), col = modpal, lty = 1, bty = "n")
# 
# # Export plot
# dev.print(pdf, "figures/app_model_erfs.pdf", width = 12, height = 4 * nrow(lm))
# 
# 
# #------------------
# # Model selection and edf
# #------------------
# 
# # Outcome
# ydf <- "deaths_0044"
# 
# #----- Loop through dfs
# 
# # To keep the results
# edfres <- aicres <- matrix(NA, nrow = length(dflist), ncol = length(conslist))
# 
# # Initialise grid and plot
# pdf("figures/app_erf_df.pdf", width = 12, height = 4)
# layout(rbind(1:3, 4), heights = c(9, 1))
# 
# # loop over models
# for (i in seq_along(conslist)){
#   
#   # Initialise plot
#   plot(NA, xlim = range(d$tmean), ylim = c(.9, 2.5), 
#     xlab = "Temperature", ylab = "RR", main = names(conslist)[i])
#   
#   # Loop of dfs
#   for (j in seq_along(dflist)){
#     
#     # Crossbasis
#     cb <- crossbasis(d$tmean, lag = lag, 
#       argvar = list(fun = varfun, degree = vardeg, df = dflist[j]),
#       arglag = list(fun = lagfun, knots = lagkn))
#     
#     # Outcome
#     y <- d[[ydf]]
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
#     lines(fcp, col = dfpal[j], lwd = 2)
#     
#     # Save result
#     edfres[j, i] <- edf(mod)[3]
#     aicres[j, i] <- qAIC(mod)
#   }
#   
#   # Add best aic
#   best <- which.min(aicres[,i])
#   text(x = mean(par("usr")[1:2]), y = par("usr")[4], 
#     labels = sprintf("Best qAIC: %i df", dflist[best]),
#     adj = c(.5, 1.5), col = dfpal[best])
#   
#   # Add line
#   abline(h = 1)
# }
# 
# # Add legend
# par(mar = rep(0, 4))
# plot.new()
# legend("center", legend = dflist, title = "Degrees of freedom", 
#   col = dfpal, lty = 1, bty = "n", horiz = T)
# 
# # Export plot
# dev.off()
# # dev.print(pdf, "figures/app_erf_df.pdf", width = 12, height = 5)
# 
# # #----- qAIC results
# # 
# # # Plot
# # matplot(dflist, aicres)
# # 
# # #----- edf results
# # 
# # # Remove unconstrained dfs of covariates
# # edfcorr <- edfres - NCOL(tc) - 7
# # 
# # # Plot
# # matplot(dflist * 4, edfcorr - 1)
# # abline(a = 0, b = 1)

# 
# 
# ggplot(rrdf) + theme_bw() + 
#   theme(panel.grid.minor = element_blank(),
#     strip.placement = "outside",
#     strip.background = element_blank(),
#     strip.text = element_text(size = 12),
#     legend.position = "right", legend.direction = "vertical") +
#   
#   # Add line, labels and limits
#   geom_hline(yintercept = 1, linetype = 2) + 
#   labs(x = "Temperature (C)", y = "RR") + 
#   coord_cartesian(ylim = range(rrdf$allRRfit)) + 
#   
#   # Facetting
#   facet_wrap(~ agegroup, axes = "all_x", scales = "free") + 
#   
#   # Add curves and CIs
#   geom_ribbon(aes(x = predvar, ymin = allRRlow, ymax = allRRhigh, 
#     fill = mod, group = mod), alpha = .2) +
#   geom_line(aes(x = predvar, y = allRRfit, col = mod, group = mod), 
#     linewidth = 1.2) + 
#   
#   # Scales
#   scale_colour_manual(values = modpal, name = "Model") + 
#   scale_fill_manual(values = modpal, name = "Model")
