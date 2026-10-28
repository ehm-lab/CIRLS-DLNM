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

#----- Baseline crossbasis parameters

# Temperature dimension
varpars <- list(fun = "bs", deg = 2)

# Lag dimension
lag <- 21
lagpars <- list(fun = "ns", knots = logknots(lag, nk = 2))

# For prediction
at <- quantile(d$tmean, 
  c(seq(0, 1, by = .1), 2:98, seq(99, 100, by = .1)) / 100)

# For MMT
mmtrng <- quantile(d$tmean, c(.25, .99))
mmtind <- which(between(at, mmtrng[1], mmtrng[2]))

#----- List of models

# List of outcomes
outlist <- grep("death", names(d), value = T)
outlabs <- str_extract(outlist, "[[:digit:]]+.*")
stri_sub(outlabs[-length(outlabs)], 3, 2) <- "-"
names(outlabs) <- outlist

# List of constraints
modlist <- list(
  Classic = list(
    varspec = list(knots = quantile(d$tmean, c(.1, .75, .9))),
    cons = NULL),
  'Convex classic' = list(
    varspec = list(knots = quantile(d$tmean, c(.1, .75, .9))),
    cons = ~ shape(cb, shape = "cvx", dim = "var", overall = T)),
  'Convex high df' = list(
    varspec = list(df = 10),
    cons = ~ shape(cb, shape = "cvx", dim = "var", overall = T))
)


#----- For plotting

# Color palettes
# outpal <- viridis(length(outlist), direction = -1)
modpal <- inferno(n = length(modlist), direction = -1, end = .9)
names(modpal) <- names(modlist)
# dfpal <- cividis(length(dflist), direction = -1)

#------------------
# Fit models
#------------------

# Prepare time control
tc <- ns(d$date, df = round(NROW(d) * 7/365.25))

#----- Fit each model on each age group

plan(multisession)
futpars <- list(seed = 1310, packages = c(pkgs, "cirls"), globals = ls())

# Loop on outcomes and constraints
modres <- foreach(y = d[outlist], .options.future = futpars, 
    .final = \(x){names(x) <- outlist; x}) %:% 
  foreach(mod = modlist, .options.future = futpars, 
    .final = \(x){names(x) <- names(modlist); x}) %dofuture% 
{
  
  # Prepare crossbasis
  cb <- crossbasis(d$tmean, lag = lag, arglag = lagpars,
    argvar = modifyList(varpars, mod$varspec))
  
  # Fit model
  mod <- glm(y ~ cb + dow + tc, family = "quasipoisson", data = d,
    method = "cirls.fit", constr = mod$cons)
  
  # Predicted surface with dynamic centering
  fcp <- crosspred(cb, mod, at = at)
  cen <- fcp$predvar[mmtind][which.min(fcp$allfit[mmtind])]
  fcp <- crosspred(cb, mod, at = at, cen = cen)
  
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

# Which values to show
crit <- "qaic"

# Extract performances
perfdf <- lapply(modres, 
    \(x) lapply(x, "[[", "perf") |> bind_rows(.id = "mod")) |>
  bind_rows(.id = "agegroup") |>
  mutate(agegroup = outlabs[agegroup], mod = factor(mod, levels = unique(mod)))

# Remove nuisance parameter from edf
nuisdf <- ncol(tc) + 7
perfdf <- mutate(perfdf, edf = edf - nuisdf - 1)

# Widen data
tabdf <- pivot_wider(perfdf, id_cols = c("agegroup"), 
  names_from = "mod", values_from = all_of(crit))

#----- Create latex table

# Initialise and add header
tab <- kbl(tabdf, format = "latex", booktabs = T, digits = 1,
    col.names = c("Age-group", rep(names(modlist), length(crit))))

# Add headers
if (length(crit) > 1){
  hcols <- c("", rep(length(modlist), length(crit)))
  names(hcols) <- c("", crit)
  tab <- add_header_above(tab, hcols)
}

# Add bold for best perf
# cols <- grep("qaic", names(tabdf))
cols <- seq_len(ncol(tabdf))[-1]
mincol <- cols[apply(as.matrix(tabdf[,cols]), 1, which.min)]
for (j in cols) tab <- column_spec(tab, j, bold = j == mincol)

# Export table
writeLines(tab, "manuscript/figures/Tab2.txt")
