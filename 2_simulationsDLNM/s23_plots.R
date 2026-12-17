################################################################################
#
# Simulation study 2
# 3. Plots
#
################################################################################

source("2_simulationsDLNM/s21_scenarios.R")

#-------------------------
# Read data
#-------------------------

#----- Scenarios

# Read list of scenarios
dgmscen <- read.csv("2_simulationsDLNM/dgm_scenarios.csv")

# Read list of models
modscen <- read.csv("2_simulationsDLNM/models.csv") |>
  rename(model = "sc")

#----- Detailed results

# Create schema
types <- lapply(sprintf("fit%i", 1:nsamp), \(nm) field(nm, double()))
types <- c(types, list(field("true", double())))
sch <- schema(types)

# Open the dataset
detres <- open_csv_dataset(respath, col_types = sch) |>
  mutate(file = add_filename()) |>
  collect()

# Extract scenario from filename
detres <- mutate(detres, 
    sc = as.integer(gsub("dgm", "", str_extract(file, "dgm\\d+"))),
    model = as.integer(gsub("mod", "", str_extract(file, "mod\\d+"))),
    file = NULL) |>
  left_join(dgmscen) |> left_join(modscen)

# Code factor levels
detres <- mutate(detres, 
  cons = factor(cons, levels = names(conslist)),
  cb = factor(cb, levels = names(cblist)),
  df = as.numeric(str_extract(cb, "\\d+")),
  n = factor(formatC(n, big.mark = ",", format = "f", digits = 0),
    levels = formatC(dgmpars$n, big.mark = ",", format = "f", digits = 0)))

#-------------------------
# General parameters
#-------------------------

#----- Labels and specification

# Default parameters
defpars <- list(cb = "Classic", n = "10,000")

# Parameter labels
parlabs <- c(cb = "Exposure specification", n = "Number of cases")

# Measures to plot with labels
measlabs <- c(absbias = "Absolute bias", empse = "Standard error", mse = "RMSE",
  normcov = "Coverage")

# Reference values for measures
measref <- c(bias = 0, empse = 0, mse = 0, normcov = .95, simcov = .95)

# Labels for specification
cblabs <- gsub("df", "df = ", names(cblist))
names(cblabs) <- names(cblist)

#----- Palettes

# Model colors
# modcol <- inferno(n = length(conslist), direction = -1, end = .8)
modcol <- mapply(\(pal, i) brewer.pal(9, pal)[i], 
  c("Blues", "Reds", "YlOrBr", "Greens"), c(4, 6, 5, 7))
names(modcol) <- names(conslist)

# Model shapes
modshps <- 15:18
names(modshps) <- names(conslist)

# Crossbasis spec colors
cbcol <- scico(length(cblist), palette = "lipari")
names(cbcol) <- names(cblist)

#-------------------------
# Plot: DLNM fits
#-------------------------

#----------
# Prepare data

# Number of models
ncons <- length(conslist)

# Where to show LRF
lrfat <- 30

# Ranges
zsurf <- c(1, 1.2)
yov <- c(1, 1.7)
ylrf <- c(1, 1.1)


#----------
# Plot

# Initialise layout
pdf("0_manuscript/figures/Fig2.pdf",height = 12,width = 8)
par(mgp = c(2, 1, 0))
layout(matrix(1:(3*ncons), ncol = 3, byrow = T))

# Going through constraints
for (i in seq_len(ncons)){
  
  #----- Prepare
  
  # Name of constraint
  cnm <- names(conslist)[i]
  
  # Color
  icol <- modcol[cnm]
  
  # Fit indices
  fitind <- grep("fit", colnames(detres))
  
  #----- Surface
  
  # Select data
  dsurf <- subset(detres, cb == defpars$cb & n == defpars$n & cons == cnm &
      !is.na(as.numeric(lag)))
  
  # Prepare matrix
  z <- matrix(dsurf$true + dsurf$bias, nrow = varres)
  
  # Plot surface
  persp(x = seqvar, y = seqlag, z = exp(z), col = icol,
    xlab = "Temperature", ylab = "Lag", zlab = "RR", zlim = zsurf,
    main = "Exposure-lag-response surface", border = NA, shade = 1,
    ticktype = "detailed", theta = 210, phi = 35, ltheta = 170,
    r = sqrt(3), d = 5, cex.axis = 0.5, cex.lab = .8)
  
  # Add subtitle
  mtext(cnm, cex = .6)
  
  #----- Overall cumulative
  
  # Select data
  dov <- subset(detres, cb == defpars$cb & n == defpars$n & lag == "overall" &
      cons == cnm)
  
  # Add fitted curves
  fits <- dov[,fitind] |> data.matrix() |> exp()
  matplot(seqvar, fits, type = "l", lty = 1, col = grey(.8), 
    xlab = "Temperature", ylab = "RR", main = "Overall cumulative ERF",
    ylim = yov, cex.axis = .9)
  
  # Add true and average
  lines(seqvar, exp(dov$true), lwd = 3, col = 1)
  lines(seqvar, exp(dov$true + dov$bias), lwd = 3, col = icol)
  
  # Add unity line
  abline(h = 1)
  
  # Add subtitle
  mtext(cnm, cex = .6)
  box()
  
  #----- LRF slice
  
  # Select data
  dlrf <- subset(detres, cb == defpars$cb & n == defpars$n & cons == cnm &
      !is.na(as.numeric(lag)) & at == lrfat)
  
  # Add fitted curves
  fits <- dlrf[,fitind] |> data.matrix() |> exp()
  matplot(seqlag, fits, type = "l", lty = 1, col = grey(.8), 
    xlab = "Lag", ylab = "RR", main = sprintf("LRF at %iC", lrfat),
    ylim = ylrf, cex.axis = .9)
  
  # Add average
  lines(seqlag, exp(dlrf$true), lwd = 4, col = 1)
  lines(seqlag, exp(dlrf$true + dlrf$bias), lwd = 3, col = icol)
  
  # Add unity line
  abline(h = 1)
  
  # Add subtitle
  mtext(cnm, cex = .6)
  box()
}

# Close
dev.off()

#-------------------------
# Table: Performance measures of overall ERF
#-------------------------

#----- Parameters

# Variables to select and arranging order
arrvars <- c(Specification = "cb", Constraint = "cons")

# Measures to display
dispmeas <- c('Absolute bias' = "bias", "Standard Error" = "empse", 
  RMSE = "mse", Coverage = "cov")

#----- Select data for table

# Select data and variables
tabdat <- subset(detres, cb %in% c("Classic", "10 df") & n == defpars$n & 
    at == "overall") |>
  select(all_of(arrvars), all_of(dispmeas)) |>
  arrange(pick(all_of(names(arrvars))))

# Compute RMSE
tabdat <- mutate(tabdat, RMSE = sqrt(RMSE))

# Select best model in each scenario
best <- reframe(tabdat, 
  bias = abs(.data[['Absolute bias']]) == min(abs(.data[['Absolute bias']])),
  empse = .data[['Standard Error']] == min(.data[['Standard Error']]),
  mse = RMSE == min(RMSE), 
  cov = abs(Coverage - .95) == min(abs(Coverage - .95)), 
  .by = Specification)

#----- Create latex table

# Initialise table and add names
tab <- kbl(tabdat[,-1], format = "latex", digits = 4, booktabs = T)

# Add group row and bold for best model
grpvar <- names(arrvars)[1]
for (i in unique(tabdat[[grpvar]])){ 
  tab <- pack_rows(tab, sprintf("Specification: %s", i), 
    min(which(tabdat[[grpvar]] == i)), max(which(tabdat[[grpvar]] == i)))
}

# Add bold
for (j in seq_along(dispmeas)) {
  tab <- column_spec(tab, 
    column = which(names(tabdat[,-1]) == names(dispmeas[j])), 
    bold = best[[j + 1]])
}

# Merge some cells
tab <- collapse_rows(tab, columns = 1, valign = "top", latex_hline = "major")

# Export table
writeLines(tab, "0_manuscript/figures/Tab2.txt")
  
#-------------------------
# Plot: Overall versus n
#------------------------- 
  
#----- Select data

# Selection and management
plotdat <- subset(detres, cb == defpars$cb & lag == "overall") |>
  mutate(at = as.numeric(at))

# Colors
conspal <- lapply(c("Blues", "Reds", "YlOrBr", "Greens", "Greys"), \(pal){ 
    cols <- rev(brewer.pal(length(dgmpars$n) + 2, pal)[-(1:2)])
    names(cols) <- levels(detres$n)
    cols
  })
legpal <- tail(conspal, 1)[[1]]
conspal <- conspal[-length(conspal)]
names(conspal) <- names(conslist)
conspal <- unlist(conspal)

#----- Create plots

# Initialise the plot with theme elements
ggplot(plotdat) + theme_bw() + 
  theme(panel.grid.minor = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "right", legend.direction = "vertical") +
  
  # Add line and labels
  geom_hline(yintercept = 1, linetype = 2) + 
  labs(x = "Temperature", y = "RR") + 
  coord_cartesian(ylim = c(.8, 1.7)) +
  
  # Facet
  facet_wrap(~ cons) + 
  
  # Add lines
  geom_line(aes(x = at, y = exp(true)), linewidth = 2, col = 1) +
  geom_line(aes(x = at, y = exp(true + bias), group = n, 
    col = interaction(cons, n)), 
    linewidth = 1) + 
  
  # Scales
  scale_color_manual(values = conspal, guide = "none") + 
  new_scale_colour() + 
  geom_line(aes(x = at, y = exp(true), group = n, col = as.factor(n)),
    alpha = 0) + 
  scale_colour_manual(values = legpal, name = "Number of cases",
    guide = guide_legend(override.aes = list(alpha = 1, linewidth = 1)))

#----- Save

# Save
ggsave("0_manuscript/figures/Fig3.pdf", height = 5, width = 7)
