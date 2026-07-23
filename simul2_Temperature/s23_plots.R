################################################################################
#
# Simulation study 2
# 3. Plots
#
################################################################################

source("simul2_Temperature/s21_scenarios.R")

#-------------------------
# Read data
#-------------------------

#----- Scenarios

# Read list of scenarios
dgmscen <- read.csv(sprintf("%s/dgm_scenarios.csv", respath))

# Read list of models
modscen <- read.csv(sprintf("%s/models.csv", respath)) |>
  rename(model = "sc")

#----- Aggregated results

# Read
aggres <- read.csv(sprintf("%s/aggregated.csv", respath))

# Add scenario info
aggres <- left_join(aggres, dgmscen) |> left_join(modscen)

# Code factor levels
aggres <- mutate(aggres, 
  cons = factor(cons, levels = names(conslist)),
  cb = factor(cb, levels = names(cblist)),
  df = as.numeric(str_extract(cb, "\\d+")))

#----- Detailed results

# Get files
filelist <- list.files(respath)
excl <- filelist[!grepl("detailed", filelist)]

# Open the dataset
detres <- open_csv_dataset(respath, 
    factory_options = list(selector_ignore_prefixes = excl)) |>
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
  df = as.numeric(str_extract(cb, "\\d+")))

#-------------------------
# General parameters
#-------------------------

#----- Labels and specification

# Default parameters
defpars <- list(df = 5, n = 1000)

# Parameter labels
parlabs <- c(df = "Degrees of freedom (var)", n = "Number of cases")

# Measures to plot with labels
measlabs <- c(bias = "Absolute bias", empse = "Standard error", mse = "RMSE",
  normcov = "Coverage (normal)", simcov = "Coverage (simulated)")

# Reference values for measures
measref <- c(bias = 0, empse = 0, mse = 0, normcov = .95, simcov = .95)

#----- Palettes

# Model colors
modcol <- inferno(n = length(conslist), direction = -1, end = .8)
names(modcol) <- names(conslist)

# Model shapes
modshps <- 15:18
names(modshps) <- names(conslist)

#-------------------------
# Performance measures
#-------------------------

# Some pretreatment of measures
plotres <- mutate(aggres, bias = abs(bias), mse = sqrt(mse))

#----- Create plots

# Loop over parameters and measures
plots <- foreach(p = names(defpars), 
    .final = function(x) {names(x) <- names(defpars); x}) %:% 
  foreach(tp = unique(plotres$type),
    .final = function(x) {names(x) <- unique(plotres$type); x}) %:% 
  foreach(m = names(measlabs),
     .final = function(x) {names(x) <- names(measlabs); x}) %do% {
    
    # Select data
    d <- subset(plotres, type == tp)
    for (v in names(defpars[names(defpars) != p])) d <- filter(d, 
      .data[[v]] == defpars[[v]])
    
    # Initialise plot
    pl <- ggplot(d) + theme_bw() + 
      theme(panel.grid.minor = element_blank(),
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text = element_text(size = 12),
        legend.position = "bottom", legend.direction = "vertical")
    
    # Main delimitations of the plot
    pl <- pl + geom_hline(yintercept = measref[m])
    
    # Add layers
    pl <- pl + 
      geom_line(aes(x = .data[[p]], y = .data[[m]], col = cons, group = cons)) +
      geom_point(aes(x = .data[[p]], y = .data[[m]], col = cons, group = cons,
        shape = cons))
    
    # Scales
    pl <- pl + scale_colour_manual(values = modcol, name = "") + 
      scale_shape_manual(values = modshps, name = "") # +
      # scale_y_log10()
    
    # Axes
    pl <- pl + labs(x = parlabs[p], y = measlabs[m])
    
    # Return
    pl
}

#----- Put estimation measures together

for (p in c("df", "n")) for (tp in c("mat", "overall")){
  # Wrap plots
  fullpl <- wrap_plots(plots[[p]][[tp]][names(measlabs)[1:3]], ncol = 1, 
    guides = "collect", axes = "collect")
  
  # Save
  ggsave(sprintf("figures/simul2_perf_%s_%s.pdf", p, tp), fullpl, 
    height = 8)
}

#----- Coverages

for (p in c("df", "n")) for (tp in c("mat", "overall")){
  # Wrap plots
  fullpl <- wrap_plots(plots[[p]][[tp]][names(measlabs)[4:5]], ncol = 1, 
    guides = "collect", axes = "collect")
  
  # Save
  ggsave(sprintf("figures/simul2_coverage_%s_%s.pdf", p, tp), fullpl, 
    height = 8)
}


#-------------------------
# Curve fit
#-------------------------

#----- Data selection and preparation

# Select overall cumulative, and default parameters
d <- subset(detres, lag == "overall")
for (v in names(defpars)) d <- filter(d, .data[[v]] == defpars[[v]])

#----- Plot

# Initialise and theme
pl <- ggplot(d) + theme_bw() + 
  theme(panel.grid.minor = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "right", legend.direction = "vertical")

# facetting
pl <- pl + facet_wrap(~ cons, ncol = 1)

# Add curves
for (i in seq_len(nsamp)) pl <- pl + 
  geom_line(aes(x = at, y = .data[[sprintf("fit%i", i)]]), col = grey(.8))
pl <- pl + 
  geom_line(aes(x = at, y = true), linewidth = 2, col = 2) +
  geom_line(aes(x = at, y = true + bias), linewidth = 1)

# Add ref line and coordinates
pl <- pl + geom_hline(yintercept = 0, linetype = 2) +
  coord_cartesian(ylim = log(c(.5, 3)))

# Labels
pl <- pl + labs(x = "Temperature", y = "log-RR")

#----- Save

ggsave("figures/simul2_samples_defpars.pdf", pl, height = 12, width = 6)
