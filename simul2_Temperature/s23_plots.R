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

#----- Aggregated results

# Aggregate by overall cumulative or full surface
aggres <- mutate(detres, type = ifelse(lag == "overall", "overall", "mat")) |>
  summarise(absbias = mean(abs(bias)), 
    empse = sqrt(mean(empse^2)), 
    mse = mean(mse), 
    normcov = mean(normcov), simcov = mean(simcov),
    .by = c("model", "sc", "type"))

# Add scenarios
aggres <- aggres |> left_join(dgmscen) |> left_join(modscen)

# Code factor levels
aggres <- mutate(aggres, 
  cons = factor(cons, levels = names(conslist)),
  cb = factor(cb, levels = names(cblist)),
  df = as.numeric(str_extract(cb, "\\d+")))

#-------------------------
# General parameters
#-------------------------

#----- Labels and specification

# Default parameters
defpars <- list(cb = "Classic", n = 10000)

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
# Performance measures
#-------------------------

# Some pretreatment of measures
plotres <- mutate(aggres, mse = sqrt(mse))

# Selection
plotres <- subset(plotres, n > 100)

# Scales
yscales <- c(absbias = "identity", empse = "identity", mse = "identity",
  normcov = "identity")

#----- Create plots

# Loop over parameters and measures
plots <- foreach(p = names(defpars), 
    .final = function(x) {names(x) <- names(defpars); x}) %:% 
  # foreach(tp = unique(plotres$type),
  #   .final = function(x) {names(x) <- unique(plotres$type); x}) %:% 
  foreach(m = names(measlabs),
     .final = function(x) {names(x) <- names(measlabs); x}) %do% {
    
    # Select data
    d <- subset(plotres, type == "overall")
    for (v in names(defpars[names(defpars) != p])) d <- filter(d, 
      .data[[v]] == defpars[[v]])
    
    # Initialise plot
    pl <- ggplot(d) + theme_bw() + 
      theme(#panel.grid.minor = element_blank(),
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
    pl <- pl + labs(x = parlabs[p], y = measlabs[m]) + 
      scale_y_continuous(transform = yscales[m])
    
    # Return
    pl
}

#----- Put plot together

# Which measures
# meas <- c(1:3, 5)

# Convert scales for number of cases
plots[["n"]][names(measlabs)] <- lapply(plots[["n"]][names(measlabs)], 
  \(p) p + scale_x_log10()) 

# Put all together
list_flatten(plots) |> 
  wrap_plots(ncol = 2, guides = "collect", axes = "collect_x", byrow = F)

# Save
ggsave("manuscript/figures/Fig2.pdf", height = 8, width = 8)


#-------------------------
# Curve fit
#-------------------------

#----- Data selection and preparation

# Select overall cumulative, and a baseline situation
d <- subset(detres, lag == "overall" & cb == "Classic" & n > 100)
# for (v in names(defpars)) d <- filter(d, .data[[v]] == defpars[[v]])

# Create interaction for nice palette
d <- mutate(d, n = factor(n, levels = unique(detres$n), 
  labels = formatC(unique(detres$n), format = "f", big.mark = ",", digits = 0)),
  ncons = interaction(cons, n))

pal <- lapply(c("Blues", "Reds", "YlOrBr", "Greens"), \(x){
    pal <- rev(brewer.pal(length(unique(d$n)) + 1, x)[-1])
    names(pal) <- as.character(unique(d$n))
    pal
})
names(pal) <- levels(d$cons)
pal <- unlist(pal)

# Scale for display
grpal <- rev(brewer.pal(length(unique(d$n)) + 1, "Greys")[-1])
names(grpal) <- as.character(unique(d$n))

#----- Plot

# Initialise and theme
pl <- ggplot(d) + theme_bw() +
  theme(panel.grid.minor = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "right", legend.direction = "vertical")

# facetting
pl <- pl + facet_wrap(~ cons)

# # Add sample curves
# for (i in seq_len(nsamp)) pl <- pl + 
#   geom_line(aes(x = at, y = exp(.data[[sprintf("fit%i", i)]])), 
#     col = grey(.8))

# Add true and average curve
pl <- pl +
  geom_line(aes(x = at, y = exp(true)), linewidth = 2, col = 1) +
  geom_line(aes(x = at, y = exp(true + bias), group = n, col = ncons),
    # linetype = factor(n), alpha = n), 
    linewidth = 1)

# Scales
pl <- pl + scale_colour_manual(values = pal, name = "Model", guide = "none") +
  new_scale_colour() + 
  geom_line(aes(x = NA, y = NA, colour = factor(n)), linewidth = 1) +
  scale_colour_manual(values = grpal, name = parlabs["n"])
  # scale_alpha_continuous(transform = "log10", name = parlabs["n"], 
  #   range = rev(c(.5, 1))) + 
  # scale_linetype(name = parlabs["n"])

# Add ref line and coordinates
pl <- pl + geom_hline(yintercept = 1, linetype = 2) +
  coord_cartesian(ylim = c(.9, 1.75))
  # coord_cartesian(ylim = range(exp(c(d$true, d$true + d$bias))))

# Labels
pl <- pl + labs(x = "Temperature", y = "RR")

#----- Save

ggsave("manuscript/figures/Fig3.pdf", pl, height = 5, width = 7)
