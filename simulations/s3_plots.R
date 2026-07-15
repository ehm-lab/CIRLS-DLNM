################################################################################
#
# Simulation study
# 3. Plot results
#
################################################################################

source("simulations/s1_scenarios.R")

#-------------------------
# Read data
#-------------------------

#----- Read data

# List of scenarios
scenarios <- read.csv("simulations/results/scenarios.csv")

# Aggregate results
simures <- read_csv_arrow("simulations/results/aggregated_results.csv")
# simures$sc <- subset(scenarios, !(dgm == "DLM" & df == 10), sc, drop = T)[
#   simures$sc] # TEMP: Just in case sc is not quite right due to some errors

# Put them together
simures <- merge(scenarios, simures)

# Open the detailed results
detres <- open_csv_dataset("simulations/results/detailed", 
    col_types = schema(at = float())) |>
  mutate(file = add_filename()) |>
  collect()

# Add scenario
detres <- mutate(detres, sc = as.integer(str_split_i(file, "[/.]", -2)), 
  file = NULL)

#----- Some data management

# # Detailed results
# simures <- open_csv_dataset("simulations/results", 
#   partitioning = c("sc", "cons"), col_types = schema(at = float()))

#-------------------------
# Parameters
#-------------------------

#----- General

# Default parameters when varying other
defpars <- list(n = 100000, df = 5)

# Measure reference values
measref <- c(bias = 0, empse = 0, mse = 0,
  normcov = .95, simcov = .95)

#----- Labels

# Data-generating mechanisms
dgmlabs <- unique(scenarios$dgm)

# Feasibility labels
feaslabs <- c("Over-constrained", "Feasible")

#----- Palettes

# Color palettes for models (RColorBrewer)
colpals <- c("Oranges", "Blues", "Greens")

# Color palette for feasibility (RColorBrewer)
feaspal <- "RdYlGn"

# Shapes
shppal <- 15:18

#-------------------------
# Performance measures versus feasibility
#-------------------------

#----- Parameters

# Which measures?
meas <- c("bias", "empse", "mse")

# Labels
measlabs <- c(bias = "Absolute bias", empse = "Standard error", mse = "RMSE")

#----- Prepare data

plotres <- simures

# Prepare some of the measures
plotres <- mutate(plotres, bias = abs(bias), mse = sqrt(mse))

# Pivot to longer for easier plotting
plotres <- select(plotres, fpar, model, type, dgm, all_of(names(defpars)), 
    starts_with(meas)) |>
  rename_with(~ paste0(.x, "_est"), all_of(meas)) |>
  pivot_longer(cols = starts_with(meas), 
    names_to = c("measure", ".value"), names_sep = "_")

#----- Create plots for each type, parameters and DGM

# Loop over type of result and parameter of interest
for (tp in c("mat", "overall")) for (p in names(defpars)){
  
  # Loop of DGMs
  dgmplots <- lapply(names(dgmlist), \(idgm){
    
    # Extract data
    d <- subset(plotres, type == tp & dgm == idgm)
    for (v in names(defpars[names(defpars) != p])) d <- filter(d, 
      .data[[v]] == defpars[[v]])
    
    # List of models and labels
    mods <- expand.grid(pv = unique(d[[p]]), model = unique(d$model)) |>
      mutate(labs = sprintf("%s, %s = %i", model, p, pv))
    
    # Some labels
    d <- mutate(d, spec = sprintf("%s, %s = %i", model, p, .data[[p]]),
      spec = factor(spec, levels = mods$labs))
    
    # Color palettes
    mods <- unique(d$model)
    pars <- unique(d[[p]])
    cols <- map2(mods, colpals[seq_along(mods)], \(x, y){ 
      pal <- brewer.pal(length(pars) + 1, y)[-1]
      names(pal) <- sprintf("%s, %s = %i", x, p, pars)
      pal
    })
    cols <- unlist(cols)
    
    # Shape palette
    shps <- rep(shppal[seq_along(mods)], each = length(pars))
    names(shps) <- names(cols)
    
    # Get feasibility info
    dgmfeas <- eval(dgmlist[[idgm]]$fpar)
    
    # Feasibility labels
    ypos <- subset(d, measure == meas[1]) |>  reframe(y = range(est))
    feasdf <- data.frame(
      txt = if(dgmfeas$dir > 0) feaslabs else rev(feaslabs), 
      x = dgmfeas$ref + c(-0.05, 0.05) * diff(range(dgmfeas$values)), 
      hjust = c(1, 0), measure = meas[1], ypos[2,])
    feasrect <- c(-Inf, dgmfeas$ref, Inf)[-(2 + dgmfeas$dir)]
    
    #----- Plot
    
    # Initialise plot
    pl <- ggplot(d) + theme_bw() + 
      facet_grid(rows = vars(measure), scales = "free", switch = "y", 
        labeller = as_labeller(measlabs))
    
    # Theme
    pl <- pl + theme(panel.grid.minor = element_blank(),
      strip.placement = "outside",
      strip.background = element_blank(),
      strip.text = element_text(size = 12),
      legend.position = "bottom", legend.direction = "vertical",
      legend.text = element_text(size = 5))
    
    # Add feasibility labels
    pl <- pl + geom_rect(xmin = feasrect[1], xmax = feasrect[2], 
        ymin = -Inf, ymax = Inf, fill = grey(.95))
      geom_text(aes(x = x, y = y, label = txt, hjust = hjust), 
        linewidth = 0, label.padding = unit(0, "mm"), size = 3,
        data = feasdf)
      
    # Main delimitations of the plot with labels
    pl <- pl + geom_hline(aes(yintercept = value), 
        data = enframe(measref[meas], name = "measure")) +
      geom_vline(xintercept = dgmfeas$ref, linetype = 2)
    
    # Add layers
    pl <- pl + geom_line(aes(x = fpar, y = est, col = spec)) +
      geom_point(aes(x = fpar, y = est, col = spec, shape = spec))
      # geom_linerange(aes(x = fpar, ymin = est - 2 * se, ymax = est + 2 * se,
      #   col = spec))
    
    # Define scales
    gd <- guide_legend(ncol = length(mods))
    pl <- pl + scale_colour_manual(values = cols, name = "") + 
      scale_shape_manual(values = shps, name = "") + 
      guides(colour = gd, shape = gd) + 
      scale_y_log10()
    
    # Axes
    pl <- pl + labs(title = idgm, x = dgmfeas$lab, y = "")
    
    # Return
    pl
  })
  
  #----- Put plots together
  
  # Wrap and save
  wrap_plots(dgmplots, nrow = 1, axis_titles = "collect")
  ggsave(sprintf("figures/bvmres_%s_%s.pdf", tp, p), height = 10, width = 12)
}

#-------------------------
# Coverage
#-------------------------

#----- Parameters

# Labels
measlabs <- c(normcov = "Coverage")

#----- Prepare data

# Select data
plotres <- select(simures, fpar, model, type, dgm, all_of(names(defpars)), 
    normcov)

#----- Create plots for each type, parameters and DGM

# Loop over type of result and parameter of interest
for (tp in c("mat", "overall")) for (p in names(defpars)){
  
  # Loop of DGMs
  dgmplots <- lapply(names(dgmlist), \(idgm){
    
    # Extract data
    d <- subset(plotres, type == tp & dgm == idgm & model != "Unconstrained")
    for (v in names(defpars[names(defpars) != p])) d <- filter(d, 
      .data[[v]] == defpars[[v]])
    
    # Some labels
    mods <- setdiff(unique(d$model), "Unconstrained")
    pars <- unique(d[[p]])
    combs <- expand.grid(pv = pars, model = mods) |>
      mutate(labs = sprintf("%s, %s = %i", model, p, pv))
    d <- mutate(d, spec = sprintf("%s, %s = %i", model, p, .data[[p]]),
      spec = factor(spec, levels = combs$labs))
    
    # Color palettes
    cols <- map2(mods, colpals[seq_along(mods) + 1], \(x, y){ 
      pal <- brewer.pal(length(pars) + 1, y)[-1]
      names(pal) <- sprintf("%s, %s = %i", x, p, pars)
      pal
    })
    cols <- unlist(cols)
    
    # Shape palette
    shps <- rep(shppal[seq_along(mods)], each = length(pars))
    names(shps) <- names(cols)
    
    # Get feasibility info
    dgmfeas <- eval(dgmlist[[idgm]]$fpar)
    
    # Feasibility labels
    feasdf <- data.frame(
      txt = if(dgmfeas$dir > 0) feaslabs else rev(feaslabs), 
      x = dgmfeas$ref + c(-0.05, 0.05) * diff(range(dgmfeas$values)), 
      hjust = c(1, 0), measure = meas[1])
    feasrect <- c(-Inf, dgmfeas$ref, Inf)[-(2 + dgmfeas$dir)]
    
    #----- Plot
    
    # Initialise plot
    pl <- ggplot(d) + theme_bw()
    
    # Theme
    pl <- pl + theme(panel.grid.minor = element_blank(),
      strip.placement = "outside",
      strip.background = element_blank(),
      strip.text = element_text(size = 12),
      legend.position = "bottom", legend.direction = "vertical")
    
    # Add feasibility background & labels
    pl <- pl + geom_rect(xmin = feasrect[1], xmax = feasrect[2], 
      ymin = -Inf, ymax = Inf, fill = grey(.95)) +
      geom_text(aes(x = x, label = txt, hjust = hjust), y = 1,
        linewidth = 0, label.padding = unit(0, "mm"), size = 3,
        data = feasdf)
      
    # Main delimitations of the plot with labels
    pl <- pl + geom_hline(yintercept = 1 - al) +
      geom_vline(xintercept = dgmfeas$ref, linetype = 2)
    
    # Add layers
    pl <- pl + geom_line(aes(x = fpar, y = normcov, col = spec)) +
      geom_point(aes(x = fpar, y = normcov, col = spec, shape = spec))
      # geom_linerange(aes(x = fpar, ymin = est - 2 * se, ymax = est + 2 * se,
      #   col = spec))
    
    # Define scales
    gd <- guide_legend(ncol = length(mods))
    pl <- pl + scale_colour_manual(values = cols, name = "") + 
      scale_shape_manual(values = shps, name = "") + 
      guides(colour = gd, shape = gd) + 
      ylim(0, 1)
    
    # Axes
    pl <- pl + labs(title = idgm, x = dgmfeas$lab, y = "coverage")
    
    # Return
    pl
  })
  
  #----- Put plots together
  
  # Wrap together and save
  wrap_plots(dgmplots, nrow = 1, axis_titles = "collect")
  ggsave(sprintf("figures/coverage_%s_%s.pdf", tp, p), height = 5, width = 12)
}

# #-------------------------
# # Full result: measures across parameters 
# #-------------------------
# 
# #----- Set up parameters
# 
# # Default parameters when varying one
# defpars <- list(n = 10000, gamma = 0, conf = F, df = 3)
# 
# # Names
# parlabs <- c(n = "Number of cases", gamma = "Feasibility", 
#   conf = "Confounding", df = "Degrees of freedom")
# 
# # Measures to show
# meas <- c(bias = "Bias", empse = "Standard error", mse = "RMSE",
#   normcov = "Coverage")
# 
# # References
# yref <- c(bias = 0, empse = 0, mse = 0, normcov = .95)
# xref <- c(n = NA, gamma = 0, conf = NA, df = NA)
# 
# # Color palette
# cols <- sapply(1:2, function(i) brewer.pal(9, colpals[i])[10 - 2*i])
# names(cols) <- c("Unconstrained", "Constrained")
# shps <- 15:16
# 
# #----- Loop across the parameters 
# 
# for (tp in c("mat", "overall")){
#   for (par in names(parlist)){
#     
#     # Select data
#     pardf <- subset(simures, type == tp) |>
#       mutate(model = ifelse(model == "Unconstrained", model, "Constrained"),
#         par = .data[[par]])
#     for (v in names(defpars[names(defpars) != par])) pardf <- filter(pardf, 
#       .data[[v]] == defpars[[v]])
#     
#     # Pivot data
#     # pardf <- select(pardf, model, dgm, par, all_of(names(meas))) |>
#     #   pivot_longer(cols = all_of(names(meas)), 
#     #     names_to = "measure", values_to = "est") |>
#     #   mutate(measure = factor(measure, labels = meas))
#     
#     # Plot layout
#     plout <- ggplot(pardf) + theme_bw() + 
#       facet_wrap(~ dgm, scales = "free", nrow = 1) +
#       theme(panel.grid.minor = element_blank(),
#         strip.placement = "outside",
#         strip.background = element_blank(),
#         strip.text = element_text(size = 12),
#         legend.position = "right", legend.direction = "vertical") + 
#       labs(x = parlabs[par])
#     
#     # Go through the measures
#     pls <- lapply(names(meas), \(m){
#       
#       # Plot
#       pl <- plout + 
#         
#         # References
#         geom_hline(yintercept = yref[m]) +
#         geom_vline(xintercept = xref[par], linetype = 2) +
#         
#         # Add measure values
#         geom_line(aes(x = par, y = .data[[m]], 
#           col = model, shape = model)) + 
#         geom_point(aes(x = par, y = .data[[m]], 
#           col = model, shape = model)) + 
#         
#         # Labels and scales
#         labs(y = meas[m]) + 
#         scale_colour_manual(values = cols, name = "") + 
#         scale_shape_manual(values = shps, name = "")
#       
#       # No strip labels if not top row
#       if (m != names(meas)[1]) pl <- pl + theme(strip.text = element_blank())
#       
#       # Additional labels
#       if (par == "gamma"){
#         ytxt <- summarise(pardf, y = min(.data[[m]], yref[m]), .by = dgm)
#         xtxt <- data.frame(txt = feaslabs, x = c(-0.1, 0.1), hjust = c(1, 0))
#         feasdf <- expand.grid(seq_len(nrow(xtxt)), seq_len(nrow(ytxt)))
#         feasdf <- cbind(xtxt[feasdf[[1]],], ytxt[feasdf[[2]],])
#         pl <- pl + 
#           geom_label(aes(x = x, y = y, label = txt, hjust = hjust), 
#             linewidth = 0, label.padding = unit(0, "mm"), size = 3, 
#             data = feasdf)
#       }
#       
#       pl
#     })
#     
#     # Put together and save
#     wrap_plots(pls, ncol = 1, guides = "collect", axis_titles = "collect")
#     ggsave(sprintf("figures/simures_%s_%s.pdf", tp, par), 
#       height = 10, width = 10)
#   }
# }

#-------------------------
# Display sample of curves across feasibility and DGMs
#-------------------------

#----- Prepare data

# Select default parameters
plotres <- select(detres, at, lag, sc, model, true, bias, starts_with("fit")) |>
  merge(scenarios)
for (v in names(defpars)) plotres <- filter(plotres, .data[[v]] == defpars[[v]])

# Select what is displayed (lag and overall)
plotres <- subset(plotres, (dgm == "DLM" & lag != "overall") | 
    (dgm != "DLM" & lag == "overall")) |>
  mutate(x = as.numeric(ifelse(dgm == "DLM", lag, at)), df = as.factor(df))

#----- Create plots for each DGM 

# Loop over DGMS
for (idgm in names(dgmlist)){
  
  #----- Prepare data
  
  # Define feasibility
  dgmfeas <- eval(dgmlist[[idgm]]$fpar)
  fpars <- c(min(dgmfeas$values), dgmfeas$ref, max(dgmfeas$values))
  
  # Label
  lab <- ifelse(idgm == "DLM", "Lag", str_to_title(dgmlist[[idgm]]$getX))
  
  # Palette
  pal <- brewer.pal(length(fpars), feaspal)
  if (dgmfeas$dir < 0) pal <- rev(pal)
  names(pal) <- fpars
  
  # Select data for specific dgm
  d <- subset(plotres, dgm == idgm & fpar %in% fpars) |>
    mutate(model = factor(model, levels = unique(model)))
  
  # Recreate average curve from bias
  d <- mutate(d, mean = true + bias)
  
  #----- Plot
  
  # Initialise and theme
  pl <- ggplot(d) + theme_bw() + 
    theme(panel.grid.minor = element_blank(),
      strip.placement = "outside",
      strip.background = element_blank(),
      strip.text = element_text(size = 12),
      legend.position = "right", legend.direction = "vertical")
  
  # facetting
  pl <- pl + facet_wrap(fpar ~ model, nrow = length(fpars), 
      labeller = labeller(fpar = as_labeller(function(x) sprintf("%s = %s", 
          dgmfeas$lab, x))))
  
  # Add curves
  for (i in seq_len(nsamp)) pl <- pl + 
    geom_line(aes(x, y = .data[[sprintf("fit%i", i)]]), col = grey(.8))
  pl <- pl + 
    geom_line(aes(x = x, y = true, col = as.character(fpar)), linewidth = 2) +
    geom_line(aes(x = x, y = mean), linewidth = 1)
  
  # Add ref line
  pl <- pl + geom_hline(yintercept = 0, linetype = 2)
  
  # Scales
  pl <- pl + scale_colour_manual(values = pal, guide = "none")
  
  # Labels
  pl <- pl + labs(x = lab, y = "log-RR")
  
  # Save
  ggsave(sprintf("figures/samples_%s.pdf", idgm), pl, height = 10)
}

