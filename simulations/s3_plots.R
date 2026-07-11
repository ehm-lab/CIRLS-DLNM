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

#----- Labels

# Data-generating mechanisms
dgmlabs <- unique(scenarios$dgm)

# Performance measure labels (separated by figure)
measlabs <- list(
  c(bias = "Bias", empse = "Standard error", mse = "MSE"),
  c(seerr = "Relative Variance error (%)", cover = "Coverage (%)"))
allmeas <- unlist(measlabs)

# Feasibility labels
feaslabs <- c("Over-constrained", "Feasible")

#----- Palettes

# Color palettes for models (RColorBrewer)
colpals <- c("Oranges", "Blues", "Greens")

# Shapes
shppal <- 15:18


#-------------------------
# Bias/Variance/MSE and feasibility
#-------------------------

#----- Prepare data

# Performance measures
bvm_meas <- c(bias = "Bias", empse = "Standard error", mse = "RMSE")

# Select scenarios
bvmres <- subset(simures, n == 10000 & !conf)

# Pivot to longer for easier plotting
bvmres <- select(bvmres, df, gamma, dgm, model, type, 
    starts_with(names(bvm_meas))) |>
  rename_with(~ paste0(.x, "_est"), all_of(names(bvm_meas))) |>
  pivot_longer(cols = starts_with(names(bvm_meas)), 
    names_to = c("measure", ".value"), names_sep = "_") |>
  mutate(measure = factor(measure, names(bvm_meas), bvm_meas))

# Create labels for model specification
bvmres <- mutate(bvmres, spec = sprintf("%s, df = %i", model, df))

#----- Plot outline

plout <- ggplot(bvmres) + theme_bw() + 
  facet_grid(rows = vars(measure), scales = "free", switch = "y") +

  # Main delimitations of the plot with labels
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0, linetype = 2) +
  
  # Titles and theme
  labs(x = expression(Feasibility ~ gamma), y = "") + 
  theme(panel.grid.minor = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "bottom", legend.direction = "vertical")

#----- Create plots for each DGM and type

# Loop over type of result
for (tp in c("mat", "overall")){
  
  # Loop over DGMs
  dgmplots <- lapply(dgmlabs, function(lb){
  
    # Select dataset
    d <- subset(bvmres, dgm == lb & type == tp)
    
    # Color palettes
    mods <- unique(d$model)
    cols <- map2(mods, colpals[seq_along(mods)], \(x, y){ 
      dfs <- unique(subset(d, model == x, df, drop = T))
      pal <- brewer.pal(9, y)[10 - 2 * seq_along(dfs)]
      names(pal) <- sprintf("%s, df = %i", x, dfs)
      pal
    })
    cols <- unlist(cols)
    
    # Shape palette
    shps <- map2(mods, shppal[seq_along(mods)], \(x, y){
      dfs <- unique(subset(d, model == x, df, drop = T))
      pal <- rep(y, length(dfs))
      names(pal) <- sprintf("%s, df = %i", x, dfs)
      pal
    }) 
    shps <- unlist(shps)
    
    # Prepare labels for feasibility
    ytxt <- subset(d, measure == bvm_meas[1]) |>
      summarise(y = max(est))
    xtxt <- data.frame(txt = feaslabs, x = c(0.1, -0.1), hjust = c(0, 1), 
      measure = bvmres$measure[1])
    feasdf <- expand.grid(seq_len(nrow(xtxt)), seq_len(nrow(ytxt)))
    feasdf <- cbind(xtxt[feasdf[[1]],], ytxt[feasdf[[2]],])
    
    # Plot
    plout + 
      
      # Feasibility labels
      geom_label(aes(x = x, y = y, label = txt, hjust = hjust), 
        linewidth = 0, label.padding = unit(0, "mm"), size = 3, 
        data = feasdf) +
      
      # Add lines and points to plot by selecting data
      geom_line(aes(x = gamma, y = est, col = spec), data = d) +
      geom_point(aes(x = gamma, y = est, col = spec, shape = spec), data = d) +
      # geom_linerange(aes(x = gamma, ymin = est - 2 * se, ymax = est + 2 * se, 
      #   col = spec, shape = spec), data = d) +
      
      # Scales
      scale_colour_manual(values = cols, name = "") + 
      scale_shape_manual(values = shps, name = "") + 
      
      # And the title
      labs(title = lb)
  })
  
  #----- Put plots together
  
  # Wrap and save
  wrap_plots(dgmplots, nrow = 1)
  ggsave(sprintf("figures/simu_bvm_%s.pdf", tp), height = 12, width = 12)
}

#-------------------------
# Coverage
#-------------------------

#----- Prepare data

# Performance measures
cov_meas <- c(normcov = "Normal coverage", simcov = "Monte Carlo coverage")

# Select scenarios and useful variables
covres <- subset(simures, n == 10000 & !conf) |>
  select(df, gamma, dgm, model, type, starts_with(names(cov_meas)))

# Pivot to longer for easier plotting
covres <- rename_with(covres, ~ paste0(.x, "_est"), all_of(names(cov_meas))) |>
  pivot_longer(cols = starts_with(names(cov_meas)), 
    names_to = c("measure", ".value"), names_sep = "_") |>
  mutate(measure = factor(measure, names(cov_meas), cov_meas))

# Remove Monte Carlo coverage for unconstrained
covres <- subset(covres, 
    !(model == "Unconstrained" & measure == "Monte Carlo coverage")) |>
  mutate(spec = sprintf("%s, %s", model, measure))


# Palettes
cols <- c(brewer.pal(9, colpals[1])[8], brewer.pal(9, colpals[2])[c(6,8)])
shps <- c(15:17)

#----- Plot outline

plout <- ggplot(covres) + theme_bw() + 
  facet_grid(rows = vars(df), scales = "free", 
    labeller = as_labeller(function(x) paste0("df = ", x))) +

  # Main delimitations of the plot with labels
  geom_hline(yintercept = .95) +
  geom_vline(xintercept = 0, linetype = 2) +
  
  # Titles and theme
  labs(x = expression(Feasibility ~ gamma), y = "") + 
  theme(panel.grid.minor = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "bottom", legend.direction = "vertical")

#----- Create plots for each DGM and type

# Loop over type of result
for (tp in c("mat", "overall")){
  
  # Loop over DGMs
  dgmplots <- lapply(dgmlabs, function(lb){
  
    # Select dataset
    d <- subset(covres, dgm == lb & type == tp)
    
    # Labels for palettes
    names(cols) <- names(shps) <- unique(d$spec)
    
    # Plot
    plout + 
      
      # Feasibility labels
      geom_label(x = 0.1, y = 0, label = feaslabs[1], 
        hjust = 0, vjust = 0, linewidth = 0, 
        label.padding = unit(0, "mm"), size = 3) +
      geom_label(x = -0.1, y = 0, label = feaslabs[2], 
        hjust = 1, vjust = 0, linewidth = 0, 
        label.padding = unit(0, "mm"), size = 3) +
      
      # Add lines and points to plot by selecting data
      geom_line(aes(x = gamma, y = est, col = spec), data = d) +
      geom_point(aes(x = gamma, y = est, col = spec, shape = spec), data = d) +
      # geom_linerange(aes(x = gamma, ymin = est - 2 * se, ymax = est + 2 * se, 
      #   col = spec, shape = spec), data = d) +
      
      # Scales
      scale_colour_manual(values = cols, name = "") + 
      scale_shape_manual(values = shps, name = "") + 
      
      # And the title
      labs(title = lb, y = "Coverage")
  })
  
  #----- Put plots together
  
  # Wrap and save
  wrap_plots(dgmplots, nrow = 1)
  ggsave(sprintf("figures/simu_coverage_%s.pdf", tp), height = 7, width = 12)
}


#-------------------------
# Full result: measures across parameters 
#-------------------------

#----- Set up parameters

# Default parameters when varying one
defpars <- list(n = 10000, gamma = 0, conf = F, df = 3)

# Names
parlabs <- c(n = "Number of cases", gamma = "Feasibility", 
  conf = "Confounding", df = "Degrees of freedom")

# Measures to show
meas <- c(bias = "Bias", empse = "Standard error", mse = "RMSE",
  normcov = "Coverage")

# References
yref <- c(bias = 0, empse = 0, mse = 0, normcov = .95)
xref <- c(n = NA, gamma = 0, conf = NA, df = NA)

# Color palette
cols <- sapply(1:2, function(i) brewer.pal(9, colpals[i])[10 - 2*i])
names(cols) <- c("Unconstrained", "Constrained")
shps <- 15:16

#----- Loop across the parameters 

for (tp in c("mat", "overall")){
  for (par in names(parlist)){
    
    # Select data
    pardf <- subset(simures, type == tp) |>
      mutate(model = ifelse(model == "Unconstrained", model, "Constrained"),
        par = .data[[par]])
    for (v in names(defpars[names(defpars) != par])) pardf <- filter(pardf, 
      .data[[v]] == defpars[[v]])
    
    # Pivot data
    # pardf <- select(pardf, model, dgm, par, all_of(names(meas))) |>
    #   pivot_longer(cols = all_of(names(meas)), 
    #     names_to = "measure", values_to = "est") |>
    #   mutate(measure = factor(measure, labels = meas))
    
    # Plot layout
    plout <- ggplot(pardf) + theme_bw() + 
      facet_wrap(~ dgm, scales = "free", nrow = 1) +
      theme(panel.grid.minor = element_blank(),
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text = element_text(size = 12),
        legend.position = "right", legend.direction = "vertical") + 
      labs(x = parlabs[par])
    
    # Go through the measures
    pls <- lapply(names(meas), \(m){
      
      # Plot
      pl <- plout + 
        
        # References
        geom_hline(yintercept = yref[m]) +
        geom_vline(xintercept = xref[par], linetype = 2) +
        
        # Add measure values
        geom_line(aes(x = par, y = .data[[m]], 
          col = model, shape = model)) + 
        geom_point(aes(x = par, y = .data[[m]], 
          col = model, shape = model)) + 
        
        # Labels and scales
        labs(y = meas[m]) + 
        scale_colour_manual(values = cols, name = "") + 
        scale_shape_manual(values = shps, name = "")
      
      # No strip labels if not top row
      if (m != names(meas)[1]) pl <- pl + theme(strip.text = element_blank())
      
      # Additional labels
      if (par == "gamma"){
        ytxt <- summarise(pardf, y = min(.data[[m]], yref[m]), .by = dgm)
        xtxt <- data.frame(txt = feaslabs, x = c(-0.1, 0.1), hjust = c(1, 0))
        feasdf <- expand.grid(seq_len(nrow(xtxt)), seq_len(nrow(ytxt)))
        feasdf <- cbind(xtxt[feasdf[[1]],], ytxt[feasdf[[2]],])
        pl <- pl + 
          geom_label(aes(x = x, y = y, label = txt, hjust = hjust), 
            linewidth = 0, label.padding = unit(0, "mm"), size = 3, 
            data = feasdf)
      }
      
      pl
    })
    
    # Put together and save
    wrap_plots(pls, ncol = 1, guides = "collect", axis_titles = "collect")
    ggsave(sprintf("figures/simures_%s_%s.pdf", tp, par), 
      height = 10, width = 10)
  }
}

#-------------------------
# Display sample of curves
#-------------------------

#----- Some parameters

# List of gammas and dfs
gams <- -1:1
dfs <- c(3, 5)

# Colours
cols <- sapply(1:2, function(i) brewer.pal(9, colpals[i])[10 - 2*i])
names(cols) <- dfs

#----- Data prep

# Select data and add info
selsc <- subset(scenarios, n == 1000 & !conf & gamma %in% gams & df %in% dfs, 
  sc, drop = T)
sampres <- filter(detres, sc %in% selsc, model != "Unconstrained") |>
  select(-matches(c("bias", "empse", "mse", "cov"))) |>
  left_join(scenarios)

# Select what is displayed (lag and overall)
sampres <- subset(sampres, (dgm == "DLM" & lag != "overall") | 
    (dgm != "DLM" & lag == "overall")) |>
  mutate(x = as.numeric(ifelse(dgm == "DLM", lag, at)), df = as.factor(df))

#----- Plot

# Go through DGMs
plots <- lapply(names(dgmlist), \(nm){
  
  # Select data 
  d <- subset(sampres, dgm == nm)
  
  # Layout
  plout <- ggplot(d) + theme_bw() + 
    facet_wrap(~ gamma, scales = "free", ncol = 1, 
      labeller = as_labeller(function(x) paste0("Feasibility = ", x))) +
    geom_hline(yintercept = 0) + 
    labs(title = nm, x = ifelse(nm == "DLM", "Lag", "Var"), y = "log RR") +
    theme(panel.grid.minor = element_blank(),
      strip.placement = "outside",
      strip.background = element_blank(),
      strip.text = element_text(size = 12),
      legend.position = "right", legend.direction = "vertical")
  
  # Add curves  
  for (i in 1:nsamp) plout <- plout + geom_line(
    aes(x = x, y = .data[[sprintf("fit%i", i)]], col = df, group = df),
    alpha = .5)
  plout <- plout + geom_line(aes(x = x, y = true), col = "black", linewidth = 1)
  
  # Scales
  plout <- plout + 
    scale_colour_manual(values = cols, name = "Degrees of freedom")
})

# Put together
wrap_plots(plots, nrow = 1, axis_titles = "collect", guides = "collect")
