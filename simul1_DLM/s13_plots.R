################################################################################
#
# Simulation study
# 3. Plot results
#
################################################################################

source("simul1_DLM/s11_scenarios.R")

#-------------------------
# Read data
#-------------------------

#----- Scenarios

# Read list of scenarios
scenarios <- read.csv(sprintf("%s/scenarios.csv", respath))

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
    sc = as.integer(gsub("sc", "", str_extract(file, "sc\\d+"))),
    file = NULL) |>
  left_join(scenarios)

#----- Aggregated results

# Read
aggres <- read.csv(sprintf("%s/aggregated.csv", respath))

# Add scenario info
aggres <- left_join(aggres, scenarios)

# Code factor levels
aggres <- mutate(aggres, lrf = factor(lrf, levels = names(lrfs)), 
  model = factor(model, levels = names(conslist)),
  type = factor(type, c("lrf", "overall"), c("LRF", "Overall")))

#-------------------------
# Figure: Sample curves
#-------------------------

# Order factors
detres <- mutate(detres, lrf = factor(lrf, levels = names(lrfs)), 
  model = factor(model, levels = names(conslist)))

# Colors of average curves
colpals <- list(
  Short = c(Unconstrained = 4, Bound = 3, Decreasing = 3),
  Peak = c(Unconstrained = 4, Bound = 3, Decreasing = 2),
  Long = c(Unconstrained = 4, Bound = 2, Decreasing = 3)
)

#----- Create plot basic layout 

# Initialise the plot with theme elements
pl <- ggplot(detres) + theme_bw() + 
  theme(panel.grid.minor = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "right", legend.direction = "vertical") +
  
  # Add line and labels
  geom_hline(yintercept = 1, linetype = 2) + 
  labs(x = "Lag", y = "RR") + 
  
  # Facet
  facet_wrap(~ model, nrow = 1)

#----- For each LRF, create plots separately

# Loop across LRF
lrfplots <- sapply(seq_along(lrfs), \(m){
  
  # Change data
  lrfnm <- names(lrfs)[m]
  lrfres <- subset(detres, lrf == lrfnm)
  
  # Set coordinates and title
  lrfpl <- pl + coord_cartesian(ylim = 
      range(exp(c(lrfres$true, lrfres$true + lrfres$bias)))) + 
    labs(title = lrfnm)
  
  # Add sample curves
  for (i in seq_len(nsamp)) lrfpl <- lrfpl + 
    geom_line(aes(x = lag, y = exp(.data[[sprintf("fit%i", i)]])), 
      col = grey(.8), data = lrfres)
  
  # Add true and average
  lrfpl <- lrfpl + 
    geom_line(aes(x = lag, y = exp(true)), linewidth = 2, col = 1, 
      data = lrfres) +
    geom_line(aes(x = lag, y = exp(true + bias), col = model), 
      linewidth = 1, data = lrfres) + 
    scale_color_manual(values = colpals[[lrfnm]], guide = "none")
  
  lrfpl
})

#----- Put together and save

wrap_plots(lrfplots, ncol = 1)

# Save
ggsave("manuscript/figures/Fig1.pdf", height = 9, width = 10)

#-------------------------
# Table: results
#-------------------------

#----- Reorganise results

# Variables to select and arranging order
arrvars <- c("lrf", "model")
dispmeas <- c('Absolute bias' = "bias", "Standard Error" = "empse", MSE = "mse",
  Coverage = "simcov")

# Select variables, results and order
tabdat <- subset(aggres, type == "Overall") |>
  select(all_of(arrvars), all_of(dispmeas)) |>
  arrange(pick(all_of(arrvars)))

# Compute absolute bias
tabdat$`Absolute bias` <- abs(tabdat$`Absolute bias`)

# Find the lowest value for each LRF type
best <- summarise(tabdat, across(names(dispmeas), which.min), 
  Coverage = which.min(abs(Coverage - .95)), .by = lrf)

#----- Create latex table

# Initialise table and add names
tab <- kbl(tabdat[,-1], format = "latex", digits = 4, booktabs = T)

# Add group row and bold for best model
for (i in names(lrfs)){ 
  tab <- pack_rows(tab, i, min(which(tabdat$lrf == i)),
      max(which(tabdat$lrf == i)))
}

# Add bold
for (j in names(dispmeas)) {
  bvec <- rep(F, NROW(tabdat))
  bvec[(seq_len(length(lrfs)) - 1) * length(conslist) + best[[j]]] <- T
  tab <- column_spec(tab, column = which(names(tabdat[,-1]) == j), bold = bvec)
}

# Export table
writeLines(tab, "manuscript/figures/Tab1.txt")