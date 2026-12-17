################################################################################
#
# Simulation study
# 3. Plot results
#
################################################################################

source("1_simulationsDLM/s11_scenarios.R")

#-------------------------
# Read data
#-------------------------

#----- Scenarios

# Read list of scenarios
scenarios <- read.csv(sprintf("%s/scenarios.csv", respath))

#----- Detailed results

# Open the dataset
detres <- open_csv_dataset(sprintf("%s/results", respath), 
    col_types = schema(true = double())) |>
  mutate(file = add_filename()) |>
  collect()

# Extract scenario from filename
detres <- mutate(detres, 
    sc = as.integer(gsub("sc", "", str_extract(file, "sc\\d+"))),
    file = NULL) |>
  left_join(scenarios)

# Code factor levels
detres <- mutate(detres, lrf = factor(lrf, levels = names(lrfs)),
  model = factor(model, levels = names(conslist)))

#-------------------------
# Parameters
#-------------------------

# Scenario to display
npl <- 10000
rrpl <- 1.1

# Multiplicative factor for measures
fac <- 100

# Color palette
# colpals <- list(
#   Short = c(Unconstrained = 4, Bound = 3, Decreasing = 3),
#   Peak = c(Unconstrained = 4, Bound = 3, Decreasing = 2),
#   Long = c(Unconstrained = 4, Bound = 2, Decreasing = 3)
# )
pal <- c(scico(1, begin = 0.4, end = 0.4, pal = "cork"), # Uncons
  scico(1, begin = 0.7, end = 0.7, pal = "cork"), # Good
  scico(1, begin = 0.8, end = 0.8, pal = "vik")) # Bad

# Shape palette
pchs <- seq_along(conslist) + 14; names(pchs) <- names(conslist)

#-------------------------
# Figure: Sample curves
#-------------------------

# Keep only lag-specific rows as those that are numeric
# and select the scenario for display
plotres <- mutate(detres, lag = as.integer(lag)) |>
  subset(!is.na(lag) & n == npl & rr == rrpl)

# Colors of average curves
colpals <- list(
  Short = c(Unconstrained = pal[1], Boundary = pal[2], Decreasing = pal[2]),
  Peak = c(Unconstrained = pal[1], Boundary = pal[2], Decreasing = pal[3]),
  Long = c(Unconstrained = pal[1], Boundary = pal[3], Decreasing = pal[2])
)

#----- Create plot basic layout 

# Initialise the plot with theme elements
pl <- ggplot(plotres) + theme_bw() + 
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
  lrfres <- subset(plotres, lrf == lrfnm)
  
  # Set coordinates and title
  lrfpl <- pl + coord_cartesian(
      ylim = range(exp(c(lrfres$true, lrfres$true + lrfres$bias)))) + 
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
ggsave("0_manuscript/figures/Fig1.pdf", height = 9, width = 10)

#-------------------------
# Table: results
#-------------------------

#----- Parameters

# Variables to select and arranging order
arrvars <- c('True LRF' = "lrf", Model = "model")

# Measures to display
dispmeas <- c('Bias' = "bias", "Standard Error" = "empse", 
  RMSE = "mse", Coverage = "cov")

# Multiplicative factor
fac <- c(100, 100, 100, 1)

#----- Reorganise table

# Select scenarios and arrange
tabdat <- subset(detres, lag == "overall" & n == npl & rr == rrpl) |> 
  arrange(across(all_of(arrvars)))

# Compute RMSE
tabdat$mse <- sqrt(tabdat$mse)

# Select best model in each scenario
best <- reframe(tabdat, bias = abs(bias) == min(abs(bias)),
  empse = empse == min(empse),
  mse = mse == min(mse), 
  cov = abs(cov - .95) == min(abs(cov - .95)), 
  .by = lrf)
  
# Create new variables for measure (potentially with se)
newnm <- rep("", length(dispmeas))
for (i in seq_along(dispmeas)) {
  
  # Generate name
  newnm[i] <- names(dispmeas)[i]
  if (fac[i] != 1) newnm[i] <- paste0(newnm[i], " ($\\times$", fac[i], ")")
  
  # Create new variable
  tabdat[[newnm[i]]] <- tabdat[[dispmeas[i]]] * fac[i]
  # tabdat[[newnm[i]]] <- sprintf("%1.3f (%1.3f)", tabdat[[dispmeas[i]]] * fac[i], 
  #   tabdat[[sprintf("%s_se", dispmeas[i])]] * fac[i])
}

# Select variables
tabdat <- select(tabdat, all_of(arrvars), all_of(newnm))

#----- Create latex table

# Initialise table and add names
tab <- kbl(tabdat[,-1], format = "latex", digits = 4, booktabs = T,
  escape = F)

# Add group row and bold for best model
grpvar <- names(arrvars)[1]
for (i in unique(tabdat[[grpvar]])){ 
  tab <- pack_rows(tab, sprintf("Estimate: %s", i), 
    min(which(tabdat[[grpvar]] == i)), max(which(tabdat[[grpvar]] == i)))
}

# Add bold
for (j in seq_along(newnm)) {
  tab <- column_spec(tab, column = which(names(tabdat[,-1]) == newnm[j]), 
    bold = best[[j + 1]])
}

# Merge some cells
tab <- collapse_rows(tab, columns = 1, valign = "top", latex_hline = "major")

# Export table
writeLines(tab, "0_manuscript/figures/Tab1.txt")
