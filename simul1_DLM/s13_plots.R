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

#----- Aggregate results

# Aggregate LRF results (excluding overall)
aggres <- subset(detres, lag != "overall") |>
  summarise(absbias = mean(abs(bias)), 
    empse = sqrt(mean(empse^2)), 
    mse = mean(mse), 
    normcov = mean(normcov), simcov = mean(simcov),
    .by = c("model", "lrf"))

# Get overall
ovres <- mutate(detres, absbias = abs(bias)) |>
  subset(lag == "overall", colnames(aggres))

# Put together
aggres <- bind_rows(list(LRF = aggres, Overall = ovres), .id = "type")

# Code factor levels
aggres <- mutate(aggres, lrf = factor(lrf, levels = names(lrfs)),
  model = factor(model, levels = names(conslist)))

#-------------------------
# Figure: Sample curves
#-------------------------

# Remove the estimate for overall association
plotres <- subset(detres, lag != "overall") |>
  # Factors for plotting
  mutate(lrf = factor(lrf, levels = names(lrfs)), 
    model = factor(model, levels = names(conslist)),
    lag = as.integer(lag))

# Colors of average curves
# colpals <- list(
#   Short = c(Unconstrained = 4, Bound = 3, Decreasing = 3),
#   Peak = c(Unconstrained = 4, Bound = 3, Decreasing = 2),
#   Long = c(Unconstrained = 4, Bound = 2, Decreasing = 3)
# )
pal <- c(scico(1, begin = 0.4, end = 0.4, pal = "cork"), # Uncons
  scico(1, begin = 0.7, end = 0.7, pal = "cork"), # Good
  scico(1, begin = 0.8, end = 0.8, pal = "vik")) # Bad
colpals <- list(
  Short = c(Unconstrained = pal[1], Bound = pal[2], Decreasing = pal[2]),
  Peak = c(Unconstrained = pal[1], Bound = pal[2], Decreasing = pal[3]),
  Long = c(Unconstrained = pal[1], Bound = pal[3], Decreasing = pal[2])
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

#----- Reorganise table

# Variables to select and arranging order
arrvars <- c(Estimate = "type", 'True LRF' = "lrf", Model = "model")
dispmeas <- c('Absolute bias' = "absbias", "Standard Error" = "empse", 
  RMSE = "mse", Coverage = "normcov")

# Select variables, results and order
tabdat <- select(aggres, all_of(arrvars), all_of(dispmeas)) |>
  arrange(pick(all_of(names(arrvars))))

# Compute RMSE
tabdat$RMSE <- sqrt(tabdat$RMSE)

# Find the lowest value for each LRF type
# best <- summarise(tabdat, across(names(dispmeas), which.min), 
#   Coverage = which.min(abs(Coverage - .95)), .by = names(arrvars)[1:2])
best <- reframe(tabdat, across(names(dispmeas), ~ .x == min(.x)), 
  Coverage = abs(Coverage - .95) == min(abs(Coverage - .95)), 
  .by = names(arrvars)[1:2])

#----- Create latex table

# Initialise table and add names
tab <- kbl(tabdat[,-1], format = "latex", digits = 4, booktabs = T)

# Add group row and bold for best model
grpvar <- names(arrvars)[1]
for (i in unique(tabdat[[grpvar]])){ 
  tab <- pack_rows(tab, sprintf("Estimate: %s", i), 
    min(which(tabdat[[grpvar]] == i)), max(which(tabdat[[grpvar]] == i)))
}

# Add bold
for (j in names(dispmeas)) {
  # bvec <- rep(F, NROW(tabdat))
  # bvec[(seq_len(length(lrfs)) - 1) * length(conslist) + best[[j]]] <- T
  tab <- column_spec(tab, column = which(names(tabdat[,-1]) == j), bold = best[[j]])
}

# Merge some cells
tab <- collapse_rows(tab, columns = 1, valign = "top", latex_hline = "major")

# Export table
writeLines(tab, "manuscript/figures/Tab1.txt")
