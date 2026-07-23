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
  model = factor(model, levels = names(conslist)))

#-------------------------
# Figure: Sample curves
#-------------------------

# Order factors
detres <- mutate(detres, lrf = factor(lrf, levels = names(lrfs)), 
  model = factor(model, levels = names(conslist)))

# Initialise and theme
pl <- ggplot(detres) + theme_bw() + 
  theme(panel.grid.minor = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "right", legend.direction = "vertical")

# facetting
pl <- pl + facet_wrap(lrf ~ model, nrow = length(lrfs), 
    labeller = labeller(
      lrf = as_labeller(function(x) sprintf("LRF: %s",x)),
      model = as_labeller(function(x) sprintf("Model: %s",x))))

# Add curves
for (i in seq_len(nsamp)) pl <- pl + 
  geom_line(aes(x = lag, y = .data[[sprintf("fit%i", i)]]), col = grey(.8))
pl <- pl + 
  geom_line(aes(x = lag, y = true), linewidth = 2, col = 2) +
  geom_line(aes(x = lag, y = true + bias), linewidth = 1)

# Add ref line
pl <- pl + geom_hline(yintercept = 0, linetype = 2)

# Labels
pl <- pl + labs(x = "Lag", y = "log-RR")

# Save
ggsave("figures/Simul1_samples.pdf", pl, height = 10, width = 10)

#-------------------------
# Table: results
#-------------------------

#----- Reorganise results

# Order
tabdat <- arrange(aggres, type, lrf, model)

# Create string
dispmeas <- c(Bias = "bias", "Standard Error" = "empse", MSE = "mse", 
  "Coverage (normal)" = "normcov", "Coverage (simulated)")
