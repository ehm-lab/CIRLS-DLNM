################################################################################
# PROJECT PACKAGES
# 
# Only requires `pacman` to be installed
################################################################################

#----- cirls package

# At the moment, use the development version in GitHub
pacman::p_load_gh("PierreMasselot/cirls")

#----- All other packages

# List of packages
pkgs <- c(
  # Analysis
  "dlnm", "splines", 
  
  # Convenience
  "tidyverse", "doFuture", "iterators", "arrow", "stringi",
  
  # Plotting
  "RColorBrewer", "patchwork", "viridis", "scico", "kableExtra", "ggnewscale"
)

# Load (and install if not already done)
pacman::p_load(pkgs, character.only = TRUE)

