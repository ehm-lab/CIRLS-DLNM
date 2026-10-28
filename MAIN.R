################################################################################
# INITIALISE GLOBAL PROJECT SETTINGS
################################################################################

#--------------------
# Initialise global project settings
#--------------------

# Necessary packages
source("packages.R")

# Other useful functions
# source("functions.R")

#--------------------
# Run simulations
#--------------------

# First simulation
source("simul1_DLM/s11_scenarios.R")
source("simul1_DLM/s12_simulate.R")
# source("simul1_DLM/s13_plots.R")

# Second one
source("simul2_Temperature/s21_scenarios.R")
source("simul2_Temperature/s22_simulate.R")
# source("simul2_Temperature/s23_plots.R")

#--------------------
# Application
#--------------------

