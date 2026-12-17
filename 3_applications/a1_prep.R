################################################################################
#
# Application
# Part 1: data loading and parameters
#
################################################################################

source("packages.R")
source("functions.R")

#------------------
# Data loading
#------------------

# Directory
dir <- "3_applications"

# Load the data, with appropriate classes
d <- read.csv(sprintf("%s/Ancona.csv", dir), check.names = "F",
  colClasses = c(date = "Date"))

# Number of years of data
ny <- round(nrow(d) / 365.25)

#------------------
# General parameters
#------------------

#----- Analysis

# Outcome variable
y <- select(d, starts_with("deaths")) |> rowSums()

# Number of degrees of freedom / year for seasonal component
dfs <- 7

# To predict temperature
per <- quantile(d$tmean, 
  c(seq(0, 1, by = .1), 2:98, seq(99, 100, by = .1)) / 100)

# For MMT
mmtrng <- quantile(d$tmean, c(.25, .99))
mmtind <- which(between(per, mmtrng[1], mmtrng[2]))


