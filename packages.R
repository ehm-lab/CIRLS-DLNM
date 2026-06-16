################################################################################
# PROJECT PACKAGES
################################################################################
pkgs <- c("pacman")

lapply(pkgs, function(pkg) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
})

gh_pkgs <- "ehm-lab/ehmfuns"

p_load_gh(gh_pkgs)

# ALSO

# pacman::p_load(pkgs, character.only = TRUE)

# potential to print names of loaded packages
rm(pkgs,gh_pkgs)
