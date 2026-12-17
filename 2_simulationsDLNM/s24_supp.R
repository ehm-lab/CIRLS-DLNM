################################################################################
#
# Simulation study 2
# 4. Supplementary plots
#
################################################################################

#-------------------------
# Table: Performance measures of the full surface
#-------------------------

#----- Parameters

# Variables to select and arranging order
arrvars <- c(Specification = "cb", Constraint = "cons")

# Measures to display
dispmeas <- c('Absolute bias' = "bias", "Standard Error" = "empse", 
  RMSE = "mse", Coverage = "cov")

#----- Select data for table

# Select data and variables
tabdat <- subset(detres, cb %in% c("Classic", "10 df") & n == defpars$n & 
    at == "surf") |>
  select(all_of(arrvars), all_of(dispmeas)) |>
  arrange(pick(all_of(names(arrvars))))

# Compute RMSE
tabdat <- mutate(tabdat, RMSE = sqrt(RMSE))

# Select best model in each scenario
best <- reframe(tabdat, 
  bias = abs(.data[['Absolute bias']]) == min(abs(.data[['Absolute bias']])),
  empse = .data[['Standard Error']] == min(.data[['Standard Error']]),
  mse = RMSE == min(RMSE), 
  cov = abs(Coverage - .95) == min(abs(Coverage - .95)), 
  .by = Specification)

#----- Create latex table

# Initialise table and add names
tab <- kbl(tabdat[,-1], format = "latex", digits = 4, booktabs = T)

# Add group row and bold for best model
grpvar <- names(arrvars)[1]
for (i in unique(tabdat[[grpvar]])){ 
  tab <- pack_rows(tab, sprintf("Specification: %s", i), 
    min(which(tabdat[[grpvar]] == i)), max(which(tabdat[[grpvar]] == i)))
}

# Add bold
for (j in seq_along(dispmeas)) {
  tab <- column_spec(tab, 
    column = which(names(tabdat[,-1]) == names(dispmeas[j])), 
    bold = best[[j + 1]])
}

# Merge some cells
tab <- collapse_rows(tab, columns = 1, valign = "top", latex_hline = "major")

# Export table
writeLines(tab, "0_manuscript/figures/TabS2.txt")

# 
# #-------------------------
# # Table: Performance measures in estimating MMT
# #-------------------------
# 
# #----- Parameters
# 
# # Variables to select and arranging order
# arrvars <- c(Specification = "cb", Constraint = "cons")
# 
# # Measures to display
# dispmeas <- c('Absolute bias' = "bias", "Standard Error" = "empse", 
#   RMSE = "mse")
# 
# #----- Select data for table
# 
# # Select data and variables
# tabdat <- subset(detres, cb %in% c("Classic", "10 df") & n == defpars$n & 
#     at == "cen") |>
#   select(all_of(arrvars), all_of(dispmeas)) |>
#   arrange(pick(all_of(names(arrvars))))
# 
# # Compute RMSE
# tabdat <- mutate(tabdat, RMSE = sqrt(RMSE))
# 
# # Select best model in each scenario
# best <- reframe(tabdat, 
#   bias = abs(.data[['Absolute bias']]) == min(abs(.data[['Absolute bias']])),
#   empse = .data[['Standard Error']] == min(.data[['Standard Error']]),
#   mse = RMSE == min(RMSE),
#   .by = Specification)
# 
# #----- Create latex table
# 
# # Initialise table and add names
# tab <- kbl(tabdat[,-1], format = "latex", digits = 4, booktabs = T)
# 
# # Add group row and bold for best model
# grpvar <- names(arrvars)[1]
# for (i in unique(tabdat[[grpvar]])){ 
#   tab <- pack_rows(tab, sprintf("Specification: %s", i), 
#     min(which(tabdat[[grpvar]] == i)), max(which(tabdat[[grpvar]] == i)))
# }
# 
# # Add bold
# for (j in seq_along(dispmeas)) {
#   tab <- column_spec(tab, 
#     column = which(names(tabdat[,-1]) == names(dispmeas[j])), 
#     bold = best[[j + 1]])
# }
# 
# # Merge some cells
# tab <- collapse_rows(tab, columns = 1, valign = "top", latex_hline = "major")
# 
# # Export table
# writeLines(tab, "0_manuscript/figures/TabS3.txt")