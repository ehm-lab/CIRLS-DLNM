################################################################################
#
# Simulation study
# 4. Supplementary exhibits
#
################################################################################

#-------------------------
# Table: result of aggregated perf of LRF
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
tabdat <- subset(detres, lag == "aggregated" & n == npl & rr == rrpl) |> 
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
writeLines(tab, "0_manuscript/figures/TabS1.txt")

#-------------------------
# Plot of perf for different scenarios
#-------------------------

#----- Prepare data

# Select aggregated 
aggdat <- subset(detres, lag == "aggregated" & rr > 1)

# Labeller function
addrr <- function(x) paste0("RR = ", x)

#----- Plot

# Initialise the plot with theme elements
pl <- ggplot(aggdat) + theme_bw() + 
  theme(panel.grid.minor = element_blank(),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text = element_text(size = 12),
    legend.position = "right", legend.direction = "vertical") +
  
  # Add labels
  labs(x = "Number of cases", y = "RMSE")

#----- For each LRF, create plots separately

# Loop across LRF
lrfplots <- sapply(seq_along(lrfs), \(m){
  
  # Change data
  lrfnm <- names(lrfs)[m]
  lrfres <- subset(aggdat, lrf == lrfnm & rr > 1)
  
  # Add curves
  lrfpl <- pl + 
    geom_line(aes(x = n, y = sqrt(mse), group = model, col = model), 
      data = lrfres) + 
    geom_point(aes(x = n, y = sqrt(mse), col = model, shape = model), 
      size = 2, data = lrfres)
  
  # Title and scales
  lrfpl <- lrfpl + labs(title = lrfnm) + 
    scale_x_log10() + 
    scale_color_manual(values = colpals[[lrfnm]], name = "") + 
    scale_shape_manual(values = pchs, name = "")
  
  # Wrap
  lrfpl <- lrfpl + facet_wrap(~ rr, nrow = 1, labeller = as_labeller(addrr))
  
  lrfpl
})

#----- Other plot for no association

# Extract data
nodat <- subset(detres, lag == "aggregated" & rr == 1 & lrf == names(lrfs)[1])

# Plot
plno <- pl + 
  geom_line(aes(x = n, y = sqrt(mse), group = model, col = model), 
    data = nodat) + 
  geom_point(aes(x = n, y = sqrt(mse), col = model, shape = model), 
    size = 2, data = nodat)

  # Title and scales
  plno <- plno + labs(title = "No association") + 
    scale_x_log10() + 
    scale_color_manual(values = colpals[[1]], name = "") + 
    scale_shape_manual(values = pchs, name = "")
  

#----- Put together and save

wrap_plots(c(list(plno), lrfplots), ncol = 1)
ggsave("0_manuscript/figures/FigS2.pdf", height = 10, width = 7)
  