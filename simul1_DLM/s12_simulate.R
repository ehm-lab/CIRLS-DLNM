################################################################################
#
# Simulation study
# 2. Run simulations
#
################################################################################

#-------------------
# Prepare simulations
#-------------------

#----- Full list of scenarios

# Expand scenarios
scenarios <- expand.grid(c(dgmpars, list(lrf = names(lrfs)))) |> 
  # Add id
  mutate(sc = seq_len(n())) |> relocate(sc)

#--------------------
# Initialise and loop over scenarios
#--------------------

# Intialise progress
cat("Starting simulations: ", format(Sys.time(), "%Y-%m-%d %X"), "\n", 
  file = sprintf("%s/trace.txt", respath))

# Prepare results folder
unlink(sprintf("%s/results", respath), recursive = TRUE)
dir.create(sprintf("%s/results", respath), recursive = T)

# Save scenarios
write.csv(scenarios, sprintf("%s/scenarios.csv", respath), 
  quote = F, row.names = F)

# Plan parallelisation
plan(multisession)
futpars <- list(seed = 1234, packages = c(pkgs, "cirls"), globals = ls())

# Loop 
simures <- foreach(sc = iter(scenarios, by = "row"), .errorhandling = "pass",
  .options.future = futpars) %dofuture%
{
  
  #--------------------
  # Generate data
  #--------------------
  
  # Get lag-response function
  lrftrue <- lrfs[[sc$lrf]](seqlag, sc$rr)
  ovtrue <- sum(lrftrue)
  true <- c(lrftrue, ovtrue)
  
  # Compute cumulative effect
  pred <- Xhist %*% lrftrue

  # Recentre linear predictor according to wanted number of cases
  pred <- pred - log(sum(exp(pred), na.rm = T)) + log(sc$n)
  
  # Generate response
  suppressWarnings({
    Y <- replicate(nsim, rpois(nrow(london), exp(pred)))
  })

  #--------------------
  # Fit models and extract results
  #--------------------
  
  # Loop through the models
  scres <- imap(conslist, \(cons, lab){
    
    #----- Fit model and extract results
    # cnt <- 0
    cmres <- apply(Y, 2, simplify = F, FUN = function(y){ 
    
      # cat(cnt <<- cnt+1, "")
      # Initialise results data.frame
      lrfres <- data.frame(lag = seqlag)
      
      # Fit GLM
      cm <- glm(y ~ cb, family = "poisson", method = "cirls.fit", 
        constr = cons)
      
      # Simulate coefficients and matfits
      simcoefs <- simulCoef(cm, nsim = 1000)
      
      # Extract variance-covariance matrix
      v <- var(simcoefs)
      
      # Predict lag-response function, extract fit and ci
      ind <- grep("cb", names(coef(cm)))
      cp <- crosspred(cb, coef = coef(cm)[ind], vcov = v[ind, ind], 
        cen = 0, at = 1, model.link = "log")
      lrfres <- mutate(lrfres, fit = c(cp$matfit), 
        low = fit - z * c(cp$matse), hi = fit + z * c(cp$matse))
      
      # Extract overall cumulative
      ovres <- c(fit = unname(cp$allfit), 
        low = unname(cp$allfit - z * cp$allse),
        hi = unname(cp$allfit + z * cp$allse))
      
      # Put together LRF and overall estimate
      rbind(lrfres, data.frame(lag = "overall", t(ovres)))
    })
    
    #----- Extract LRF results
    
    # Transpose list and create matrices
    cmres <- list_transpose(cmres) |> 
      lapply(\(x) do.call(cbind, x))
    
    # Estimation error
    matdiff <- cmres$fit - true
    
    # Coverage
    inc <- cmres$low <= true & cmres$hi >= true
    
    # Number of simulations that went through
    nok <- sum(apply(cmres$fit, 2, \(x) !all(is.na(x))))

    #----- Compute detailed performance measures
    
    # Initialise result data.frame
    detperf <- data.frame(lag = cmres$lag[,1],
        
      # Add true
      true = true,
        
      # Bias
      bias = rowMeans(matdiff, na.rm = T),
      bias_se = apply(cmres$fit, 1, function(x) sqrt(var(x, na.rm = T) / nok)),
        
      # Standard error
      empse = apply(cmres$fit, 1, sd, na.rm = T),
      empse_se = apply(cmres$fit, 1, sd, na.rm = T) / sqrt(2 * (nok - 1)),
        
      # MSE
      mse = rowMeans(matdiff^2, na.rm = T),
      mse_se = apply(matdiff^2, 1, sd, na.rm = T) / sqrt(nok),
        
      # Normal coverage
      cov = rowMeans(inc, na.rm = T),
      cov_se = sqrt(rowMeans(inc, na.rm = T) * 
          (1 - rowMeans(inc, na.rm = T)) / nok)
    )
    
    #----- Compute aggregated performance measures
    
    # Index to select
    indlrf <- detperf$lag != "overall"
    
    # In a new data.frame
    aggperf <- data.frame(lag = "aggregated") |> mutate(
        
      # Compute (absolute) bias for the whole LRF
      bias = mean(abs(matdiff[indlrf,]), na.rm = T),
      bias_se = sd(abs(matdiff[indlrf,]), na.rm = T) / 
        sqrt((nok * (maxlag + 1))),
        
      # Standard error
      empse = sd(cmres$fit[indlrf,], na.rm = T),
      empse_se = empse / sqrt(2 * (nok - 1) * (maxlag + 1)),
        
      # MSE
      mse = mean(matdiff[indlrf,]^2, na.rm = T),
      mse_se = sd(matdiff[indlrf,]^2, na.rm = T) / sqrt(nok * (maxlag + 1)),
        
      # Normal coverage
      cov = mean(inc[indlrf,], na.rm = T),
      cov_se = sqrt(cov * (1 - cov) / (nok * (maxlag + 1)))
    )
    
    #----- Tidy and return
    
    # Add a sample of curves
    colnames(cmres$fit) <- sprintf("fit%i", 1:nsim)
    detperf <- cbind(detperf, cmres$fit[,seq_len(nsamp)])
    
    # Add aggregated
    detperf <- bind_rows(detperf, aggperf)

    # Return
    detperf
  })
  
  #----- Put together and return
  
  # Trace
  cat("Completed scenario", sc$sc, "-", format(Sys.time(), "%Y-%m-%d %X"), "\n",
    file = sprintf("%s/trace.txt", respath), append = T)
  
  # Names the different models and transpose list
  names(scres) <- names(conslist)
  
  # Write detailed results
  bind_rows(scres, .id = "model") |>
    write_csv_arrow(sprintf("%s/results/sc%i.csv", respath, sc$sc))
  
  # Report
  NULL
}

# Finish line
cat("Success!\n", file = sprintf("%s/trace.txt", respath), append = T)

# Add names
names(simures) <- scenarios$sc

# Check errors
errind <- sapply(simures, inherits, "error")
cat("Failed simulations: ", paste(which(errind), collapse = ", "), 
  file = sprintf("%s/trace.txt", respath), append = T)