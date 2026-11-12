################################################################################
#
# Simulation study
# 2. Run simulations
#
################################################################################

#-------------------
# Full list of scenarios
#-------------------

# Expand data-generating mechanism scenarios
dgmscen <- expand.grid(dgmpars) |> mutate(sc = seq_len(n()))

# Expand model scenarios
modscen <- expand.grid(cb = names(cblist), cons = names(conslist)) |>
  mutate(sc = seq_len(n())) |> relocate(sc)

#--------------------
# Initialise and loop over scenarios
#--------------------

# Intialise progress
cat("Starting simulations: ", format(Sys.time(), "%Y-%m-%d %X"), "\n", 
  file = "simul2_Temperature/trace.txt")

# Prepare results folder
unlink(respath, recursive = TRUE)
dir.create(respath, recursive = T)

# Save scenarios
write.csv(dgmscen, sprintf("%s/dgm_scenarios.csv", respath), 
  quote = F, row.names = F)
write.csv(modscen, sprintf("%s/models.csv", respath), 
  quote = F, row.names = F)

# Plan parallelisation
plan(multisession)
futpars <- list(seed = 1234, packages = c(pkgs, "cirls"), globals = ls())

# Loop 
simures <- foreach(sc = iter(dgmscen, by = "row"), .errorhandling = "pass",
  .options.future = futpars) %dofuture%
{
  
  #--------------------
  # Generate data
  #--------------------
  
  # Recentre linear predictor according to wanted number of cases
  scpred <- scale(pred, scale = FALSE) + log(sc$n / sum(complete.cases(pred)))
  
  # Generate response
  suppressWarnings({
    Y <- replicate(nsim, rpois(length(pred), exp(scpred)))
  })

  #--------------------
  # Fit models and extract results
  #--------------------
  
  # Loop through the models
  dgmres <- foreach(mod = iter(modscen, by = "row")) %do% {
    
    #----- Define crossbasis
    
    # Add the specification
    cbmod <- cbpars
    cbmod$argvar <- modifyList(cbmod$argvar, cblist[[mod$cb]])
    
    # Compute crossbasis
    cb <- do.call(crossbasis, c(list(x = X), cbmod))
    
    # Compute tensor product basis matrix for prediction
    Xpred <- dlnm:::mkXpred("cb", cb, seqvar, seqvar, seqlag, cen)
    Xpredall <- array(Xpred, c(varres, maxlag + 1, ncol(Xpred))) |>
      apply(c(1,3), sum)
    
    # Define constraint
    cons <- conslist[[mod$cons]]
    
    #----- Fit model and extract results
    
    cmres <- apply(Y, 2, simplify = F, FUN = function(y){ 
      
      # Fit GLM
      cm <- glm(y ~ cb, family = "poisson", method = "cirls.fit", 
        constr = cons)
    
      # Simulate coefficients and matfits
      # The tryCatch is a temporary fix for some issues with simulCoef
      simcoefs <- tryCatch(simulCoef(cm, nsim = 10000),
        warning = function(w) NULL)
      if (is.null(simcoefs)) return(data.frame(fit = NA, low = NA, hi = NA))
      
      # Extract variance-covariance matrix
      v <- var(simcoefs)
      
      # Predict lag-response function, extract fit and ci
      ind <- grep("cb", names(coef(cm)))
      cp <- crosspred(cb, coef = coef(cm)[ind], vcov = v[ind, ind], 
        cen = cen, at = seqvar, model.link = "log")
      fit <- c(cp$matfit)
      low <- fit - z * c(cp$matse)
      hi <- fit + z * c(cp$matse)
      
      # Extract overall cumulative
      ovfit <- cp$allfit
      ovlow <- cp$allfit - z * cp$allse
      ovhi <- cp$allfit + z * cp$allse
      
      # Stack LRF and overall results
      dfres <- data.frame(fit = c(fit, ovfit), 
        low = c(low, ovlow), hi = c(hi, ovhi))
      
      # Return
      dfres
    })
    
    #----- Extract simulated results
    
    # Transpose list and create matrices
    cmres <- list_transpose(cmres) |> 
      lapply(\(x) do.call(cbind, x))
    
    # Estimation error
    truevec <- c(truelong, ovtrue)
    matdiff <- cmres$fit - truevec
    
    # Coverage
    inc <- cmres$low <= truevec & cmres$hi >= truevec
    
    #----- Compute detailed performance measures
    
    # Initialise result data.frame
    detperf <- expand.grid(at = seqvar, lag = c(seqlag, "overall")) |>
      mutate(  
      # Add true
      true = truevec,
        
      # Bias
      bias = rowMeans(matdiff, na.rm = T),
      bias_se = apply(cmres$fit, 1, function(x) sqrt(var(x, na.rm = T)/nsim)),
        
      # Standard error
      empse = apply(cmres$fit, 1, sd, na.rm = T),
      empse_se = apply(cmres$fit, 1, sd, na.rm = T) / sqrt(2 * (nsim - 1)),
        
      # MSE
      mse = rowMeans(matdiff^2, na.rm = T),
      mse_se = apply(matdiff^2, 1, sd, na.rm = T) / sqrt(nsim),
        
      # Normal coverage
      cov = rowMeans(inc, na.rm = T),
      cov_se = sqrt(rowMeans(inc, na.rm = T) * 
          (1 - rowMeans(inc, na.rm = T)) / nsim)
    )
    
    # Add a few fitted curves
    colnames(cmres$fit) <- sprintf("fit%i", 1:ncol(cmres$fit))
    detperf <- cbind(detperf, cmres$fit[,seq_len(nsamp)])
    
    #----- Export the results
    
    # Trace
    cat("Completed dgm", sc$sc, "model", mod$sc, 
      format(Sys.time(), "%Y-%m-%d %X"), "\n",
      file = "simul2_Temperature/trace.txt", append = T)
    
    # Export detailed results
    write_csv_arrow(detperf, sprintf("%s/detailed_dgm%i_mod%i.csv", respath, 
      sc$sc, mod$sc))
    
    # Report
    NULL
  }
  
  # Return
  NULL
}

# Finish line
cat("Success!\n", file = "simul2_Temperature/trace.txt", append = T)

# Add names
names(simures) <- dgmscen$sc

# Check errors
errind <- sapply(simures, inherits, "error")
cat("Failed simulations: ", paste(which(errind), collapse = ", "), 
  file = "simul2_Temperature/trace.txt", append = T)