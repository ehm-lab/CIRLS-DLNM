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
  file = "2_simulationsDLNM/trace.txt")

# Prepare results folder
unlink(respath, recursive = TRUE)
dir.create(respath, recursive = T)

# Save scenarios
write.csv(dgmscen, "2_simulationsDLNM/dgm_scenarios.csv", 
  quote = F, row.names = F)
write.csv(modscen, "2_simulationsDLNM/models.csv",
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
      # if (is.null(simcoefs)) return(data.frame(fit = NA, low = NA, hi = NA))
      if (is.null(simcoefs)) return(NULL)
      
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
    
    # Remove those that failed
    cmres <- cmres[!sapply(cmres, is.null)]
    
    #----- Extract simulated results
    
    # Transpose list and create matrices
    cmres <- list_transpose(cmres) |> 
      lapply(\(x) do.call(cbind, x))
    
    # Estimation error
    truevec <- c(truelong, ovtrue)
    matdiff <- cmres$fit - truevec
    
    # Coverage
    inc <- cmres$low <= truevec & cmres$hi >= truevec
    
    # Number of simulations that went through
    nok <- ncol(cmres$fit)
    
    #----- Compute detailed performance measures
    
    # Initialise result data.frame
    detperf <- expand.grid(
        at = as.character(seqvar), lag = c(seqlag, "overall")) |>
      mutate(  
      # Add true
      true = truevec,
        
      # Bias
      bias = rowMeans(matdiff, na.rm = T),
      bias_se = apply(cmres$fit, 1, function(x) sqrt(var(x, na.rm = T)/nok)),
        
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
    
    # Add a few fitted curves
    colnames(cmres$fit) <- sprintf("fit%i", 1:ncol(cmres$fit))
    detperf <- cbind(detperf, cmres$fit[,seq_len(nsamp)])
    
    #----- Aggregated results
    
    # Aggregate for overall and full surface
    aggperf <- tapply(seq_len(NROW(detperf)), detperf$lag == "overall", \(ind){
      data.frame(
        
      # Compute (absolute) bias for the whole LRF
      bias = mean(abs(rowMeans(matdiff[ind,])), na.rm = T),
      bias_se = sd(abs(rowMeans(matdiff[ind,])), na.rm = T) / sqrt(length(ind)),
        
      # Standard error
      empse = sd(cmres$fit[ind,], na.rm = T),
      empse_se = sd(cmres$fit[ind,], na.rm = T) / 
          sqrt(2 * (nok - 1) * length(ind)),
        
      # MSE
      mse = mean(matdiff[ind,]^2, na.rm = T),
      mse_se = sd(matdiff[ind,]^2, na.rm = T) / sqrt(nok * (length(ind))),
        
      # Normal coverage
      cov = mean(inc[ind,], na.rm = T),
      cov_se = sqrt(mean(inc[ind,], na.rm = T) * 
          (1 - mean(inc[ind,], na.rm = T)) / (nok * length(ind)))
      )
    }, simplify = F)
    
    # Name and bind
    names(aggperf) <- c("surf", "overall")
    aggperf <- do.call(rbind, aggperf) |> 
      rownames_to_column("at")
    
    #----- Centering (because why not)
    
    # Restriction on centering
    cenrng <- quantile(X, c(.25, .99), na.rm = T)
    indrng <- between(seqvar, cenrng[1], cenrng[2])
    
    # Overall index
    indov <- detperf$lag == "overall"
    
    # Extract centering
    cenind <- apply(cmres$fit[indov,][indrng,], 2, which.min) |> 
      lapply(\(x) ifelse(length(x) == 0, NA, x)) |> unlist()
    
    # Compute difference with true centering
    cenres <- seqvar[indrng][cenind]
    cendiff <- cenres - cen
    
    # Compute performance measures
    cenperf <- data.frame(at = "cen", lag = "cen", 
      
      # Add true
      true = cen,
        
      # Bias
      bias = mean(cendiff, na.rm = T),
      bias_se = sqrt(var(cendiff, na.rm = T) / nok),
        
      # Standard error
      empse = sd(cendiff, na.rm = T),
      empse_se = sd(cendiff, na.rm = T) / sqrt(2 * (nok - 1)),
        
      # MSE
      mse = mean(cendiff^2, na.rm = T),
      mse_se = sd(cendiff^2, na.rm = T) / sqrt(nok)
    )
    
    # Add a few centering
    cenperf <- cbind(cenperf, t(cenres[seq_len(nsamp)]))
    
    #----- Export the results
    
    # Put all together
    allperf <- bind_rows(detperf, aggperf, cenperf)
    
    # Trace
    cat("Completed dgm", sc$sc, "model", mod$sc, 
      format(Sys.time(), "%Y-%m-%d %X"), "\n",
      file = "2_simulationsDLNM/trace.txt", append = T)
    
    # Export detailed results
    write_csv_arrow(allperf, sprintf("%s/dgm%i_mod%i.csv", respath, 
      sc$sc, mod$sc))
    
    # Report
    NULL
  }
  
  # Return
  NULL
}

# Finish line
cat("Success!\n", file = "2_simulationsDLNM/trace.txt", append = T)

# Add names
names(simures) <- dgmscen$sc

# Check errors
errind <- sapply(simures, inherits, "error")
cat("Failed simulations: ", paste(which(errind), collapse = ", "), 
  file = "2_simulationsDLNM/trace.txt", append = T)