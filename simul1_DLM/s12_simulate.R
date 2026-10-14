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

# Expand scenarios, including the common parameters
# scenarios <- expand.grid(lrf = names(lrfs), cons = names(cons)) |>
  
# List of scenarios with id
scenarios <- data.frame(lrf = names(lrfs)) |> mutate(sc = seq_len(n())) |>
  relocate(sc)

#----- Initialise exposure variable

# Get exposure from london data (in cirls), and standardise
X <- london[[varname]]
X <- (X - min(X, na.rm = T)) / diff(range(X, na.rm = T)) * 10

# Get exposure history
seqlag <- 0:cbpars$lag
Xhist <- sapply(seqlag, dplyr::lag, x = X)

# Expand crossbasis
cb <- do.call(crossbasis, c(list(x = X), cbpars))
  
#----- Compute true associations

# Compute true LRF for each one
truelrfs <- lapply(lrfs, do.call, list(lag = seqlag))

# Overall cumulative
truecumu <- sapply(truelrfs, sum)

#--------------------
# Initialise and loop over scenarios
#--------------------

# Intialise progress
cat("Starting simulations: ", format(Sys.time(), "%Y-%m-%d %X"), "\n", 
  file = "simul1_DLM/trace.txt")

# Prepare results folder
unlink(respath, recursive = TRUE)
dir.create(respath, recursive = T)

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
  true <- 0.1 * truelrfs[[sc$lrf]]
  ovtrue <- sum(true)
  
  # Compute cumulative effect
  pred <- Xhist %*% true

  # Recentre linear predictor according to wanted number of cases
  pred <- pred - log(sum(exp(pred), na.rm = T)) + log(n)
  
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
      fit <- c(cp$matfit)
      normlow <- fit - z * c(cp$matse)
      normhi <- fit + z * c(cp$matse)
      
      # Extract overall cumulative
      ovfit <- cp$allfit
      ovnormlow <- cp$allfit - z * cp$allse
      ovnormhi <- cp$allfit + z * cp$allse
      
      # Simulated matfits
      Xpred <- dlnm:::mkXpred("cb", cb, 1, 1, seqlag, 0)
      sims <- Xpred %*% t(simcoefs[,ind])
      simci <- apply(sims, 1, quantile, c(al / 2, 1 - al / 2)) 
      
      # Simulated overall cumulative
      ovsims <- colSums(sims)
      ovsimci <- quantile(ovsims, c(al / 2, 1 - al / 2)) 

      # Stack LRF and overall results
      dfres <- data.frame(lag = c(seqlag, "overall"), fit = c(fit, ovfit), 
        normlow = c(normlow, ovnormlow), normhi = c(normhi, ovnormhi), 
        simlow = c(simci[1,], ovsimci[1]), simhi = c(simci[2,], ovsimci[2]))
      
      # Compute edf and log-likelihood
      ll <- logLik(cm)
      
      # Return results with edf and AIC
      list(res = dfres, aic = AIC(ll), edf = attr(ll, "df"))
    })
    
    #----- Extract simulated results
    
    # Extract matfit surfaces
    fits <- sapply(cmres, function(x) x$res$fit)
    
    # Estimation error
    truevec <- c(true, ovtrue)
    matdiff <- fits - truevec
    
    # "Normal" CIs
    lows <- sapply(cmres, function(x) x$res$normlow)
    highs <- sapply(cmres, function(x) x$res$normhi)
    inc <- lows <= truevec & highs >= truevec
    
    # Simulated CIs
    lows <- sapply(cmres, function(x) x$res$simlow)
    highs <- sapply(cmres, function(x) x$res$simhi)
    siminc <- lows <= truevec & highs >= truevec
    
    # Extract AICs
    aics <- sapply(cmres, "[[", "aic")
    dfs <- sapply(cmres, "[[", "edf")
    
    #----- Compute detailed performance measures
    
    # Initialise result data.frame
    detperf <- data.frame(lag = cmres[[1]]$res$lag,
        
      # Add true
      true = truevec,
        
      # Bias
      bias = rowMeans(matdiff, na.rm = T),
      bias_se = apply(fits, 1, function(x) sqrt(var(x, na.rm = T)/nsim)),
        
      # Standard error
      empse = apply(fits, 1, sd, na.rm = T),
      empse_se = apply(fits, 1, sd, na.rm = T) / sqrt(2 * (nsim - 1)),
        
      # MSE
      mse = rowMeans(matdiff^2, na.rm = T),
      mse_se = apply(matdiff^2, 1, sd, na.rm = T) / sqrt(nsim),
        
      # Normal coverage
      normcov = rowMeans(inc, na.rm = T),
      normcov_se = sqrt(rowMeans(inc, na.rm = T) * 
          (1 - rowMeans(inc, na.rm = T)) / nsim),
        
      # Simulation coverage
      simcov = rowMeans(siminc, na.rm = T),
      simcov_se = sqrt(rowMeans(siminc, na.rm = T) * 
          (1 - rowMeans(siminc, na.rm = T)) / nsim)
    )
    
    #----- Compute aggregated performance measures for lag-response function
    
    # Get dimensions and true
    # Account for potential failures in some models
    nl <- NROW(detperf) - 1
    ns <- sum(!is.na(matdiff[1,])) * nl
    ind <- 1:nl
    
    # Initialise
    aggperf <- data.frame(type = "lrf", 
      
      # Bias
      bias = mean(matdiff[ind,], na.rm = T),
      bias_se = sd(matdiff[ind,], na.rm = T) / sqrt(ns),
          
      # Standard error
      empse = sd(fits[ind,], na.rm = T),
      empse_se = sd(fits[ind,], na.rm = T) / sqrt(2 * (ns - 1)),
      
      # MSE
      mse = mean(matdiff[ind,]^2, na.rm = T),
      mse_se = sd(matdiff[ind,]^2, na.rm = T) / sqrt(ns),
      
      # Normal coverage
      normcov = mean(inc[ind,], na.rm = T),
      normcov_se = sqrt(mean(inc[ind,], na.rm = T) * 
          (1 - mean(inc[ind,], na.rm = T)) / ns),
      
      # Simulation coverage
      simcov = mean(siminc[ind,], na.rm = T),
      simcov_se = sqrt(mean(siminc[ind,], na.rm = T) * 
          (1 - mean(siminc[ind,], na.rm = T)) / ns)
    )
    
    # Add the performances of overall
    aggperf <- tail(detperf, 1) |>
      rename(type = "lag") |>
      select(!true) |>
      rbind(aggperf)
    
    #----- Tidy and return
    
    # Remove overall from detailed result and add a sample of curves
    colnames(fits) <- sprintf("fit%i", 1:nsim)
    detperf <- cbind(detperf, fits[,seq_len(nsamp)])
    detperf <- detperf[ind,]

    # Add df and AIC
    aggperf <- mutate(aggperf, 
      aic = mean(aics, na.rm = T), aic_se = sd(aics, na.rm = T) / sqrt(nsim),
      edf = mean(dfs, na.rm = T), edf_se = sd(dfs, na.rm = T) / sqrt(nsim))
    
    #----- Return
    list(detailed = detperf, aggregated = remove_rownames(aggperf))
    
  })
  
  #----- Put together and return
  
  # Trace
  cat("Completed scenario", sc$sc, "-", format(Sys.time(), "%Y-%m-%d %X"), "\n",
    file = "simul1_DLM/trace.txt", append = T)
  
  # Names the different models and transpose list
  names(scres) <- names(conslist)
  scres <- list_transpose(scres)
  
  # Write detailed results
  bind_rows(scres$detailed, .id = "model") |>
    write_csv_arrow(sprintf("%s/detailed_sc%i.csv", respath, sc$sc))
  
  # Return aggregated results
  bind_rows(scres$aggregated, .id = "model")
}

# Add names
names(simures) <- scenarios$sc

# Check errors
ind <- sapply(simures, inherits, "error")

# Bind and save
bind_rows(simures[!ind], .id = "sc") |>
  write_csv_arrow(sprintf("%s/aggregated.csv", respath))