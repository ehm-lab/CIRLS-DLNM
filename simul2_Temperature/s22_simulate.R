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
      # cm <- glm(y ~ cb + timebasis, family = "poisson", method = "cirls.fit", 
      #   constr = cons)
      
      # Simulate coefficients and matfits
      # The tryCatch is a temporary fix for some issues with simulCoef
      simcoefs <- tryCatch(simulCoef(cm, nsim = 10000),
        warning = function(w) NULL)
      if (is.null(simcoefs)) return(NULL)
      
      # Extract variance-covariance matrix
      v <- var(simcoefs)
      
      # Predict lag-response function, extract fit and ci
      ind <- grep("cb", names(coef(cm)))
      cp <- crosspred(cb, coef = coef(cm)[ind], vcov = v[ind, ind], 
        cen = cen, at = seqvar, model.link = "log")
      fit <- c(cp$matfit)
      normlow <- fit - z * c(cp$matse)
      normhi <- fit + z * c(cp$matse)
      
      # Extract overall cumulative
      ovfit <- cp$allfit
      ovnormlow <- cp$allfit - z * cp$allse
      ovnormhi <- cp$allfit + z * cp$allse
      
      # Simulated matfits
      sims <- Xpred %*% t(simcoefs[,ind])
      simci <- apply(sims, 1, quantile, c(al / 2, 1 - al / 2)) 
      
      # Simulated overall cumulative
      ovsims <- Xpredall %*% t(simcoefs[,ind])
      ovsimci <- apply(ovsims, 1, quantile, c(al / 2, 1 - al / 2)) 

      # Stack LRF and overall results
      dfres <- data.frame(fit = c(fit, ovfit), 
        normlow = c(normlow, ovnormlow), normhi = c(normhi, ovnormhi), 
        simlow = c(simci[1,], ovsimci[1,]), simhi = c(simci[2,], ovsimci[2,]))
      
      # Compute edf and log-likelihood
      ll <- logLik(cm)
      
      # Return results with edf and AIC
      list(res = dfres, aic = AIC(ll), edf = attr(ll, "df"))
    })
    
    #----- Extract simulated results
    
    # Extract matfit surfaces
    fits <- lapply(cmres, function(x) x$res$fit) |> do.call(what = cbind)
    
    # Estimation error
    truevec <- c(truelong, ovtrue)
    matdiff <- fits - truevec
    
    # "Normal" CIs
    lows <- lapply(cmres, function(x) x$res$normlow) |> do.call(what = cbind)
    highs <- lapply(cmres, function(x) x$res$normhi) |> do.call(what = cbind)
    inc <- lows <= truevec & highs >= truevec
    
    # Simulated CIs
    lows <- lapply(cmres, function(x) x$res$simlow) |> do.call(what = cbind)
    highs <- lapply(cmres, function(x) x$res$simhi) |> do.call(what = cbind)
    siminc <- lows <= truevec & highs >= truevec
    
    # Extract AICs
    aics <- lapply(cmres, "[[", "aic") |> unlist()
    dfs <- lapply(cmres, "[[", "edf") |> unlist()
    
    #----- Compute detailed performance measures
    
    # Initialise result data.frame
    detperf <- expand.grid(at = seqvar, lag = c(seqlag, "overall")) |>
      mutate(  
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
    
    # Add a few fitted curves
    colnames(fits) <- sprintf("fit%i", 1:ncol(fits))
    detperf <- cbind(detperf, fits[,seq_len(nsamp)])
    
    #----- Compute aggregated performance measures
    
    # To separate full surface from overall
    tfact <- ifelse(detperf$lag == "overall", "overall", "mat") |> as.factor()
    
    # Apply to whole surface and overall cumulative separately
    aggperf <- tapply(seq_len(nrow(detperf)), tfact, function(ind){
    
        # Get dimensions and true
        # Account for potential failures in some models
        ns <- length(ind) * sum(!is.na(matdiff[1,]))
        true <- truevec[ind]
        
        # All performances into data.frame
        data.frame(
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
    })
    
    # Put together
    aggperf <- do.call("rbind", aggperf) |> mutate(type = names(aggperf))
    
    # Add df and AIC
    aggperf <- mutate(aggperf, 
      aic = mean(aics, na.rm = T), aic_se = sd(aics, na.rm = T) / sqrt(nsim),
      edf = mean(dfs, na.rm = T), edf_se = sd(dfs, na.rm = T) / sqrt(nsim))
    
    #----- Export the results
    
    # Trace
    cat("Completed dgm", sc$sc, "model", mod$sc, 
      format(Sys.time(), "%Y-%m-%d %X"), "\n",
      file = "simul2_Temperature/trace.txt", append = T)
    
    # Export detailed results
    write_csv_arrow(detperf, sprintf("%s/detailed_dgm%i_mod%i.csv", respath, 
      sc$sc, mod$sc))
    
    # Return aggregated
    remove_rownames(aggperf)
  }
  
  #----- Put together and return

  # Return aggregated results
  bind_rows(dgmres, .id = "model")
}

# Add names
names(simures) <- scenarios$sc

# Check errors
ind <- sapply(simures, inherits, "error")

# Bind and save
bind_rows(simures[!ind], .id = "sc") |>
  write_csv_arrow(sprintf("%s/aggregated.csv", respath))