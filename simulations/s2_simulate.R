################################################################################
#
# Simulation study
# 2. Run simulations
#
################################################################################

#-------------------
# Full list of scenarios
#-------------------

# Expand scenarios, including the common parameters
scenarios <- expand.grid(c(parlist, list(dgm = names(dgmlist))))

# Add the feasibility values
allfpars <- lapply(dgmlist, \(dgm) data.frame(fpar = eval(dgm$fpar$values))) |>
  bind_rows(.id = "dgm")
scenarios <- merge(scenarios, allfpars)

# Add scenario id
nsc <- NROW(scenarios)
scenarios <- cbind(sc = 1:nsc, scenarios)

#--------------------
# Initialise and loop over scenarios
#--------------------

# Initialise data
data(london)

# Intialise progress
cat("Starting simulations: ", format(Sys.time(), "%Y-%m-%d %X"), "\n", 
  file = "simulations/trace.txt")

# Prepare results folder
unlink("simulations/results", recursive = T)
dir.create("simulations/results/detailed", recursive = T)

# Save scenarios
write.csv(scenarios, "simulations/results/scenarios.csv", 
  quote = F, row.names = F)

# Plan parallelisation
plan(multisession)
futpars <- list(seed = 1234, packages = c(pkgs, "cirls"), globals = ls())

# Loop 
simures <- foreach(sc = iter(scenarios, by = "row"), .errorhandling = "pass",
  .options.future = futpars) %dofuture%
{
  
  # Get the data-generating mechanism components
  dgm <- eval(dgmlist[[sc$dgm]])
  
  #--------------------
  # Generate data
  #--------------------
  
  # Get exposure from london data (in cirls), and standardise
  X <- london[[dgm$getX]]
  X <- (X - min(X, na.rm = T)) / diff(range(X, na.rm = T)) * 10
  
  # Get exposure history
  seqlag <- 0:maxlag
  Xhist <- sapply(seqlag, dplyr::lag, x = X)
  
  # Compute cumulative effect
  pred <- apply(Xhist, 1, 
    function(hist) sum(dgm$fassoc(hist, seqlag, sc$fpar)))
  
  # Add confounding mechanisms
  if (sc$conf) pred <- pred + conf
  
  # Recentre linear predictor according to wanted number of cases
  pred <- scale(pred, scale = FALSE) + log(sc$n / sum(complete.cases(pred)))
  
  # Generate response
  suppressWarnings({
    Y <- replicate(nsim, rpois(nrow(london), exp(pred)))
  })
  
  #----- True surface for comparison
  
  # Full surface
  seqlagfit <- 0:dgm$cbpars$lag
  truesurf <- outer(dgm$at, seqlagfit, dgm$fassoc, fpar = sc$fpar)
  
  # Overall cumulative
  truecumu <- rowSums(truesurf)
  
  # Create crossbasis
  cb <- do.call(crossbasis, c(list(x = X), dgm$cbpars))
  
  #--------------------
  # Fit models and extract results
  #--------------------
  
  # Loop through the models
  scres <- foreach(cons = dgm$cons, sclab = names(dgm$cons)) %do% {
    
    #----- Fit model and extract results
    # cnt <- 0
    cmres <- apply(Y, 2, simplify = F, FUN = function(y){ 
    
      # cat(cnt <<- cnt+1, "")
      
      # Fit GLM
      cm <- glm(y ~ cb, family = "poisson", method = "cirls.fit", 
        constr = cons)
      
      # Simulate coefficients and matfits
      # The tryCatch is a temporary fix for some issues with simulCoef
      simcoefs <- tryCatch(simulCoef(cm, nsim = 1000),
        warning = function(w) list(
          cp = list(matfit = matrix(NA, length(dgm$at), dgm$cbpars$lag + 1),
            matse = matrix(NA, length(dgm$at), dgm$cbpars$lag + 1),
            allfit = rep(NA, length(dgm$at)), allse = rep(NA, length(dgm$at))), 
          simci = matrix(NA, 2, length(dgm$at) * (dgm$cbpars$lag + 1)), 
          simciall = matrix(NA, 2, length(dgm$at)), 
          aic = NA, edf = NA))
      if (is.list(simcoefs)) return(simcoefs)
      # simcoefs <- simulCoef(cm, nsim = 1000)
      
      # Extract variance-covariance matrix
      v <- var(simcoefs)
      
      # Compute surface
      ind <- grep("cb", names(coef(cm)))
      cp <- crosspred(cb, coef = coef(cm)[ind], vcov = v[ind, ind], 
        cen = dgm$cen, at = dgm$at, model.link = "log")
      
      # Simulated matfits
      Xpred <- dlnm:::mkXpred("cb", cb, dgm$at, dgm$at, seqlagfit, dgm$cen)
      sims <- Xpred %*% t(simcoefs[,ind])
      simci <- apply(sims, 1, quantile, c(al / 2, 1 - al / 2)) 
      
      # Simulated overall cumulative
      simsall <- apply(sims, 2, simplify = F, function(x) rowSums(
        matrix(x, length(dgm$at), length(seqlagfit)))) |> do.call(what = cbind)
      simciall <- apply(simsall, 1, quantile, c(al / 2, 1 - al / 2)) 
      
      # Complexity and AIC
      ll <- logLik(cm)
      
      # Return
      list(cp = cp, simci = simci, simciall = simciall, 
        aic = AIC(ll), edf = attr(ll, "df"))
    })
    
    #----- Extract simulated results
    
    # Extract matfit surfaces
    fits <- sapply(cmres, function(x) x$cp[c("matfit", "allfit")] |> 
        unlist())
    
    # Estimation error
    matdiff <- fits - c(truesurf, truecumu)
    
    # Extract normal confidence intervals
    lows <- sapply(cmres, function(x) unlist(x$cp[c("matfit", "allfit")]) - z *
      unlist(x$cp[c("matse", "allse")]))
    highs <- sapply(cmres, function(x) unlist(x$cp[c("matfit", "allfit")]) + z *
      unlist(x$cp[c("matse", "allse")]))
    between <- lows <= c(truesurf, truecumu) & highs >= c(truesurf, truecumu)
    
    # Extract CI from simulations
    simlows <- sapply(cmres, function(x) c(x$simci[1,], x$simciall[1,]))
    simhighs <- sapply(cmres, function(x) c(x$simci[2,], x$simciall[2,]))
    simbetween <- simlows <= c(truesurf, truecumu) & 
      simhighs >= c(truesurf, truecumu)
    
    # Extract AICs
    aics <- sapply(cmres, "[[", "aic")
    dfs <- sapply(cmres, "[[", "edf")
    
    #----- Compute detailed performance measures
    
    # Initialise result data.frame
    detperf <- expand.grid(at = dgm$at, lag = c(seqlagfit, "overall")) |>
      
      # Measures
      mutate(
        
        # Add true
        true = c(truesurf, truecumu),
        
        # Bias
        bias = rowMeans(matdiff, na.rm = T),
        bias_se = apply(fits, 1, function(x) sqrt(var(x, na.rm = T)/nsim)),
        
        # Standard error
        empse = apply(fits, 1, sd, na.rm = T),
        empse_se = empse / sqrt(2 * (nsim - 1)),
        
        # MSE
        mse = rowMeans(matdiff^2, na.rm = T),
        mse_se = apply(matdiff^2, 1, sd, na.rm = T) / sqrt(nsim),
        
        # Normal coverage
        normcov = rowMeans(between, na.rm = T),
        normcov_se = sqrt(normcov * (1 - normcov) / nsim),
        
        # Simulation coverage
        simcov = rowMeans(simbetween, na.rm = T),
        simcov_se = sqrt(simcov * (1 - simcov) / nsim)
      )
    
    # Add a few fitted curves
    colnames(fits) <- sprintf("fit%i", 1:nsim)
    detperf <- cbind(detperf, fits[,seq_len(nsamp)])
    
    #----- Some plotting (TEMP)
    
    # # Overall
    # ind <- detperf$lag == "overall"
    # samps <- fits[ind ,seq_len(nsamp)]
    # matplot(detperf$at[ind], samps, type = "l", col = "grey")
    # lines(dgm$at, truecumu, lwd = 2)
    # 
    # # Differences
    # matplot(detperf$at[ind], matdiff[ind, 1:10], type = "l", col = "grey")
    
    #----- Compute aggregated performance measures
    
    # To separate full surface from overall
    tfact <- ifelse(detperf$lag == "overall", "overall", "mat") |> as.factor()
    
    # Apply to whole surface and overall cumulative separately
    aggperf <- tapply(seq_len(nrow(detperf)), tfact, function(ind){
    
        # Get dimensions and true
        # Account for potential failures in some models
        ns <- length(ind) * sum(!is.na(matdiff[1,]))
        true <- c(truesurf, truecumu)[ind]
        
        # All performances into data.frame
        data.frame(
          # Bias
          bias = mean(matdiff[ind,], na.rm = T), 
          bias_se = sd(matdiff[ind,], na.rm = T) / sqrt(ns),
          
          # Standard error
          empse = sd(matdiff[ind,], na.rm = T),
          empse_se = sd(matdiff[ind,], na.rm = T) / sqrt(2 * (ns - 1)),
          
          # MSE
          mse = mean(matdiff[ind,]^2, na.rm = T),
          mse_se = sd(matdiff[ind,]^2, na.rm = T) / sqrt(ns),
          
          # Normal coverage
          normcov = mean(between[ind,], na.rm = T),
          normcov_se = sqrt(mean(between[ind,], na.rm = T) * 
              (1 - mean(between[ind,], na.rm = T)) / ns),
          
          # Simulation coverage
          simcov = mean(simbetween[ind,], na.rm = T),
          simcov_se = sqrt(mean(simbetween[ind,], na.rm = T) * 
              (1 - mean(simbetween[ind,], na.rm = T)) / ns)
        )
    })
    
    # Put together
    aggperf <- do.call("rbind", aggperf) |> mutate(type = names(aggperf))
    
    # Add df and AIC
    aggperf <- mutate(aggperf, 
      aic = mean(aics, na.rm = T), aic_se = sd(aics, na.rm = T) / sqrt(nsim),
      edf = mean(dfs, na.rm = T), edf_se = sd(dfs, na.rm = T) / sqrt(nsim))
    
    #----- Return
    list(detailed = detperf, aggregated = remove_rownames(aggperf))
    
  }
  
  #----- Put together and return
  
  # Trace
  cat("Completed scenario", sc$sc, "-", format(Sys.time(), "%Y-%m-%d %X"), "\n",
    file = "simulations/trace.txt", append = T)
  
  # Names the different models and transpose list
  names(scres) <- names(dgm$cons)
  scres <- list_transpose(scres)
  
  # Write detailed results
  bind_rows(scres$detailed, .id = "model") |>
    write_csv_arrow(sprintf("simulations/results/detailed/%i.csv", sc$sc))
  
  # Return aggregated results
  bind_rows(scres$aggregated, .id = "model")
}

# Add names
names(simures) <- scenarios$sc

# Check errors
ind <- sapply(simures, inherits, "error")

# Bind and save
bind_rows(simures[!ind], .id = "sc") |>
  write_csv_arrow("simulations/results/aggregated_results.csv")
# write.csv(simures, file = "outputs/simulation_results.csv", 
#   quote = F, row.names = F)