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

# Add scenario id
scenarios <- cbind(sc = 1:NROW(scenarios), scenarios)

# Number of total scenarios
nsc <- NROW(scenarios)

#--------------------
# Initialise and loop over scenarios
#--------------------

# Intialise progress
cat("Starting simulations: ", format(Sys.time(), "%Y-%m-%d %X"), "\n", 
  file = "outputs/trace.txt")

# Plan parallelisation
plan(multisession)
futpars <- list(seed = 1234, packages = pkgs)

# Loop 
simures <- foreach(sc = iter(scenarios, by = "row"), 
  .options.future = futpars) %dofuture%
{
  
  # Get the data-generating mechanism components
  dgm <- eval(dgmlist[[sc$dgm]])
  
  #--------------------
  # Generate data
  #--------------------
  
  # Get exposure from london data, and standardise
  X <- london[[dgm$getX]]
  X <- (X - min(X, na.rm = T)) / diff(range(X, na.rm = T)) * 10
  
  # Get exposure history
  seqlag <- 0:maxlag
  Xhist <- sapply(seqlag, dplyr::lag, x = X)
  
  # Compute cumulative effect
  pred <- apply(Xhist, 1, 
    function(hist) sum(dgm$fassoc(hist, seqlag, sc$gamma)))
  
  # Add confounding mechanisms
  if (sc$conf) pred <- pred + conf
  
  # Recentre linear predictor according to wanted number of cases
  pred <- scale(pred, scale = FALSE) + log(sc$n / sum(complete.cases(pred)))
  
  # Generate response
  suppressWarnings({
    Y <- replicate(nsim, rpois(nrow(london), exp(pred)))
  })
  
  #--------------------
  # Fit models and extract results
  #--------------------
  
  #----- True surface for comparison
  truesurf <- outer(dgm$at, seqlag, dgm$fassoc, gamma = sc$gamma)
  
  # Create crossbasis
  cb <- do.call(crossbasis, c(list(x = X), dgm$cbpars))
  
  #----- Unconstrained model
  umres <- apply(Y, 2, simplify = F, FUN = function(y){ 
    
    # Fit GLM
    um <- glm(y ~ cb, family = "poisson")
    
    # Extract surface directly
    crosspred(cb, um, cen = dgm$cen, at = dgm$at)$matfit
  })
  
  #----- Constrained model
  cmres <- apply(Y, 2, simplify = F, FUN = function(y){ 
    
    # Fit GLM
    cm <- glm(y ~ cb, family = "poisson", method = "cirls.fit", 
      constr = dgm$cons)
    
    # Extract variance-covariance matrix
    v <- vcov(cm)
    
    # Compute surface
    ind <- grep("cb", names(coef(cm)))
    cp <- crosspred(cb, coef = coef(cm)[ind], vcov = v[ind, ind], 
      cen = dgm$cen, at = dgm$at, model.link = "log")
    
    # Simulate coefficients and matfits
    simcoefs <- simulCoef(cm, nsim = 1000)
    simfits <- apply(simcoefs[,ind], 1, function(b) crosspred(cb, 
      coef = b, vcov = v[ind, ind], cen = dgm$cen, at = dgm$at, 
      model.link = "log")$matfit)
    
    # Other confidence intervals
    simci <- apply(simfits, 1, quantile, c(al / 2, 1 - al / 2))
  })
  
  #----- Put together and return
  
  # Trace
  cat("Completed scenario", sc$sc, "-", format(Sys.time(), "%Y-%m-%d %X"), "\n",
    file = "simulations/trace.txt", append = T)
  
  # Return

}

# Save results
save(simures, file = "outputs/simulation_results.RData")