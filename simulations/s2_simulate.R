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

# Initialise data
data(london)

# Intialise progress
cat("Starting simulations: ", format(Sys.time(), "%Y-%m-%d %X"), "\n", 
  file = "outputs/trace.txt")

# Plan parallelisation
plan(multisession)
futpars <- list(seed = 1234, packages = c(pkgs, "cirls"), globals = ls())

# Loop 
simures <- foreach(sc = iter(scenarios, by = "row"), 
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
    function(hist) sum(dgm$fassoc(hist, seqlag, sc$gamma)))
  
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
  truesurf <- outer(dgm$at, seqlag, dgm$fassoc, gamma = sc$gamma)
  
  # Overall cumulative
  truecumu <- rowSums(truesurf)
  
  # Create crossbasis
  cb <- do.call(crossbasis, c(list(x = X), dgm$cbpars))
  
  #--------------------
  # Fit models and extract results
  #--------------------
  
  # Loop through the models
  scres <- foreach(cons = dgm$cons) %do% {
    
    # Fit model and extract results
    cmres <- apply(Y, 2, simplify = F, FUN = function(y){ 
    
      # Fit GLM
      cm <- glm(y ~ cb, family = "poisson", method = "cirls.fit", 
        constr = cons)
      
      # Simulate coefficients and matfits
      simcoefs <- simulCoef(cm, nsim = 1000)
      
      # Extract variance-covariance matrix
      v <- var(simcoefs)
      
      # Compute surface
      ind <- grep("cb", names(coef(cm)))
      cp <- crosspred(cb, coef = coef(cm)[ind], vcov = v[ind, ind], 
        cen = dgm$cen, at = dgm$at, model.link = "log")
      
      # Simulated matfits
      Xpred <- dlnm:::mkXpred("cb", cb, dgm$at, dgm$at, seqlag, dgm$cen)
      sims <- Xpred %*% t(simcoefs[,ind])
      simci <- apply(sims, 1, quantile, c(al / 2, 1 - al / 2)) 
      
      # Simulated overall cumulative
      simsall <- apply(sims, 2, simplify = F, function(x) rowSums(
        matrix(x, length(dgm$at), length(seqlag)))) |> do.call(what = cbind)
      simciall <- apply(simsall, 1, quantile, c(al / 2, 1 - al / 2)) 
      
      # Return
      list(cp = cp, simci = simci, simciall = simciall)
    })
    
    #----- Performances estimating the surface
    
    # Extract matfit surfaces
    allmatfit <- sapply(cmres, function(x) c(x$cp$matfit))
    
    # Estimation error
    matdiff <- c(truesurf) - allmatfit
    
    # Bias
    matbias <- mean(matdiff)
    
    # Variance
    matvar <- var(c(allmatfit))
    
    # MSE
    matmse <- mean(matdiff^2)
    
    #----- Performances estimating the overall cumulative
    
    # Extract overall cumulatives
    allfits <- sapply(cmres, function(x) x$cp$allfit)
    
    # Estimation error
    cumudiff <- truecumu - allfits
    
    # Bias
    cumubias <- mean(cumudiff)
    
    # Variance
    cumuvar <- var(allfits)
    
    # RMSE
    cumumse <- mean(cumudiff^2)
    
    #----- Coverage of whole surface
    
    # Extract confidence interval
    matlow <- sapply(cmres, function(x) c(x$cp$matfit - z * x$cp$matse))
    mathi <- sapply(cmres, function(x) c(x$cp$matfit + z * x$cp$matse))
    
    # Coverage for the "normal" CI
    normcov <- mean(matlow <= c(truesurf) & mathi >= c(truesurf))
    
    # Extract CI from simulations
    simlow <- sapply(cmres, function(x) x$simci[1,])
    simhi <- sapply(cmres, function(x) x$simci[2,])
    
    # Coverage for "simulated" CI
    simcov <- mean(simlow <= c(truesurf) & simhi >= c(truesurf))
    
    #----- Coverage of overall cumulative
    
    # Extract confidence interval
    alllow <- sapply(cmres, function(x) c(x$cp$allfit - z * x$cp$allse))
    allhi <- sapply(cmres, function(x) c(x$cp$allfit + z * x$cp$allse))
    
    # Coverage for the "normal" CI
    allncov <- mean(alllow <= truecumu & allhi >= truecumu)
    
    # Extract CI from simulations
    simalllow <- sapply(cmres, function(x) x$simciall[1,])
    simallhi <- sapply(cmres, function(x) x$simciall[2,])
    
    # Coverage for "simulated" CI
    simallcov <- mean(simalllow <= truecumu & simallhi >= truecumu)
    
    #----- Return
    
    # Create data.frame
    data.frame(type = c("full", "overall"), bias = c(matbias, cumubias),
      var = c(matvar, cumuvar), mse = c(matmse, cumumse), 
      normcov = c(normcov, allncov), simcov = c(simcov, simallcov))
  }
  
  #----- Put together and return
  
  # Trace
  cat("Completed scenario", sc$sc, "-", format(Sys.time(), "%Y-%m-%d %X"), "\n",
    file = "simulations/trace.txt", append = T)
  
  # Bind results
  names(scres) <- names(dgm$cons)
  bound <- bind_rows(scres, .id = "cons")
  
  # Return with info on scenario
  data.frame(sc, bound)
}

# Save results
# write.csv(simures, file = "outputs/simulation_results.csv", 
#   quote = F, row.names = F)