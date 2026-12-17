################################################################################
# PROJECT FUNCTIONS, SOURCED OR ORIGINAL
################################################################################

qAIC <- function(object, k = 2, df = "edf", ...){
  
  # Degrees of freedom
  df <- match.arg(df, c("edf", "odf", "udf"))
  dfvec <- edf(object, ...)
  
  # Extract response
  mf <- model.frame(object)
  y <- object$y %||% model.response(model.frame(object))
  
  # Get logLik
  fam <- gsub("quasi", "", family(object)$family)
  fam <- get(fam, mode = "function", envir = parent.frame())()
  loglik <- fam$aic(y = y, n = NROW(y), mu = object$fitted.values, 
    wt = object$prior.weights)
  
  # Dispersion parameter
  phi <- summary(object)$dispersion
  
  # Compute qAIC
  loglik + k * unname(dfvec[df]) * phi
}
