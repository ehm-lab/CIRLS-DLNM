################################################################################
#
# Simulation study
# 4. Supplementary figures
#
################################################################################

#-------------------
# True surfaces
#-------------------

# Initialise layout
fpars <- lapply(dgmlist, \(x) eval(x$fpar$values))
nf <- sapply(fpars, length)
nr <- max(nf)
lmat <- mapply(\(n, cn) c(seq_len(n) + cn, rep(0, nr - n)), 
  nf, c(0, cumsum(nf)[-length(nf)])) 

# Initialise output
pdf("figures/truesurfs.pdf", height = 30, width = 10)
layout(lmat)

# Loop through the data-generating mechanisms
for(i in seq_along(dgmlist)){
  
  # Get DGM
  dgm <- eval(dgmlist[[i]])
  
  # Get the generating function and exposure
  fassoc <- dgm$fassoc
  explab <- str_to_title(dgm$getX)
  
  # Color palette
  pal <- brewer.pal(length(dgm$fpar$values), "RdYlGn")
  
  # Loop through feasibility paramaters
  for(ig in seq_along(dgm$fpar$values)){
    
    # Get feasibility parameter
    fpar <- dgm$fpar$values[ig]
    
    # Compute true surface
    seqlag <- 0:dgm$cbpars$lag
    seqvar <- seq(0, 10, by = .25)
    truesurf <- exp(outer(seqvar, seqlag, fassoc, fpar = fpar))
        
    # Plot
    persp(seqvar, seqlag, truesurf, ticktype = "detailed", 
      theta = 230, ltheta = 150, phi = 40, lphi = 30,
      xlab = explab, ylab = "Lag", zlab = "RR",
      shade = 0.75, r = sqrt(3), d = 5, cex.axis = 0.7, cex.lab = 0.8,
      border = grey(0.2), col = pal[ig], 
      zlim = range(truesurf) + c(-1, 1) * max(diff(range(truesurf)), .001) * .01,
      main = sprintf("%s %s = %1.2f", names(dgmlist)[i], dgm$fpar$lab, fpar))
  }
}

# Close pdf device
dev.off()

#-------------------
# DLM RRs
#-------------------

# Color palette
pal <- brewer.pal(length(parlist$gamma), "RdYlGn")

# Initialise layout and export
pdf("figures/trueoveralls.pdf", height = 5, width = 15)
layout(matrix(seq_along(dgmlist), nrow = 1))

# Loop through the data-generating mechanisms
for(i in seq_along(dgmlist)){
  
  # Get DGM
  dgm <- eval(dgmlist[[i]])
  
  # Get the generating function and exposure
  fassoc <- dgm$fassoc
  explab <- str_to_title(dgm$getX)
  
  # Extract Overall curves
  ovrrs <- lapply(dgm$fpar$values, function(fpar){
    truesurf <- outer(dgm$at, 0:maxlag, dgm$fassoc, fpar = fpar)
    exp(rowSums(truesurf))
  })
  ovrrs <- matrix(unlist(ovrrs), ncol = length(dgm$fpar$values))
  
  # Palette
  pal <- brewer.pal(length(dgm$fpar$values), "RdYlGn")
  
  # Plot
  matplot(dgm$at, ovrrs, type = "b", pch = 16, col = pal,
    xlab = explab, ylab = "RR")
  legend("bottomleft", legend = dgm$fpar$values, pch = 16, col = pal, 
    title = dgm$fpar$lab, horiz = T, bg = "white")
}

# Close pdf device
dev.off()