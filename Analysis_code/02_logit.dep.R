# Data generation dep.logit

#------------------------#
#      Approach IIb      #
# -----------------------#


# helper functions
# function for average proportion with given linear predictor
get_avg_prop2 <- function(intercept, linPred) {
  # Calculate probabilities for every observation
  probabilities <- plogis(intercept + linPred)
  # Return the mean of probabilities (the expected proportion)
  mean(probabilities)
}

optInt2 <- function(initial_intercept = NULL, linPred, tol = 1e-8, target, stop = 100) {
  
  # If no initial_intercept is provided, use the log-odds of the target
  if (is.null(initial_intercept)) {
    intercept <- log(target / (1 - target))
  } else {
    intercept <- initial_intercept
  }
  
  for (i in 1:stop) {
    simMean <- get_avg_prop2(intercept, linPred)
    
    # Check convergence
    if (abs(simMean - target) < tol) break
    
    # Safety: ensure simMean isn't exactly 0 or 1 to avoid Inf in log
    simMean <- max(min(simMean, 1 - 1e-10), 1e-10)
    
    # Update intercept using the log-odds difference
    # intercept_new = intercept_old + logit(target) - logit(actual)
    intercept <- intercept + log(target / (1 -target)) - log(simMean / (1 -simMean))
  }
  
  return(list(
    optIntercept = intercept,
    finalProportion = simMean,
    iterations = i
  ))
}

# function for running dependent logit models
simu2_logit.dep <- function(seed, data.x, n_p, targets, stand = TRUE, gamma_AB){
  data.orig <- data.x
  if (stand == TRUE){
    # standardise data
    numeric_cols <- c("Age", "CRP", "Sum_FIRST", "NRS_Pain", "Tender_Points")
    data.x[numeric_cols] <- scale(data.x[numeric_cols])
  }
  effects <- do.call(cbind, targets$beta[1:2]) 
  design <- as.matrix(data.x)
  # Logit FMS
  linPred_FMS <- design %*% effects[-1,2]
  int_FMS <- optInt2(targets$beta$FMS[1], linPred_FMS, 0.001, targets$tar.p$FMS, 100)
  
  # linear predictor for FMS
  linPred_FMS <- int_FMS$optIntercept + linPred_FMS
  set.seed(seed)
  FMS <- rbinom(n_p, size = 1, prob = plogis(linPred_FMS))
  
  # Logit IMID
  linPred_IMID <- design %*% effects[-1,1] + gamma_AB*FMS
  int_IMID <- optInt2(targets$beta$IMID[1], linPred_IMID, 0.001, targets$tar.p$IMID, 100)
  # linear predictor for IMID
  linPred_IMID <- int_IMID$optIntercept + linPred_IMID
  IMID <- rbinom(n_p, size = 1, prob = plogis(linPred_IMID))
  
  final_data <- as.data.frame(cbind(IMID, FMS, data.x))
  final_data$IMID <- as.factor(final_data$IMID)
  final_data$FMS <- as.factor(final_data$FMS)
  final_data$Sex <- as.factor(final_data$Sex)
  final_data$y <- as.factor(ifelse(final_data$IMID == 1 & final_data$FMS == 1, "IMID_FMS",
                                   ifelse(final_data$IMID == 1, "IMID_only",
                                          ifelse(final_data$FMS == 1, "FMS_only", "Healthy"))))
  
  results <- list(targets, final_data, data.orig, gamma_AB)
  names(results) <- c("targets", "final_data", "data.orig", "gamma_AB") 
  return(results)
}

