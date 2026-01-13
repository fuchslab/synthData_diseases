# Data generation latent

#------------------------#
#      Approach IIc      #
# -----------------------#


# helper functions
# function for average proportion with given linear predictor
get_avg_prop <- function(intercept, linPred) {
  # Calculate probabilities for every observation
  probabilities <- plogis(intercept + linPred)
  # Return the mean of probabilities (the expected proportion)
  mean(probabilities)
}

optInt <- function(initial_intercept = NULL, linPred, tol = 1e-8, target, stop = 100) {
  
  # If no initial_intercept is provided, use the log-odds of the target
  if (is.null(initial_intercept)) {
    intercept <- log(target / (1 - target))
  } else {
    intercept <- initial_intercept
  }
  
  for (i in 1:stop) {
    simMean <- get_avg_prop(intercept, linPred)
    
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

# function for running logit models with shared latent factors
simu3_latent <- function(seed, data.x, n_p, targets, stand = TRUE, lambda){
  data.orig <- data.x
  
  # add latent variable
  set.seed(seed)
  U <- rnorm(n_p, mean = 0, sd = 1)
  data.x <- cbind(data.x, U)
  
  # add lambda for latent variable
  targets$beta$IMID <- c(targets$beta$IMID, lambda$IMID)
  targets$beta$FMS <- c(targets$beta$FMS, lambda$FMS)
  
  # standardise data
  if (stand == TRUE){
    numeric_cols <- c("Age", "CRP", "Sum_FIRST", "NRS_Pain", "Tender_Points", "U")
    data.x[numeric_cols] <- scale(data.x[numeric_cols])
  }

  effects <- do.call(cbind, targets$beta[1:2]) 
  design <- as.matrix(data.x)
  
  # linear predictors for each disease
  linPred_IMID <- design %*% effects[-1,1]
  linPred_FMS <- design %*% effects[-1,2]
  linPred <- cbind(linPred_IMID, linPred_FMS)
  colnames(linPred) <- c("IMID", "FMS")
  
  # optimize intercepts
  set.seed(seed)
  int_IMID <- optInt(targets$beta$IMID[1], linPred_IMID, 0.001, targets$tar.p$IMID, 100)
  int_FMS <- optInt(targets$beta$FMS[1], linPred_FMS, 0.001, targets$tar.p$FMS, 100)
  
  # update linPred
  set.seed(seed)
  linPred[,"IMID"] <- int_IMID$optIntercept + linPred[,"IMID"]
  linPred[,"FMS"] <- int_FMS$optIntercept + linPred[,"FMS"]
  # Convert linPred to probabilities
  probabilities <- plogis(linPred)
  
  # Generate new disease data based on these probabilities
  # draw for each observation from a binomial distribution with given prob
  disease_data <- matrix(0, nrow = n_p, ncol = 2)
  for (j in 1:2) {
    set.seed(seed)
    disease_data[, j] <- rbinom(n_p, 1, probabilities[, j])
  }
  colnames(disease_data) <- c("IMID", "FMS")
  
  final_data <- as.data.frame(cbind(disease_data, data.x[,-ncol(data.x)]))
  final_data$IMID <- as.factor(final_data$IMID)
  final_data$FMS <- as.factor(final_data$FMS)
  final_data$Sex <- as.factor(final_data$Sex)
  final_data$y <- as.factor(ifelse(final_data$IMID == 1 & final_data$FMS == 1, "IMID_FMS",
                                   ifelse(final_data$IMID == 1, "IMID_only",
                                          ifelse(final_data$FMS == 1, "FMS_only", "Healthy"))))
  
  results <- list(targets, final_data, data.orig, lambda)
  names(results) <- c("targets", "final_data", "data.orig", "lambda") 
  return(results)
}
