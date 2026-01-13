# Data generation multinom

#------------------------#
#      Approach IId      #
# -----------------------#

# helper functions to optimize intercepts 
# Calculate expected proportions for K categories
get_multinom_props <- function(intercepts, linPred_mat) {
  # intercepts: vector of length K-1
  # linPred_mat: matrix with K-1 columns
  
  # Add the reference category (0) and calculate scores
  scores <- cbind(0, sweep(linPred_mat, 2, intercepts, "+"))
  
  # Numerical stability: subtract max score
  max_scores <- apply(scores, 1, max)
  exp_scores <- exp(scores - max_scores)
  
  probs <- exp_scores / rowSums(exp_scores)
  colMeans(probs)
}

# Optimize intercepts starting from empirical values
optInt_multinom <- function(linPred_mat, target_vec, initial_intercepts = NULL, tol = 1e-8, stop = 100) {
  K <- length(target_vec)
  
  # Set initial guess: use empirical intercepts or log-ratio of targets
  if (!is.null(initial_intercepts)) {
    intercepts <- initial_intercepts
  } else {
    # Default starting point: log(target_j / target_ref)
    intercepts <- log(target_vec[-1] / target_vec[1])
  }
  
  for (i in 1:stop) {
    current_props <- get_multinom_props(intercepts, linPred_mat)
    
    # Check convergence across all categories
    if (max(abs(current_props - target_vec)) < tol) {
      message("Converged in ", i, " iterations.")
      break
    }
    
    # int_new = int_old + [log(Target_j/Target_ref) - log(Current_j/Current_ref)]
    target_ratio <- log(target_vec[-1] / target_vec[1])
    current_ratio <- log(current_props[-1] / current_props[1])
    
    intercepts <- intercepts + (target_ratio - current_ratio)
  }
  
  return(list(
    optIntercepts = intercepts,
    finalProportions = current_props,
    iterations = i
  ))
}


# function for running a multinomial model
simu4_multinom <- function(data.x, targets, n_p, seed, stand = TRUE){
  data.orig <- data.x
  if (stand == TRUE){
    # standardise data
    numeric_cols <- c("Age", "CRP", "Sum_FIRST", "NRS_Pain", "Tender_Points")
    data.x[numeric_cols] <- scale(data.x[numeric_cols])
  }
  effects <- do.call(cbind, targets$beta[3:5])
  design <- as.matrix(data.x) 
  
  # linear predictors for each disease
  linPred <- design %*% effects[-1,]
  int_opt <- optInt_multinom(linPred_mat = linPred, 
                         target_vec = unlist(targets$tar.p[c(6, 3:5)]), 
                         initial_intercepts = effects[1,], 
                         0.001, 100)
  
  # update linPred
  opt_ints <- int_opt$optIntercepts
  linPred_opt <- sweep(linPred, 2, opt_ints, "+")

  # calculate occcurance probability for class combination
  set.seed(seed)
  probs_diseases <- exp(linPred_opt) / (1 + rowSums(exp(linPred_opt)))
  # prob for class healthy is 1- all other probabilities
  Healthy <- 1 - rowSums(probs_diseases)
  
  # combine them (ensure Healthy is the FIRST column to match optimization)
  probs <- cbind(Healthy, probs_diseases)
  colnames(probs) <- c("Healthy", "IMID_only", "FMS_only", "IMID_FMS")

  # For each patient (row), sample one class based on their probabilities
  set.seed(seed)
  y <- apply(probs, 1, function(prob_row) {
    colnames(probs)[which(rmultinom(1, size = 1, prob = prob_row) == 1)]
  })
  y <- factor(y, levels = c("Healthy", "IMID_only", "FMS_only", "IMID_FMS"))
  
  # binary disease data
  dis_bin <- sapply(c("IMID", "FMS"), function(dis) {
    as.factor(as.integer(str_detect(y, dis)))
  })
  
  # Final data frame
  final_data <- cbind(as.data.frame(dis_bin), data.x, y)
  final_data$IMID <- as.factor(final_data$IMID)
  final_data$FMS <- as.factor(final_data$FMS)
  final_data$Sex <- as.factor(final_data$Sex)

  results <- list(targets, final_data, data.orig)
  names(results) <- c("targets", "final_data", "data.orig")
  return(results)
}
