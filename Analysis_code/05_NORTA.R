# Data generation NORTA

#------------------------#
#   Approach Ia/IVe      #
# -----------------------#

library(MASS)
library(dplyr)
library(truncnorm)
library(mpower)

#--------------------------------------------------
# one-step approach: generated x and y jointly using NORTA
simu5_NORTA <- function(n_p, seed, targets){
  set.seed(seed)
  # Generate the correlated data from a multivariate normal distribution
  base_normals <- mvrnorm(n = n_p, mu = rep(0, ncol(targets$Sigma)), Sigma = targets$Sigma)
  colnames(base_normals) <- colnames(targets$Sigma)
  # Transform the normal variables to a uniform scale (0 to 1)
  base_uniforms <- pnorm(base_normals)
  
  # define distribution, depending on mean values and use the according quantile function
  set.seed(seed)
  X <- matrix(NA, nrow = n_p, ncol = ncol(targets$Sigma))
  for(i in 1:ncol(targets$Sigma)){
    X[,i] <- targets$dists[[i]](base_uniforms[,i])
  }
  colnames(X) <- colnames(targets$Sigma)
  # Final data frame
  final_data <- as.data.frame(X)
  final_data$IMID <- as.factor(final_data$IMID)
  final_data$FMS <- as.factor(final_data$FMS)
  final_data$Sex <- as.factor(final_data$Sex)
  final_data$y <- NA
  final_data$y <- as.factor(ifelse(final_data$IMID == 1 & final_data$FMS == 1, "IMID_FMS",
                                   ifelse(final_data$IMID == 1, "IMID_only",
                                          ifelse(final_data$FMS == 1, "FMS_only", "Healthy"))))
  
  results <- list(targets, final_data)
  names(results) <- c("targets", "final_data") 
  return(results)
}
