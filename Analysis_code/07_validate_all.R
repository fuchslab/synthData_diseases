# validation function for all approaches
library(MASS)
library(dplyr)
library(stringr)
library(truncnorm)
library(corrplot)
library(lsr)
library(GJRM)
library(nnet)
library(MASS)
library(mpower)
library(polycor)
library(psych)
library(corpcor)

validate_simData <- function(sim.data){
  # checks
  sim.data$final_data[, "y"] <- factor(sim.data$final_data[, "y"], levels = c("Healthy", "IMID_only", "FMS_only", "IMID_FMS"))
  # --- prevalence
  props <- list()
  props$IMID <- prop.table(table(sim.data$final_data[, "IMID"]))[2]
  props$FMS <- prop.table(table(sim.data$final_data[, "FMS"]))[2]
  props$IMID_only <- prop.table(table(sim.data$final_data[, "y"]))["IMID_only"]
  props$FMS_only <- prop.table(table(sim.data$final_data[, "y"]))["FMS_only"]
  props$IMID_FMS <- prop.table(table(sim.data$final_data[, "y"]))["IMID_FMS"]
  props$Healthy <- prop.table(table(sim.data$final_data[, "y"]))["Healthy"]
  props <- unlist(props)
  names(props) <- c("IMID", "FMS", "IMID_only", "FMS_only", "IMID_FMS", "Healthy")
  
  # --- association
  association <- list()
  association$V <- cramersV(sim.data$final_data$IMID, sim.data$final_data$FMS)

  # --- correlations
  # association between variables for generated data
  binary_vars <- c("IMID", "FMS", "Sex")
  cont_vars <- c("Age", "CRP", "Sum_FIRST", "NRS_Pain", "Tender_Points")
  all_vars <- c("IMID", "FMS", "Age", "Sex", "CRP", "Sum_FIRST", "NRS_Pain", "Tender_Points")
  sim.data$final_data$IMID <- as.numeric(sim.data$final_data$IMID)-1
  sim.data$final_data$FMS <- as.numeric(sim.data$final_data$FMS)-1
  sim.data$final_data$Sex <- as.numeric(sim.data$final_data$Sex)-1
  Sigma_latent <- matrix(NA, nrow = length(all_vars), ncol = length(all_vars), dimnames = list(all_vars, all_vars))
  
  # Extract only the binary variables
  binary_data <- sim.data$final_data[, binary_vars]
  
  # Calculate the tetrachoric correlation matrix
  tetrachoric_results <- psych::tetrachoric(binary_data, correct = FALSE)
  rho_tetrachoric <- tetrachoric_results$rho
  
  # Fill the corresponding block in the latent matrix
  Sigma_latent[binary_vars, binary_vars] <- rho_tetrachoric
  
  # Extract only the continuous variables
  cont_data <- sim.data$final_data[, cont_vars]
  
  # Calculate the Pearson correlation matrix
  rho_pearson <- cor(cont_data, method = "pearson", use = "pairwise.complete.obs")
  
  # Fill the corresponding block
  Sigma_latent[cont_vars, cont_vars] <- rho_pearson
  
  # Initialize a matrix to store the polyserial results for the off-diagonal blocks
  rho_polyserial <- matrix(NA, nrow = length(binary_vars), ncol = length(cont_vars), dimnames = list(binary_vars, cont_vars))
  
  for (i in seq_along(binary_vars)) {
    for (j in seq_along(cont_vars)) {
      # Calculate polyserial correlation for each pair
      rho_polyserial[i, j] <- polycor::polyserial(sim.data$final_data[[cont_vars[j]]], sim.data$final_data[[binary_vars[i]]])
    }
  }
  
  # Fill the two off-diagonal blocks using the polyserial matrix and its transpose
  # Block: Binary rows, Continuous columns
  Sigma_latent[binary_vars, cont_vars] <- rho_polyserial
  
  # Block: Continuous rows, Binary columns (must be symmetric)
  Sigma_latent[cont_vars, binary_vars] <- t(rho_polyserial)
  
  Sigma_sim <- round(Sigma_latent, 2)
  
  # --- models
  models <- list()
  
  # covariate effects
  # 1) glm
  coefs <- list()
  mod_IMID <- glm(IMID ~ Age + Sex + CRP + Sum_FIRST + NRS_Pain + Tender_Points, data = sim.data$final_data, family = "binomial")
  coefs$IMID <- mod_IMID$coefficients
  mod_FMS <- glm(FMS ~ Age + Sex + CRP + Sum_FIRST + NRS_Pain + Tender_Points, data = sim.data$final_data, family = "binomial")
  coefs$FMS <- mod_FMS$coefficients
  models$logit <- coefs
  # 2) dependent logit
  coefs <- list()
  mod_IMID <- glm(IMID ~ Age + Sex + CRP + Sum_FIRST + NRS_Pain + Tender_Points + FMS, data = sim.data$final_data, family = "binomial") 
  coefs$IMID <- mod_IMID$coefficients[1:7] # here without gamma
  mod_FMS <- glm(FMS ~ Age + Sex + CRP + Sum_FIRST + NRS_Pain + Tender_Points, data = sim.data$final_data, family = "binomial")
  coefs$FMS <- mod_FMS$coefficients
  models$logit.dep <- coefs
  # 3) bivariate probit model    
  coefs <- list()
  mod  <- gjrm(list(IMID ~ Age + Sex + CRP + Sum_FIRST + NRS_Pain + Tender_Points, 
                    FMS ~ Age + Sex + CRP + Sum_FIRST + NRS_Pain + Tender_Points), 
               data = sim.data$final_data, 
               margins = c("probit", "probit"),
               model = "B")
  coefs$IMID <- mod$coefficients[1:7]
  coefs$FMS <- mod$coefficients[8:14]
  models$probit <- coefs
  # 4) multinomial
  coefs <- list()
  multi <- multinom(y ~ Age + Sex + CRP + Sum_FIRST + NRS_Pain + Tender_Points, data = sim.data$final_data, trace = FALSE)
  coefs$IMID <- coefficients(multi)["IMID_only",]
  coefs$FMS <- coefficients(multi)["FMS_only",]
  coefs$IMID_FMS <- coefficients(multi)["IMID_FMS",]
  models$multinom <- coefs
  
  
  results <- list(props, association, Sigma_sim, models)
  names(results) <- c("props", "association", "sim_cor", "models") 
  return(results)
}

results_simData <- function(sim.data.list, true_values, print = FALSE){
  results.loops <- vector("list", length(sim.data.list))
  
  for(i in seq_along(sim.data.list)){
    results.loops[[i]] <- validate_simData(sim.data.list[[i]])
  }
  
  ##------- checks
  ## prevalence
  all_prevs  <- sapply(results.loops, function(x) unlist(x$props))
  mean_prevs <- rowMeans(all_prevs)
  orig_prev_all <- unlist(true_values$tar.p)
  
  ## error in prevalences
  all_errors_prevs <- all_prevs - orig_prev_all
  MAE_prevs  <- rowMeans(abs(all_prevs - orig_prev_all))
  
  ## association (Cramer's V)
  all_ass <- unname(sapply(results.loops, function(x) unlist(x$association)))
  mean_cramersV <- mean(all_ass)
  all_errors_V <- all_ass - true_values$tar.v
  MAE_cramersV  <- mean(abs(all_ass - true_values$tar.v))
  
  ## model coefficients
  results_models <- list()
  # 1) glm
  # mean values 
  # IMID 
  all_est_IMID <- sapply(results.loops, function(x) unlist(x$models$logit))[1:7,]
  all_est_FMS <- sapply(results.loops, function(x) unlist(x$models$logit))[8:14,]
  mean_est_IMID <- rowMeans(all_est_IMID)
  mean_est_FMS <- rowMeans(all_est_FMS)
  # MAE
  error_est_IMID <- all_est_IMID - true_values$beta$IMID
  error_est_IMID_rel <- error_est_IMID/true_values$beta$IMID
  MAE_est_IMID <- rowMeans(abs(all_est_IMID - true_values$beta$IMID))
  error_est_FMS <- all_est_FMS - true_values$beta$FMS
  error_est_FMS_rel <- error_est_FMS/true_values$beta$FMS
  MAE_est_FMS <- rowMeans(abs(all_est_FMS - true_values$beta$FMS))
  # Bias
  Bias_est_IMID <- rowMeans(all_est_IMID - true_values$beta$IMID)
  Bias_est_FMS <- rowMeans(all_est_FMS - true_values$beta$FMS)
  Bias_est_IMID_rel <- rowMeans(error_est_IMID_rel)
  Bias_est_FMS_rel <- rowMeans(error_est_FMS_rel)
  
  
  results_models$logit <- list(
    all_est_IMID  = all_est_IMID,
    all_est_FMS   = all_est_FMS,
    error_est_IMID = error_est_IMID,
    error_est_FMS = error_est_FMS,
    MAE_est_IMID  = MAE_est_IMID,
    MAE_est_FMS   = MAE_est_FMS,
    Bias_est_IMID  = Bias_est_IMID,
    Bias_est_FMS   = Bias_est_FMS,
    error_est_IMID_rel = error_est_IMID_rel,
    error_est_FMS_rel = error_est_FMS_rel,
    Bias_est_IMID_rel = Bias_est_IMID_rel,
    Bias_est_FMS_rel =  Bias_est_FMS_rel
  )
  # 2) dependent glm
  # mean values 
  all_est_IMID <- sapply(results.loops, function(x) unlist(x$models$logit.dep))[1:7,]
  all_est_FMS <- sapply(results.loops, function(x) unlist(x$models$logit.dep))[8:14,]
  mean_est_IMID <- rowMeans(all_est_IMID)
  mean_est_FMS <- rowMeans(all_est_FMS)
  # MAE
  error_est_IMID <- all_est_IMID - true_values$beta$IMID
  error_est_IMID_rel <- error_est_IMID/true_values$beta$IMID
  MAE_est_IMID <- rowMeans(abs(all_est_IMID - true_values$beta$IMID))
  error_est_FMS <- all_est_FMS - true_values$beta$FMS
  error_est_FMS_rel <- error_est_FMS/true_values$beta$FMS
  MAE_est_FMS <- rowMeans(abs(all_est_FMS - true_values$beta$FMS))
  # Bias
  Bias_est_IMID <- rowMeans(all_est_IMID - true_values$beta$IMID)
  Bias_est_FMS <- rowMeans(all_est_FMS - true_values$beta$FMS)
  Bias_est_IMID_rel <- rowMeans(error_est_IMID_rel)
  Bias_est_FMS_rel <- rowMeans(error_est_FMS_rel)
  
  
  results_models$logit.dep <- list(
    all_est_IMID  = all_est_IMID,
    all_est_FMS   = all_est_FMS,
    error_est_IMID = error_est_IMID,
    error_est_FMS = error_est_FMS,
    MAE_est_IMID  = MAE_est_IMID,
    MAE_est_FMS   = MAE_est_FMS,
    Bias_est_IMID  = Bias_est_IMID,
    Bias_est_FMS   = Bias_est_FMS,
    error_est_IMID_rel = error_est_IMID_rel,
    error_est_FMS_rel = error_est_FMS_rel,
    Bias_est_IMID_rel = Bias_est_IMID_rel,
    Bias_est_FMS_rel =  Bias_est_FMS_rel
  )
  # 3) Probit
  # mean values 
  all_est_IMID <- sapply(results.loops, function(x) unlist(x$models$probit))[1:7,]
  all_est_FMS <- sapply(results.loops, function(x) unlist(x$models$probit))[8:14,]
  mean_est_IMID <- rowMeans(all_est_IMID)
  mean_est_FMS <- rowMeans(all_est_FMS)
  # MAE
  error_est_IMID <- all_est_IMID - true_values$beta$IMID
  error_est_IMID_rel <- error_est_IMID/true_values$beta$IMID
  MAE_est_IMID <- rowMeans(abs(all_est_IMID - true_values$beta$IMID))
  error_est_FMS <- all_est_FMS - true_values$beta$FMS
  error_est_FMS_rel <- error_est_FMS/true_values$beta$FMS
  MAE_est_FMS <- rowMeans(abs(all_est_FMS - true_values$beta$FMS))
  # Bias
  Bias_est_IMID <- rowMeans(all_est_IMID - true_values$beta$IMID)
  Bias_est_FMS <- rowMeans(all_est_FMS - true_values$beta$FMS)
  Bias_est_IMID_rel <- rowMeans(error_est_IMID_rel)
  Bias_est_FMS_rel <- rowMeans(error_est_FMS_rel)
  
  results_models$probit <- list(
    all_est_IMID  = all_est_IMID,
    all_est_FMS   = all_est_FMS,
    error_est_IMID = error_est_IMID,
    error_est_FMS = error_est_FMS,
    MAE_est_IMID  = MAE_est_IMID,
    MAE_est_FMS   = MAE_est_FMS,
    Bias_est_IMID  = Bias_est_IMID,
    Bias_est_FMS   = Bias_est_FMS,
    error_est_IMID_rel = error_est_IMID_rel,
    error_est_FMS_rel = error_est_FMS_rel,
    Bias_est_IMID_rel = Bias_est_IMID_rel,
    Bias_est_FMS_rel =  Bias_est_FMS_rel
  )
  # 4) Multinom
  # mean values 
  all_est_IMID_only <- sapply(results.loops, function(x) unlist(x$models$multinom))[1:7,]
  all_est_FMS_only <- sapply(results.loops, function(x) unlist(x$models$multinom))[8:14,]
  all_est_IMID_FMS <- sapply(results.loops, function(x) unlist(x$models$multinom))[15:21,]
  
  mean_est_IMID_only <- rowMeans(all_est_IMID_only)
  mean_est_FMS_only <- rowMeans(all_est_FMS_only)
  mean_est_IMID_FMS <- rowMeans(all_est_IMID_FMS)
  
  # MAE
  error_est_IMID_only <- all_est_IMID_only - true_values$beta$IMID_only
  error_est_IMID_only_rel <- error_est_IMID_only/true_values$beta$IMID_only
  MAE_est_IMID_only <- rowMeans(abs(all_est_IMID_only - true_values$beta$IMID_only))
  
  error_est_FMS_only <- all_est_FMS_only - true_values$beta$FMS_only
  error_est_FMS_only_rel <- error_est_FMS_only/true_values$beta$FMS_only
  MAE_est_FMS_only <- rowMeans(abs(all_est_FMS_only - true_values$beta$FMS_only))
  
  error_est_IMID_FMS <- all_est_IMID_FMS - true_values$beta$IMID_FMS
  error_est_IMID_FMS_rel <- error_est_IMID_FMS/true_values$beta$IMID_FMS
  MAE_est_IMID_FMS <- rowMeans(abs(all_est_IMID_FMS - true_values$beta$IMID_FMS))
  
  # Bias
  Bias_est_IMID_only <- rowMeans(all_est_IMID_only - true_values$beta$IMID_only)
  Bias_est_FMS_only <- rowMeans(all_est_FMS_only - true_values$beta$FMS_only)
  Bias_est_IMID_FMS <- rowMeans(all_est_IMID_FMS - true_values$beta$IMID_FMS)
  
  Bias_est_IMID_only_rel <- rowMeans(error_est_IMID_only_rel)
  Bias_est_FMS_only_rel <- rowMeans(error_est_FMS_only_rel)
  Bias_est_IMID_FMS_rel <- rowMeans(error_est_IMID_FMS_rel)
  
    
  results_models$multinom <- list(
    all_est_IMID_only  = all_est_IMID_only,
    all_est_FMS_only   = all_est_FMS_only,
    all_est_IMID_FMS  = all_est_IMID_FMS,
    error_est_IMID_only  = error_est_IMID_only,
    error_est_FMS_only   = error_est_FMS_only,
    error_est_IMID_FMS  = error_est_IMID_FMS,
    error_est_IMID_only_rel  = error_est_IMID_only_rel,
    error_est_FMS_only_rel   = error_est_FMS_only_rel,
    error_est_IMID_FMS_rel  = error_est_IMID_FMS_rel,
    MAE_est_IMID_only  = MAE_est_IMID_only,
    MAE_est_FMS_only   = MAE_est_FMS_only,
    MAE_est_IMID_FMS  = MAE_est_IMID_FMS,
    Bias_est_IMID_only  = Bias_est_IMID_only,
    Bias_est_FMS_only   = Bias_est_FMS_only,
    Bias_est_IMID_FMS  = Bias_est_IMID_FMS,
    Bias_est_IMID_only_rel  = Bias_est_IMID_only_rel,
    Bias_est_FMS_only_rel   = Bias_est_FMS_only_rel,
    Bias_est_IMID_FMS_rel  = Bias_est_IMID_FMS_rel
  )
  # 5) NORTA: correlation
  # mean values
  all_est_IMID <- sapply(results.loops, function(x) unlist(x$sim_cor[1, ]))
  all_est_FMS  <- sapply(results.loops, function(x) unlist(x$sim_cor[2, ]))
  mean_est_IMID <- rowMeans(all_est_IMID)
  mean_est_FMS <- rowMeans(all_est_FMS)
  
  ## "MAE" for correlations 
  error_est_IMID <- all_est_IMID - true_values$Sigma[, 1]
  error_est_IMID_rel <- error_est_IMID/true_values$Sigma[, 1]
  MAE_est_IMID <- rowMeans(abs(all_est_IMID - true_values$Sigma[, 1]))
  error_est_FMS  <- all_est_FMS  - true_values$Sigma[, 2]
  error_est_FMS_rel <- error_est_FMS/true_values$Sigma[, 2]
  MAE_est_FMS <- rowMeans(abs(all_est_FMS  - true_values$Sigma[, 2]))
  # Bias
  Bias_est_IMID <- rowMeans(all_est_IMID - true_values$Sigma[, 1])
  Bias_est_FMS <- rowMeans(all_est_FMS - true_values$Sigma[, 2])
  Bias_est_IMID_rel <- rowMeans(error_est_IMID_rel)
  Bias_est_FMS_rel <- rowMeans(error_est_FMS_rel)
    
  results_models$NORTA <- list(
    all_est_IMID  = all_est_IMID,
    all_est_FMS   = all_est_FMS,
    error_est_IMID  = error_est_IMID,
    error_est_FMS   = error_est_FMS,
    error_est_IMID_rel  = error_est_IMID_rel,
    error_est_FMS_rel   = error_est_FMS_rel,
    MAE_est_IMID  = MAE_est_IMID,
    MAE_est_FMS   = MAE_est_FMS,
    Bias_est_IMID  = Bias_est_IMID,
    Bias_est_FMS   = Bias_est_FMS,
    Bias_est_IMID_rel  = Bias_est_IMID_rel,
    Bias_est_FMS_rel  = Bias_est_FMS_rel
  )

  #---------------------
  ## build "print object" (all lines that would be printed)
  print_output <- capture.output({
    
    cat("prevalence simulated data:\n")
    print(round(mean_prevs, 2))
    
    cat("MAE prevalences:\n")
    print(MAE_prevs)
    
    cat("mean cramer's V:\n")
    print(mean_cramersV)
    
    cat("MAE cramer's V:\n")
    print(MAE_cramersV)
    
    cat("MAE model glm:\n")
    print(results_models$logit$MAE_est_IMID)
    print(results_models$logit$MAE_est_FMS)
    
  })
  
  ## optional printing to console
  if (print) {
    cat(paste(print_output, collapse = "\n"), "\n")
  }
  
  ## collect all information in a single object
  results <- list(
    results_loops = results.loops,
    prevalences = list(
      all_prevs  = all_prevs,
      mean_prevs = mean_prevs,
      all_errors = all_errors_prevs,
      MAE_prevs  = MAE_prevs
    ),
    association = list(
      all_ass       = all_ass,
      all_errors = all_errors_V,
      mean_cramersV = mean_cramersV,
      MAE_cramersV  = MAE_cramersV
    ),
    results_models = results_models,
    print_output = print_output,
    true_values = true_values
  )
  
  return(results)
}

#--------------------------------------------------------------------
load("simData_all.RData")
load("my_targets.RData")

# standardize covariates of final data in simData5 (only if was set "stand = TRUE" for simData1-simdata4)
simData5_orig <- simData5
for(i in 1:length(simData5)){
  data <- simData5[[i]]$final_data
  numeric_cols <- c("Age", "CRP", "Sum_FIRST", "NRS_Pain", "Tender_Points")
  data[numeric_cols] <- scale(data[numeric_cols])
  simData5[[i]]$final_data <- data
}


test1 <- results_simData(simData1, my_targets)
test2 <- results_simData(simData2, my_targets)
test3 <- results_simData(simData3, my_targets)
test4 <- results_simData(simData4, my_targets)
test5 <- results_simData(simData5, my_targets)

save(
  test1,
  test2,
  test3,
  test4,
  test5,
  file = "results_simData.RData"
)
