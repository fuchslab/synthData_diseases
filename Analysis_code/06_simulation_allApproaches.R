library(dplyr)
library(stringr)
library(truncnorm)
library(corrplot)
library(lsr)
library(GJRM)
library(nnet)
library(MASS)

# load generation functions
source("01_logit.R")
source("02_logit.dep.R")
source("03_latent.R")
source("04_multinom.R")
source("05_NORTA.R")

#---------------------------------
# load target parameters
load("my_targets.RData")


# create simB datasets
n_p <- 10000
simB <- 1000 # number of simulated datasets

# create simB datasets
simData1 <- simData2 <- simData3 <- simData4 <- simData5 <- list()


# Attention: if you set stand = TRUE, beta coefficients within target should also be derived from standardized data

for(b in 1:simB){
  # Approach Ib/Ive
  simData5[[b]] <- simu5_NORTA(seed = b, 
                               targets = my_targets, 
                               n_p = n_p)
  
  # covariates
  x.names <-  c("Age", "Sex", "CRP", "Sum_FIRST", "NRS_Pain", "Tender_Points")
  data <- simData5[[b]]$final_data[, x.names]
  data$Sex <- as.integer(data$Sex) -1
  
  #---
  # Approach IIa
  simData1[[b]] <- simu1_logit(seed = b, 
                               data.x = data, 
                               targets = my_targets,
                               n_p = n_p,
                               stand = TRUE)
  
  # Approach IIb
  simData2[[b]] <- simu2_logit.dep(seed = b, 
                                   data.x = data, 
                                   targets = my_targets,
                                   n_p = n_p,
                                   gamma_AB = 4.6,
                                   stand = TRUE)
  
  # Approach IIc  
  simData3[[b]] <- simu3_latent(seed = b,
                                data.x = data,
                                targets = my_targets,
                                n_p = n_p,
                                lambda = list("IMID" = 5.7, "FMS" = 5.7),
                                stand = TRUE)
  # Approach IId  
  simData4[[b]] <- simu4_multinom(seed = b,
                                  data.x = data,
                                  targets = my_targets,
                                  n_p = n_p,
                                  stand = TRUE)
  
}


save(
  simData1,
  simData2,
  simData3,
  simData4,
  simData5,
  file = "simData_all.RData"
)

