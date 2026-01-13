# requirements data simulation
library(dplyr)
library(truncnorm)
library(lsr)
library(nnet)

# load true dataset
load("data_reduced.RData")

data_reduced <- dplyr::select(data_reduced, c(IMID, FMS, IMID_only, FMS_only, IMID_FMS, healthy, combi, Age, Sex, CRP, Sum_FIRST, NRS_Pain, Tender_Points))
# variable 'combi' contains the multinomial disease outcome with levels "healthy", "IMID_only", "FMS_only" and "IMID_FMS"

# scale numeric variables
numeric_cols <- c("Age", "CRP", "Sum_FIRST", "NRS_Pain", "Tender_Points")
data_reduced.stand <- data_reduced
data_reduced.stand[numeric_cols] <- scale(data_reduced[numeric_cols])


#----------------------
# target prevalence
tar.p <- list()
tar.p$IMID <- mean(data_reduced.stand$IMID)
tar.p$FMS <- mean(data_reduced.stand$FMS)
tar.p$IMID_only <- mean(data_reduced.stand$IMID_only)
tar.p$FMS_only <- mean(data_reduced.stand$FMS_only)
tar.p$IMID_FMS <- mean(data_reduced.stand$IMID_FMS)
tar.p$healthy <- mean(data_reduced.stand$healthy)

# target cramer's V
tar.v <- cramersV(data_reduced.stand$IMID, data_reduced.stand$FMS)

#--------------------------------------
# target distributions
dists <- list()
# get distribution from real data
# IMID
dists$IMID <- function(x) qbinom(x, size = 1, prob = 0.52) 

# FMS
dists$FMS <- function(x) qbinom(x, size = 1, prob = 0.21) 

# Age
plot(density(data_reduced$Age))
summary(data_reduced$Age)
sd(data_reduced$Age)
dists$Age <-  function(x) round(qtruncnorm(x, a = 18, b = 89, mean = 55, sd = 15.6), digits = 0)

# Sex
prop.table(table(data_reduced$Sex))
dists$Sex <- function(x) qbinom(x, size = 1, prob = 0.31) 

# CRP
plot(density(na.omit(data_reduced$CRP)))
fit = fitdistrplus::fitdist(round(as.numeric(na.omit(data_reduced$CRP)), 2), "gamma")
fit
dists$CRP <- function(x) qgamma(x, shape = 0.5, rate = 0.05) 

# Sum_FIRST
prop.table(table(data_reduced$Sum_FIRST))
#probs <-  c(0.03, 0.10, 0.13, 0.17, 0.19, 0.18, 0.20)
dists$Sum_FIRST <- function(x) qmultinom(x, probs = c(0.03, 0.10, 0.13, 0.17, 0.19, 0.18, 0.20))

# NRS_Pain
plot(density(na.omit(data_reduced$NRS_Pain)))
summary(data_reduced$NRS_Pain)
table(na.omit(data_reduced$NRS_Pain))
dists$NRS_Pain <- function(x) qmultinom(x, probs = c(0.031, 0.002, 0.005, 0.002, 0.020, 0.002, 0.046, 0.009, 0.046, 0.005, 0.147, 0.016, 0.153, 0.024, 0.121, 0.021, 0.178, 0.019, 0.093, 0.004, 0.056))

# Tender_Points
plot(density(na.omit(data_reduced$Tender_Points)))
table(data_reduced$Tender_Points)
probs_tender <- prop.table(table(na.omit(data_reduced$Tender_Points)))
dists$Tender_Points <- function(x) qmultinom(x, c(0.268, 0.016, 0.156, 0.021, 0.093, 0.015, 0.077, 0.005, 0.051, 0.006, 0.053, 0.011, 0.036, 0.010, 0.029, 0.015, 0.058, 0.006, 0.074))

#------------------------------
# target correlation

# determine correlation matrix
# Correlation:
# - binary - binary: tetrachoric correlation
# - continuous - continuous: Pearson correlation 
# - binary - continuous: polyserial correlation

library(polycor)
library(psych)
library(corpcor)

data_reduced.stand$Sex <- as.integer(data_reduced.stand$Sex)-1
# Identify variable indices and names
binary_vars <- c("IMID", "FMS", "Sex")
cont_vars <- c("Age", "CRP", "Sum_FIRST", "NRS_Pain", "Tender_Points")
all_vars <- c("IMID", "FMS", "Age", "Sex", "CRP", "Sum_FIRST", "NRS_Pain", "Tender_Points")

Sigma_latent <- matrix(NA, nrow = length(all_vars), ncol = length(all_vars), dimnames = list(all_vars, all_vars))

### binary - binary
binary_data <- data_reduced.stand[, binary_vars]

# Calculate the tetrachoric correlation matrix
tetrachoric_results <- psych::tetrachoric(binary_data, correct = FALSE)
rho_tetrachoric <- tetrachoric_results$rho

# Fill the corresponding block in the latent matrix 
Sigma_latent[binary_vars, binary_vars] <- rho_tetrachoric

### continuous - continuous
cont_data <- data_reduced.stand[, cont_vars]

# Calculate the Pearson correlation matrix
rho_pearson <- cor(cont_data, method = "pearson", use = "pairwise.complete.obs")

# Fill the corresponding block
Sigma_latent[cont_vars, cont_vars] <- rho_pearson

### binary - continuous
# Initialize a matrix to store the polyserial results for the off-diagonal blocks
rho_polyserial <- matrix(NA, nrow = 3, ncol = 5, dimnames = list(binary_vars, cont_vars))

for (i in seq_along(binary_vars)) {
  for (j in seq_along(cont_vars)) {
    # Calculate polyserial correlation for each pair
    rho_polyserial[i, j] <- polycor::polyserial(data_reduced.stand[[cont_vars[j]]], data_reduced.stand[[binary_vars[i]]])
  }
}

# Fill the two off-diagonal blocks using the polyserial matrix and its transpose
# Block: Binary rows, Continuous columns
Sigma_latent[binary_vars, cont_vars] <- rho_polyserial

# Block: Continuous rows, Binary columns (must be symmetric)
Sigma_latent[cont_vars, binary_vars] <- t(rho_polyserial)

# Check if the matrix is positive definite (all eigenvalues > 0)
is.positive.definite(Sigma_latent)
# correction
Sigma_latent <- make.positive.definite(Sigma_latent, tol = 1e-4)
is.positive.definite(Sigma_latent)
diag(Sigma_latent) <- 1
is.positive.definite(Sigma_latent)
Sigma_latent <- make.positive.definite(Sigma_latent, tol = 1e-4)
is.positive.definite(Sigma_latent)

Sigma <- round(Sigma_latent, 2)

#----------------------------------------------------
# target regression coefficients
beta <- list()
# IMID
mod1 <- glm(IMID ~ Age + Sex + CRP + Sum_FIRST + NRS_Pain + Tender_Points, data = data_reduced.stand, family = "binomial")
beta$IMID <- mod1$coefficients

# FMS
mod2 <- glm(FMS ~ Age + Sex + CRP + Sum_FIRST + NRS_Pain + Tender_Points, data = data_reduced.stand, family = "binomial")
beta$FMS <- mod2$coefficients

# multinomial
data_reduced.stand$combi <- factor(data_reduced.stand$combi, levels = c("healthy", "IMID_only", "FMS_only", "IMID_FMS"))
data_reduced$combi <- factor(data_reduced$combi, levels = c("healthy", "IMID_only", "FMS_only", "IMID_FMS"))

mod_combi <- multinom(combi ~ Age + Sex + CRP + Sum_FIRST + NRS_Pain + Tender_Points, data = data_reduced.stand)
summary(mod_combi)
beta$IMID_only <- coefficients(mod_combi)["IMID_only",]
beta$FMS_only <- coefficients(mod_combi)["FMS_only",]
beta$IMID_FMS <- coefficients(mod_combi)["IMID_FMS",]


#----------------------------------------------------
# final requirements

my_targets <- list(
  dists = dists,
  tar.p = tar.p,
  tar.v = tar.v,
  Sigma = Sigma, 
  beta = beta
)

save(my_targets, file = "my_targets.RData")
