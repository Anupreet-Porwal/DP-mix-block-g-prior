#' ============================================================================
#' Generate Simulation Datasets (Denti et al. Setup)
#' ============================================================================
#'
#' This script generates the simulated datasets for the main simulation study
#' (Section 6.2 of the paper), following the setup of Denti et al.
#'
#' Setup:
#'   - Three scenarios: p = 250, 500, 750 with n = 500
#'   - 200 true non-zero coefficients: 100 from N(0,10) + 100 from N(0,1)
#'   - Three correlation levels: rho = 0, 0.5, 0.9 (rho = 0, 0.9 in main; 0.5 in supplementary)
#'   - 100 replicate datasets per scenario
#'
#' Output:
#'   Saves .rda files with simulated data to data/ directory
#'
#' @author Anupreet Porwal
#' ============================================================================

rm(list = ls())

library(mvtnorm)
library(tidyverse)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Error standard deviation
sigma <- 1

# Correlation values to test (rho = 0, 0.9 in main paper; 0.5 in supplementary)
rho.opt <- c(0, 0.5, 0.9)

# Number of replicate datasets
ndatasets <- 100

# Scenario configurations: c(nsim, burnin, thinning, n, p, n_per_signal_class)
# n_per_signal_class = 100 coefficients from N(0,10) AND 100 from N(0,1)
# Total non-zero = 200 per scenario
s1 <- c(5000, 5000, 5, 500, 250, 100)
s2 <- c(5000, 5000, 5, 500, 500, 100)
s3 <- c(5000, 5000, 5, 500, 750, 100)
Scenario <- list(s1, s2, s3)

# Seed list for reproducibility
seedlist <- round(seq(0, 8100, length.out = ndatasets))

# Output directory
output_dir <- "data/denti-simulation"
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# ==============================================================================
# DATA GENERATION FUNCTION
# ==============================================================================

#' Generate Regression Data with Correlated Predictors
#'
#' Creates a linear regression dataset with:
#'   - Correlated predictors following compound symmetry structure
#'   - 100 strong signal coefficients ~ N(0, 10)
#'   - 100 weak signal coefficients ~ N(0, 1)
#'   - Remaining coefficients are zero
#'   - Both training and test sets
#'
#' @param n Sample size (same for train and test)
#' @param p Number of predictors
#' @param nb1 Number of coefficients per signal class (100 from N(0,10) + 100 from N(0,1))
#' @param seedlist Vector of seeds for replication
#' @param ind Index into seedlist
#' @param rho Correlation between any pair of predictors
#' @param sigma Error standard deviation
#' @return List containing X, y, Xte, Yte, true coefficients, and parameters
Data.generator.regression <- function(n, p, nb1, seedlist, ind, rho, sigma) {
  set.seed(seedlist[ind])

  # Compound symmetry covariance: Cov(X_i, X_j) = rho for i != j
  J <- matrix(1, nr = p, nc = p)
  I <- diag(p)
  Sigma <- rho * J + (1 - rho) * I

  # Generate and scale design matrices
  X <- rmvnorm(n, sigma = Sigma)
  Xte <- rmvnorm(n, sigma = Sigma)
  X <- scale(X)
  Xte <- scale(Xte)

  # True coefficients:
  #   - First nb1 (100): strong signals ~ N(0, 10)
  #   - Next nb1 (100): weak signals ~ N(0, 1)
  #   - Remaining (p - 200): zero
  betat <- c(
    rnorm(nb1, 0, 10),
    rnorm(nb1, 0, 1),
    rep(0, p - 2 * nb1)
  )

  # Generate responses
  eps <- rnorm(n, 0, 1)
  epste <- rnorm(n, 0, 1)

  # Signal-to-noise ratio
  snr <- t(betat) %*% Sigma %*% betat / (sigma^2 * var(eps))

  # Add intercept of 5 for numerical stability
  Y <- as.vector(X %*% betat + sigma * eps + 5)
  Yte <- as.vector(Xte %*% betat + sigma * epste + 5)

  return(list(
    X = X,
    Xte = Xte,
    betat = betat,
    Y = Y,
    Yte = Yte,
    sigma = sigma,
    snr = snr,
    rho = rho
  ))
}

# ==============================================================================
# GENERATE DATASETS
# ==============================================================================

cat("Generating simulation datasets...\n")
cat(sprintf(
  "Configuration: %d scenarios x %d rho values x %d replicates\n",
  length(Scenario), length(rho.opt), ndatasets
))

for (ind in 1:ndatasets) {
  if (ind %% 10 == 0) cat(sprintf("  Dataset %d/%d\n", ind, ndatasets))

  for (j in seq_along(rho.opt)) {
    # Generate data for all three scenarios (p = 250, 500, 750)
    Y1 <- Data.generator.regression(
      n = Scenario[[1]][4],
      p = Scenario[[1]][5],
      nb1 = Scenario[[1]][6],
      seedlist = seedlist,
      ind = ind,
      rho = rho.opt[j],
      sigma = sigma
    )

    Y2 <- Data.generator.regression(
      n = Scenario[[2]][4],
      p = Scenario[[2]][5],
      nb1 = Scenario[[2]][6],
      seedlist = seedlist,
      ind = ind,
      rho = rho.opt[j],
      sigma = sigma
    )

    Y3 <- Data.generator.regression(
      n = Scenario[[3]][4],
      p = Scenario[[3]][5],
      nb1 = Scenario[[3]][6],
      seedlist = seedlist,
      ind = ind,
      rho = rho.opt[j],
      sigma = sigma
    )

    data_Y <- list(Y1, Y2, Y3)

    # File naming: Rho-{rho*10+1} so rho=0 -> Rho-1, rho=0.5 -> Rho-6, rho=0.9 -> Rho-10
    save(
      data_Y,
      file = file.path(output_dir, paste0("Rho-", rho.opt[j] * 10 + 1, "-Dataset-", ind, ".rda"))
    )
  }
}

cat("Dataset generation complete.\n")
cat(sprintf("Files saved to: %s\n", output_dir))
cat(sprintf(
  "Total files: %d\n",
  ndatasets * length(rho.opt)
))
