#' ============================================================================
#' Conditional Lindley Paradox Simulation Study
#' ============================================================================
#'
#' This script runs the conditional Lindley paradox experiments described in
#' Section 6.1 of Porwal and Rodriguez (2024).
#'
#' The experiment demonstrates that standard g-priors exhibit pathological
#' behavior when coefficient magnitudes differ: as beta_1 increases, the
#' posterior probability of including beta_2 (with fixed true value) decreases.
#' The DP-mix-block-g prior avoids this by allowing different g values.
#'
#' Usage (command line):
#'   Rscript section6.1-lindley-paradox/02-run-dpbg-simulation.R <dataset_index> <method> <prior_type> <rho>
#'
#' Arguments:
#'   dataset_index: Integer 1-100 for replicate number
#'   method: One of "DP-b-g-tau-1-alpha-jeffreys", "different-g-tau-1", etc.
#'   prior_type: Prior on g, e.g., "hyper-g-n"
#'   rho: Correlation between predictors (0 or 0.5)
#'
#' Output:
#'   Saves .rda file with BF calculations to results folder
#'
#' @author Anupreet Porwal
#' ============================================================================

# ==============================================================================
# SETUP
# ==============================================================================

rm(list = ls())

library(mvtnorm)
library(BAS)
library(horseshoe)
library(ggplot2)

# Source the main algorithm
source("R/DP-mix-block-g-prior.R")

# ==============================================================================
# PARSE COMMAND LINE ARGUMENTS
# ==============================================================================

args <- commandArgs(TRUE)

ind <- as.numeric(args[1])
method <- as.character(args[2])
method.type <- as.character(args[3])
rho <- as.numeric(args[4])

# ==============================================================================
# SIMULATION PARAMETERS
# ==============================================================================

n <- 100              # Sample size
p <- 2                # Number of predictors
sigma2 <- 0.5         # Error variance

# Grid of beta_1 values (beta_2 is always 1)
b1 <- c(seq(1, 13, 2), seq(15, 250, 5))

# Seed list for reproducibility
seedlist <- round(seq(1, 5900, length.out = 100))

# MCMC settings
nmc <- 20000
burn <- 2000
thinning <- 5

# ==============================================================================
# DATA GENERATION FUNCTION
# ==============================================================================

#' Generate Data for Conditional Lindley Paradox Experiment
#'
#' Creates a sequence of datasets where beta_1 varies while beta_2 = 1 is fixed.
#' This setup reveals the conditional Lindley paradox in g-priors.
#'
#' @param n Sample size
#' @param p Number of predictors (should be 2)
#' @param rho Correlation between X_1 and X_2
#' @param b0 Intercept (default 0.5)
#' @param b1 Vector of beta_1 values to test
#' @param seed Random seed
#' @return List of datasets, one for each beta_1 value
generate.condLP.data <- function(n, p, rho, b0 = 0.5, b1, seed = 9) {
  set.seed(seed)

  # Correlation matrix for predictors
  J <- matrix(1, nr = p, nc = p)
  I <- diag(p)
  Sigma <- rho * J + (1 - rho) * I

  # Generate and normalize design matrix
  X <- rmvnorm(n, sigma = Sigma)
  X <- apply(X, 2, function(x) x - mean(x))
  X <- apply(X, 2, function(x) x / sqrt(sum(x^2)))

  # Common error term across all beta_1 values
  eps <- rnorm(n, mean = 0, sd = sqrt(sigma2))

  dat.list <- list()
  for (i in seq_along(b1)) {
    beta0 <- c(b1[i], 1)  # beta_2 is always 1
    y <- as.vector(b0 + X %*% beta0 + eps)

    dat.list[[i]] <- list(
      X = X,
      y = y,
      beta0 = beta0
    )
  }

  return(dat.list)
}

# ==============================================================================
# HELPER FUNCTION: LOG MARGINAL FROM BAS
# ==============================================================================

#' Extract Log Marginal Likelihood for Specific Model from BAS Object
#'
#' @param bas.fit Fitted BAS object
#' @param model Binary vector indicating included variables
#' @return Log marginal likelihood for the specified model
bas.logmarg <- function(bas.fit, model) {
  m <- bas.fit$n.models
  p <- bas.fit$n.vars - 1
  models <- bas.fit$which
  model.list.bas <- matrix(0, nrow = m, ncol = p)

  for (i in 1:m) {
    if (length(models[[i]][-1]) == 0) {
      next
    } else {
      model.list.bas[i, models[[i]][-1]] <- 1
    }
  }

  mod.ind <- which(apply(model.list.bas, 1, function(x) all(x == model)))
  return(bas.fit$logmarg[mod.ind])
}

# ==============================================================================
# RUN SIMULATION
# ==============================================================================

# Generate data for this replicate
D <- generate.condLP.data(
  n = n, p = p, rho = rho, b1 = b1,
  seed = seedlist[ind]
)

dat.results <- data.frame()
mod.list <- list()

for (i in seq_along(b1)) {
  cat(sprintf("Processing beta_1 = %d (scenario %d/%d)\n", b1[i], i, length(b1)))

  X <- D[[i]]$X
  y <- D[[i]]$y
  beta0 <- D[[i]]$beta0
  sim.data <- as.data.frame(cbind(X, y))

  # --------------------------------------------------------------------------
  # Method-specific configuration
  # --------------------------------------------------------------------------

  if (method == "g-prior") {
    # Standard g-prior via BAS
    mod <- bas.lm(
      y ~ .,
      data = sim.data,
      prior = method.type,
      alpha = 3,
      method = "BAS"
    )

    BF_M21 <- bas.logmarg(mod, c(1, 1)) - bas.logmarg(mod, c(1, 0))
    b1hat <- coef(mod)$postmean[2]
    b2hat <- coef(mod)$postmean[3]

    BF.mod <- cbind(BF_M21, b1[i], b1hat, b2hat)
    colnames(BF.mod) <- c("logBF21", "beta1", "beta1hat", "beta2hat")

  } else if (method %in% c(
    "different-g-tau-1", "DP-b-g-tau-1-alpha-jeffreys",
    "DP-b-g-tau-1", "single-g"
  )) {

    # Configure method-specific parameters
    model <- NULL
    model.init <- NULL
    prior.corr <- TRUE
    tau2.fixed <- TRUE
    sigma2.fixed <- FALSE
    model.prior <- "beta-binomial"
    DP.inference <- "Polya-urn"
    grp_id <- NULL
    a_BNP_prior <- "Gamma"
    a_a_BNP <- b_a_BNP <- 1

    if (method == "different-g-tau-1") {
      # Independent g per variable (no clustering)
      grp_id <- 1:p
      adaptive <- FALSE
      DP.inference <- NULL
      a_BNP <- 1
    } else if (method == "single-g") {
      # Single shared g (standard g-prior structure)
      grp_id <- rep(1, p)
      adaptive <- FALSE
      DP.inference <- NULL
      a_BNP <- 1
    } else if (method == "DP-b-g-tau-1-alpha-jeffreys") {
      # DP mixture with Jeffreys prior on concentration
      adaptive <- TRUE
      a_BNP <- 0
      a_BNP_prior <- "Jeffreys"
    } else if (method == "DP-b-g-tau-1") {
      # DP mixture with Gamma prior on concentration
      adaptive <- TRUE
      a_BNP <- 0
    }

    # Fit model
    mod <- Blockg.lm(
      X, y,
      hyper.prior = method.type,
      grp_idx = grp_id,
      adaptive = adaptive,
      nmc = nmc,
      burn = burn,
      thinning = thinning,
      DP.inference = DP.inference,
      model.prior = model.prior,
      a_BNP_prior = a_BNP_prior,
      a_a_BNP = a_a_BNP,
      b_a_BNP = b_a_BNP,
      a_BNP = a_BNP,
      prior.corr = prior.corr,
      model = model,
      model.init = model.init,
      sigma2.fixed = sigma2.fixed,
      sigma2 = sigma2,
      tau2.fixed = tau2.fixed,
      m = 40
    )

    # Compute Bayes factor for M2 vs M1 (full vs only beta_1)
    BF_M21 <- colMeans(mod$logBF21)
    prob_gi_same <- mean(mod$gequal)
    b1hat <- colMeans(mod$BetaSamples)[2]
    b2hat <- colMeans(mod$BetaSamples)[3]

    BF.mod <- cbind(BF_M21, prob_gi_same, b1[i], b1hat, b2hat)
    colnames(BF.mod) <- c("logBF21", "prob_gi_equal", "beta1", "beta1hat", "beta2hat")
  }

  dat.results <- rbind(dat.results, BF.mod)
  mod.list[[i]] <- mod
}

dat.results$beta1 <- factor(dat.results$beta1)

# ==============================================================================
# SAVE RESULTS
# ==============================================================================

res <- list(
  BF_beta1 = dat.results,
  models = mod.list
)

# Create results directory if needed
results_dir <- "results/lindley-paradox"
if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}

save(res, file = file.path(
  results_dir,
  paste(method, method.type, rho, ind, "paradox.rda", sep = "-")
))

cat("Simulation complete. Results saved.\n")
