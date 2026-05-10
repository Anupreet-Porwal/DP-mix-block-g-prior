#' ============================================================================
#' Variable Selection Methods on Real Data (Ozone Dataset)
#' ============================================================================
#'
#' This script runs various Bayesian variable selection and shrinkage methods
#' on the ozone dataset for variable selection analysis.
#'
#' Methods compared:
#'   - DP-mix-block-g (proposed): DP-b-g-tau-1-alpha-jeffreys
#'   - Standard g-priors via BAS: hyper-g-n, hyper-g
#'   - Horseshoe prior
#'   - Adaptive LASSO
#'
#' Dataset:
#'   - ozone: Ozone levels with interactions (44 predictors after expansion)
#'     From Liang et al. (2008), Miller (2001)
#'
#' Usage (command line):
#'   Rscript section7-ozone/01-run-variable-selection.R <method> <prior_type> <results_dir>
#'
#' Arguments:
#'   method: Method name (e.g., "DP-b-g-tau-1-alpha-jeffreys")
#'   prior_type: Prior on g (e.g., "hyper-g-n")
#'   results_dir: Directory to save results
#'
#' Output:
#'   Saves .rda file with coefficient estimates and model object
#'
#' @author Anupreet Porwal
#' ============================================================================

rm(list = ls())

# ==============================================================================
# LOAD DEPENDENCIES
# ==============================================================================

# Source the main algorithm
source("R/DP-mix-block-g-prior.R")

library(mvtnorm)
library(BAS)
library(horseshoe)
library(ggplot2)
library(tidyverse)
library(bayesreg)
library(ncvreg)
library(glmnet)
library(gss)  # For ozone dataset

# ==============================================================================
# PARSE COMMAND LINE ARGUMENTS
# ==============================================================================

args <- commandArgs(TRUE)

method <- as.character(args[1])
method.type <- as.character(args[2])
res.folder <- as.character(args[3])

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

#' Create Design Matrix with Interactions and Quadratic Terms
#'
#' Standardizes predictors, centers response, and adds all two-way interactions
#' and quadratic terms for numeric variables.
#'
#' @param original.data Data frame with predictors and response (Y in last column)
#' @return Data frame with expanded design matrix
data_with_int_quad <- function(original.data) {
  # Standardize all predictors except factor variables
  for (i in 1:(ncol(original.data) - 1)) {
    if (!is.factor(original.data[, i])) {
      original.data[, i] <- (original.data[, i] - mean(original.data[, i])) /
        sd(original.data[, i])
    }
  }

  # Center the response (Y is assumed to be the last column)
  original.data[, ncol(original.data)] <- original.data[, ncol(original.data)] -
    mean(original.data[, ncol(original.data)])

  p <- ncol(original.data) - 1
  colnames(original.data)[ncol(original.data)] <- "Y"

  X.original <- original.data[, -ncol(original.data)]
  Y.original <- original.data[, ncol(original.data)]

  # Store original column names before adding interactions
  original_colnames <- colnames(X.original)

  # Get column types
  coltype <- sapply(X.original, class)

  # Create all two-way interactions (remove intercept)
  X.original <- model.matrix(Y ~ . * ., data = original.data)
  X.original <- X.original[, -1]

  # Rename interaction terms (replace ':' with '_')
  interaction_terms <- colnames(X.original)[!(colnames(X.original) %in% original_colnames)]
  for (i in seq_along(interaction_terms)) {
    interaction_terms[i] <- gsub(":", "_", interaction_terms[i])
  }
  colnames(X.original) <- c(original_colnames, interaction_terms)

  # Add quadratic terms for numeric variables
  for (j in 1:p) {
    if (coltype[j] == "numeric") {
      X.original <- cbind.data.frame(X.original, X.original[, j]^2)
      colnames(X.original)[ncol(X.original)] <- paste(original_colnames[j], "2", sep = ".")
    }
  }

  prelim.data <- cbind.data.frame(X.original, Y.original)
  colnames(prelim.data)[ncol(prelim.data)] <- "Y"

  return(prelim.data)
}

# ==============================================================================
# LOAD DATA
# ==============================================================================

cat("Loading ozone dataset...\n")

# Data version used in Liang et al. (2008), Miller (2001)
data("ozone", package = "gss")
ozone <- ozone[, -ncol(ozone)]
original.data <- cbind.data.frame(ozone[, -1], ozone[, 1])

colnames(original.data)[ncol(original.data)] <- "Ozone"
original.data$Ozone <- log(original.data$Ozone)

mydata <- data_with_int_quad(original.data)

Y <- as.vector(mydata[, ncol(mydata)])
X <- as.matrix(mydata[, -ncol(mydata)])

# ==============================================================================
# MCMC SETTINGS
# ==============================================================================

nmc <- 5000
burn <- 15000
thinning <- 5
niter <- nmc * thinning + burn

set.seed(1234)

sim.data <- as.data.frame(cbind(X, Y))
p <- ncol(X)
n <- nrow(X)

cat(sprintf("Method: %s, Prior: %s\n", method, method.type))
cat(sprintf("Data dimensions: n = %d, p = %d\n", n, p))

# ==============================================================================
# RUN METHODS
# ==============================================================================

# ------------------------------------------------------------------------------
# Block g-prior methods (including DP-mix-block-g)
# ------------------------------------------------------------------------------
if (method %in% c(
  "different-g-tau-1", "different-g-tau-random",
  "single-g", "DP-b-g-tau-1", "DP-b-g-tau-random",
  "DP-b-g-tau-1-alpha-jeffreys",
  "DP-b-g-tau-random-alpha-jeffreys",
  "DP-g-indprior-tau-1",
  "DP-g-indprior-tau-random"
)) {
  # Initialize model
  model <- NULL
  if (p >= n) {
    cvreg.mod <- cv.ncvreg(X, Y, family = "gaussian", penalty = "SCAD")
    model.init <- as.numeric((abs(coef(cvreg.mod)) > 0)[-1])
  } else {
    model.init <- NULL
  }

  prior.corr <- TRUE
  tau2.fixed <- TRUE
  model.prior <- "beta-binomial"
  DP.inference <- "Polya-urn"
  grp_id <- NULL
  a_a_BNP <- b_a_BNP <- 1
  a_BNP_prior <- "Gamma"

  # Method-specific configuration
  if (method %in% c("different-g-tau-1", "different-g-tau-random", "single-g")) {
    # Fixed grouping methods
    if (method %in% c("different-g-tau-1", "different-g-tau-random")) {
      grp_id <- 1:p  # Each variable has own g
    } else {
      grp_id <- rep(1, p)  # Single shared g
    }
    adaptive <- FALSE
    DP.inference <- NULL
    a_BNP <- 1
    tau2.fixed <- (method == "different-g-tau-1")

  } else if (method %in% c(
    "DP-b-g-tau-1", "DP-b-g-tau-random",
    "DP-b-g-tau-1-alpha-jeffreys",
    "DP-b-g-tau-random-alpha-jeffreys"
  )) {
    # DP mixture methods (proposed)
    grp_id <- NULL
    adaptive <- TRUE
    a_BNP <- 0  # Fully Bayesian on concentration

    tau2.fixed <- (method %in% c("DP-b-g-tau-1", "DP-b-g-tau-1-alpha-jeffreys"))

    if (method %in% c("DP-b-g-tau-1-alpha-jeffreys", "DP-b-g-tau-random-alpha-jeffreys")) {
      a_BNP_prior <- "Jeffreys"
    }

  } else if (method %in% c("DP-g-indprior-tau-1", "DP-g-indprior-tau-random")) {
    # DP with independent prior (no correlation)
    grp_id <- NULL
    adaptive <- TRUE
    a_BNP <- 0
    tau2.fixed <- (method == "DP-g-indprior-tau-1")
    prior.corr <- FALSE
  }

  # Fit model
  mod <- Blockg.lm(
    X, Y,
    hyper.prior = method.type,
    grp_idx = grp_id,
    adaptive = adaptive,
    nmc = nmc,
    burn = burn,
    thinning = thinning,
    DP.inference = DP.inference,
    model.prior = model.prior,
    a_BNP = a_BNP,
    a_BNP_prior = a_BNP_prior,
    prior.corr = prior.corr,
    a_a_BNP = a_a_BNP,
    b_a_BNP = b_a_BNP,
    model = model,
    model.init = model.init,
    tau2.fixed = tau2.fixed
  )

  # Extract results
  confint.mod <- cbind(
    t(apply(mod$BetaSamples, 2, quantile, probs = c(0.025, 0.975))),
    colMeans(mod$BetaSamples)
  )[-1, ]
  colnames(confint.mod) <- c("2.5%", "97.5%", "beta")

  confint.mod <- cbind(confint.mod, 1:p, colMeans(mod$GammaSamples))
  colnames(confint.mod) <- c("lower", "upper", "betahat", "ind", "pip")

# ------------------------------------------------------------------------------
# BAS methods (standard g-priors)
# ------------------------------------------------------------------------------
} else if (method == "BAS-g") {
  mod <- bas.lm(
    Y ~ .,
    data = sim.data,
    prior = method.type,
    method = "MCMC",
    MCMC.iterations = niter
  )

  coef.mod <- coef(mod)
  confint.mod <- confint(coef.mod)[-1, 1:3]

  confint.mod <- cbind(confint.mod, 1:p, mod$probne0[-1])
  colnames(confint.mod) <- c("lower", "upper", "betahat", "ind", "pip")

# ------------------------------------------------------------------------------
# Horseshoe prior
# ------------------------------------------------------------------------------
} else if (method == "Horseshoe") {
  bayreg_HS <- bayesreg::bayesreg(
    Y ~ .,
    data = sim.data,
    model = "normal",
    prior = "hs",
    n.samples = nmc,
    burnin = burn,
    thin = thinning
  )

  coef.mod <- bayreg_HS$mu.beta
  confint.mod <- cbind(
    apply(bayreg_HS$beta, 1, quantile, probs = 0.025),
    apply(bayreg_HS$beta, 1, quantile, probs = 0.975),
    coef.mod,
    1:p,
    as.numeric(!(apply(bayreg_HS$beta, 1, quantile, probs = 0.025) < 0 &
      0 < apply(bayreg_HS$beta, 1, quantile, probs = 0.975)))
  )
  colnames(confint.mod) <- c("lower", "upper", "betahat", "ind", "pip")

  mod <- bayreg_HS

# ------------------------------------------------------------------------------
# Adaptive LASSO
# ------------------------------------------------------------------------------
} else if (method == "adaptive-lasso") {
  # Ridge regression for initial weights
  ridge1_cv <- cv.glmnet(
    x = X, y = Y,
    type.measure = "mse",
    nfold = 10,
    alpha = 0
  )
  best_ridge_coef <- as.numeric(coef(ridge1_cv, s = ridge1_cv$lambda.min))[-1]

  # Adaptive LASSO
  alasso1_cv <- cv.glmnet(
    x = X, y = Y,
    type.measure = "mse",
    nfold = 10,
    alpha = 1,
    penalty.factor = 1 / abs(best_ridge_coef),
    keep = TRUE
  )
  best_alasso_coef1 <- as.numeric(coef(alasso1_cv, s = alasso1_cv$lambda.min))[-1]

  confint.mod <- cbind(
    NA, NA,
    best_alasso_coef1,
    1:p,
    abs(best_alasso_coef1) > 0
  )
  colnames(confint.mod) <- c("lower", "upper", "betahat", "ind", "pip")

  mod <- alasso1_cv
}

# ==============================================================================
# SAVE RESULTS
# ==============================================================================

res <- list(
  confint.res = confint.mod,
  mod.obj = mod
)

if (!dir.exists(res.folder)) {
  dir.create(res.folder, recursive = TRUE)
}

save(res, file = file.path(
  res.folder,
  paste0(method, "-", method.type, "-ozone.rda")
))

cat("Results saved.\n")
