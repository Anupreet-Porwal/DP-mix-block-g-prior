#' ============================================================================
#' Prediction Methods on Real Data (Ozone Dataset with Cross-Validation)
#' ============================================================================
#'
#' This script runs various Bayesian variable selection and shrinkage methods
#' on the ozone dataset for prediction analysis with train/test splits.
#'
#' Methods compared:
#'   - DP-mix-block-g (proposed): DP-b-g-tau-1-alpha-jeffreys
#'   - Standard g-priors via BAS: hyper-g-n, hyper-g
#'   - Horseshoe prior
#'   - Horseshoe mixture (HSM)
#'   - Adaptive LASSO
#'
#' Dataset:
#'   - ozone: Ozone levels with interactions (44 predictors after expansion)
#'     From Liang et al. (2008), Miller (2001)
#'
#' Usage (command line):
#'   Rscript section7-ozone/02-run-prediction-cv.R <method> <prior_type> <cv_num> <results_dir> <split>
#'
#' Arguments:
#'   method: Method name (e.g., "DP-b-g-tau-1-alpha-jeffreys")
#'   prior_type: Prior on g (e.g., "hyper-g-n")
#'   cv_num: Cross-validation fold number (used as random seed)
#'   results_dir: Directory to save results
#'   split: Train/test split ratio (e.g., 0.8 for 80% train)
#'
#' Output:
#'   Saves .rda file with coefficient estimates, predictions, and model object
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

# HSM (Horseshoe Mixture) - Denti et al. (2023), optional
# Download from: https://github.com/Fradenti/HorseshoeMix
# Rcpp::sourceCpp("external/HorseshoeMix/cpp/HSM.cpp")
# source("external/HorseshoeMix/R/HSM_Aux.R")
# source("external/HorseshoeMix/R/HSM_Gibbs.R")
# source("external/HorseshoeMix/R/HSM_oracle_Gibbs.R")

# ==============================================================================
# PARSE COMMAND LINE ARGUMENTS
# ==============================================================================

args <- commandArgs(TRUE)

method <- as.character(args[1])
method.type <- as.character(args[2])
cv.num <- as.numeric(args[3])
res.folder <- as.character(args[4])
split <- as.numeric(args[5])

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
  colnames(prelim.data)[ncol(prelim.data)] <- "y"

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

# ==============================================================================
# TRAIN/TEST SPLIT
# ==============================================================================

set.seed(cv.num)

N <- nrow(mydata)
N.train <- round(N * split)
N.test <- N - N.train

is.train <- sample(1:N, N.train)

cat(sprintf("Train/test split: %d / %d observations\n", N.train, N.test))

data.train <- mydata[is.train, ]
data.test <- mydata[-is.train, ]

# Standardize train and test data
data.train <- data.train %>% mutate_at(colnames(data.train), ~ (scale(.) %>% as.vector))
data.test <- data.test %>% mutate_at(colnames(data.test), ~ (scale(.) %>% as.vector))

X <- as.matrix(data.train[, -ncol(data.train)])
Y <- data.train$y
Xte <- as.matrix(data.test[, -ncol(data.test)])
Yte <- data.test$y

# ==============================================================================
# MCMC SETTINGS
# ==============================================================================

nmc <- 5000
burn <- 15000
thinning <- 5
niter <- nmc * thinning + burn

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
  "different-g-tau-random-slice",
  "single-g", "DP-b-g-tau-1", "DP-b-g-tau-random",
  "Som",
  "DP-b-g-tau-random-slice",
  "DP-b-g-tau-1-a-given", "DP-b-g-tau-random-a-given",
  "DP-b-g-tau-random-a-given-large-K",
  "DP-b-g-tau-1-SB", "DP-b-g-tau-random-SB",
  "DP-b-g-tau-random-a-given-SB",
  "DP-b-g-tau-1-PU", "DP-b-g-tau-random-PU",
  "DP-b-g-tau-1-PU-a-gam", "DP-b-g-tau-random-PU-slice-a-gam",
  "DP-b-g-tau-random-PU-slice",
  "DP-b-g-tau-random-a-given-PU",
  "fullM-DP-g-tau-1", "fullM-DP-g-tau-random",
  "DP-g-indprior-tau-random",
  "DP-b-g-tau-1-alpha-jeffreys",
  "DP-b-g-tau-random-alpha-jeffreys",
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
  K <- 40
  tau.sampler <- "slice"
  model.prior <- "beta-binomial"
  DP.inference <- "Polya-urn"
  grp_id <- NULL
  a_a_BNP <- 1
  b_a_BNP <- 1
  hyper.param <- NULL
  a_BNP_prior <- "Gamma"

  # Method-specific configuration
  if (method == "Som") {
    grp_id <- c(rep(1, 3), rep(2, 7), rep(3, 9), rep(4, 6), rep(5, 10))
    adaptive <- FALSE
    DP.inference <- NULL
    a_BNP <- 1

  } else if (method %in% c(
    "different-g-tau-1", "different-g-tau-random",
    "different-g-tau-random-slice", "single-g"
  )) {
    if (method %in% c("different-g-tau-1", "different-g-tau-random", "different-g-tau-random-slice")) {
      grp_id <- 1:p
    } else {
      grp_id <- rep(1, p)
    }
    adaptive <- FALSE
    DP.inference <- NULL
    a_BNP <- 1
    tau2.fixed <- (method %in% c("different-g-tau-1", "single-g"))

  } else if (method %in% c(
    "DP-b-g-tau-1", "DP-b-g-tau-random",
    "DP-b-g-tau-random-slice",
    "DP-b-g-tau-1-a-given", "DP-b-g-tau-random-a-given",
    "DP-b-g-tau-1-SB", "DP-b-g-tau-random-SB",
    "DP-b-g-tau-random-a-given-SB",
    "DP-b-g-tau-random-PU-slice",
    "DP-b-g-tau-1-PU", "DP-b-g-tau-random-PU",
    "DP-b-g-tau-1-PU-a-gam", "DP-b-g-tau-random-PU-slice-a-gam",
    "DP-b-g-tau-random-a-given-PU",
    "DP-b-g-tau-1-alpha-jeffreys",
    "DP-b-g-tau-random-alpha-jeffreys",
    "DP-b-g-tau-random-a-given-large-K"
  )) {
    grp_id <- NULL
    adaptive <- TRUE

    if (method %in% c(
      "DP-b-g-tau-1", "DP-b-g-tau-random",
      "DP-b-g-tau-1-SB", "DP-b-g-tau-random-SB",
      "DP-b-g-tau-1-PU", "DP-b-g-tau-random-PU",
      "DP-b-g-tau-random-PU-slice",
      "DP-b-g-tau-1-PU-a-gam",
      "DP-b-g-tau-1-alpha-jeffreys",
      "DP-b-g-tau-random-alpha-jeffreys",
      "DP-b-g-tau-random-PU-slice-a-gam",
      "DP-b-g-tau-random-slice"
    )) {
      a_BNP <- 0
    } else {
      a_BNP <- 100
    }

    tau2.fixed <- (method %in% c(
      "DP-b-g-tau-1", "DP-b-g-tau-1-a-given",
      "DP-b-g-tau-1-alpha-jeffreys",
      "DP-b-g-tau-1-PU-a-gam",
      "DP-b-g-tau-1-SB", "DP-b-g-tau-1-PU"
    ))

    if (method %in% c("DP-b-g-tau-1-SB", "DP-b-g-tau-random-SB", "DP-b-g-tau-random-a-given-SB")) {
      DP.inference <- "SB"
    } else {
      DP.inference <- "Polya-urn"
    }

    if (method == "DP-b-g-tau-random-a-given-large-K") {
      K <- 200
    }

    if (method %in% c("DP-b-g-tau-1-PU-a-gam", "DP-b-g-tau-random-PU-slice-a-gam")) {
      a_a_BNP <- 4
      b_a_BNP <- 1
    }

    if (method %in% c("DP-b-g-tau-1-alpha-jeffreys", "DP-b-g-tau-random-alpha-jeffreys")) {
      a_BNP_prior <- "Jeffreys"
    }

  } else if (method %in% c("DP-g-indprior-tau-1", "DP-g-indprior-tau-random")) {
    grp_id <- NULL
    adaptive <- TRUE
    a_BNP <- 0
    DP.inference <- "Polya-urn"
    tau2.fixed <- (method == "DP-g-indprior-tau-1")
    prior.corr <- FALSE

  } else if (method %in% c("fullM-DP-g-tau-1", "fullM-DP-g-tau-random")) {
    model <- model.init <- rep(1, p)
    adaptive <- TRUE
    a_BNP <- 0
    prior.corr <- FALSE
    DP.inference <- "Polya-urn"
    tau2.fixed <- (method == "fullM-DP-g-tau-1")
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
    tau2.fixed = tau2.fixed,
    hyper.param = hyper.param
  )

  # Extract coefficient results
  confint.mod <- cbind(
    t(apply(mod$BetaSamples, 2, quantile, probs = c(0.025, 0.975))),
    colMeans(mod$BetaSamples)
  )[-1, ]
  colnames(confint.mod) <- c("2.5%", "97.5%", "beta")

  confint.mod <- cbind(confint.mod, 1:p, colMeans(mod$GammaSamples))
  colnames(confint.mod) <- c("lower", "upper", "betahat", "ind", "pip")

  # Generate predictions with uncertainty
  coef.mod <- mod$BetaSamples
  pred.te.mean <- cbind(rep(1, nrow(Xte)), Xte) %*% t(coef.mod)
  pred.te.sigma2 <- mod$Sigma2Samples

  pred.te <- lapply(1:ncol(pred.te.mean), function(i) {
    rmvnorm(1,
      mean = pred.te.mean[, i],
      sigma = pred.te.sigma2[i, 1] * diag(nrow(pred.te.mean))
    )
  })
  pred.te <- matrix(unlist(pred.te), ncol = length(pred.te), byrow = FALSE)

  pred.mod <- cbind(
    t(apply(pred.te, 1, quantile, probs = c(0.025, 0.975))),
    rowMeans(pred.te.mean), Yte,
    rep(cv.num, nrow(Xte))
  )
  colnames(pred.mod) <- c("lower", "upper", "yhat", "y", "foldno")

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

  mod.pred.obj <- predict(mod, as.data.frame(Xte), se.fit = TRUE)
  pred.conf <- confint(mod.pred.obj)
  pred.mod <- cbind(pred.conf, Yte, rep(cv.num, nrow(Xte)))
  colnames(pred.mod) <- c("lower", "upper", "yhat", "y", "foldno")

# ------------------------------------------------------------------------------
# Horseshoe Mixture (HSM)
# ------------------------------------------------------------------------------
} else if (method == "HSM") {
  if (method.type == "a-gam") {
    mod.hsm <- HS_mix_regression(
      Y = Y,
      X = X,
      L = 40,
      BNP = TRUE,
      a_BNP = 0,
      Intercept = TRUE,
      a_dir = 1,
      cheap = FALSE,
      thinning = thinning,
      nsim = nmc,
      burn_in = burn,
      tau2fixed = 0,
      verbose = TRUE
    )
  }

  coef.mod <- mod.hsm$mu_beta
  confint.mod <- cbind(
    apply(mod.hsm$beta, 2, quantile, probs = 0.025),
    apply(mod.hsm$beta, 2, quantile, probs = 0.975),
    coef.mod,
    1:p,
    as.numeric(!(apply(mod.hsm$beta, 2, quantile, probs = 0.025) < 0 &
      0 < apply(mod.hsm$beta, 2, quantile, probs = 0.975)))
  )
  colnames(confint.mod) <- c("lower", "upper", "betahat", "ind", "pip")

  # Generate predictions
  pred.post.mean <- mod.hsm$beta0 + mod.hsm$beta %*% t(Xte)
  pred.post.sigma2 <- mod.hsm$sigma2

  pred.post <- lapply(1:nrow(pred.post.mean), function(i) {
    rmvnorm(1,
      mean = pred.post.mean[i, ],
      sigma = pred.post.sigma2[i] * diag(ncol(pred.post.mean))
    )
  })
  pred.post <- matrix(unlist(pred.post), nrow = length(pred.post), byrow = TRUE)

  pred.mod <- cbind(
    t(apply(pred.post, 2, quantile, probs = c(0.025, 0.975))),
    colMeans(pred.post.mean), Yte, rep(cv.num, nrow(Xte))
  )
  colnames(pred.mod) <- c("lower", "upper", "yhat", "y", "foldno")

  mod <- mod.hsm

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

  # Generate predictions
  pred.post.mean <- matrix(rep(1, nrow(Xte)), nrow = nrow(Xte), ncol = 1) %*% bayreg_HS$beta0 +
    as.matrix(Xte) %*% bayreg_HS$beta
  pred.post.sigma2 <- bayreg_HS$sigma2

  pred.post <- lapply(1:ncol(pred.post.mean), function(i) {
    rmvnorm(1,
      mean = pred.post.mean[, i],
      sigma = pred.post.sigma2[1, i] * diag(nrow(pred.post.mean))
    )
  })
  pred.post <- matrix(unlist(pred.post), ncol = length(pred.post), byrow = FALSE)

  pred.mod <- cbind(
    t(apply(pred.post, 1, quantile, probs = c(0.025, 0.975))),
    rowMeans(pred.post.mean), Yte, rep(cv.num, nrow(Xte))
  )
  colnames(pred.mod) <- c("lower", "upper", "yhat", "y", "foldno")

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

  pred.post <- predict(alasso1_cv, newx = Xte, s = alasso1_cv$lambda.min)
  pred.mod <- cbind(
    NA, NA,
    pred.post, Yte,
    rep(cv.num, nrow(Xte))
  )
  colnames(pred.mod) <- c("lower", "upper", "yhat", "y", "foldno")

  mod <- alasso1_cv
}

# ==============================================================================
# SAVE RESULTS
# ==============================================================================

res <- list(
  confint.res = confint.mod,
  pred.res = pred.mod,
  mod.obj = mod
)

if (!dir.exists(res.folder)) {
  dir.create(res.folder, recursive = TRUE)
}

save(res, file = file.path(
  res.folder,
  paste0(method, "-", method.type, "-ozone-", cv.num, ".rda")
))

cat("Results saved.\n")
