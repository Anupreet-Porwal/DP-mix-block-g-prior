#' ============================================================================
#' Conditional Lindley Paradox: Standard g-Prior Baseline
#' ============================================================================
#'
#' This script computes the Bayes factor behavior for standard g-priors
#' (implemented via BAS) as a baseline comparison for the DP-mix-block-g
#' approach.
#'
#' The standard g-prior exhibits the conditional Lindley paradox: as beta_1
#' increases, the posterior evidence for including beta_2 decreases, even
#' though beta_2 = 1 is truly non-zero.
#'
#' Usage:
#'   Rscript g-prior-cond-lindley-paradox.R
#'
#' Output:
#'   - PDF figure showing BF behavior
#'   - .rda file with results
#'
#' @author Anupreet Porwal
#' ============================================================================

rm(list = ls())

library(mvtnorm)
library(BAS)
library(horseshoe)
library(ggplot2)

# ==============================================================================
# SIMULATION PARAMETERS
# ==============================================================================

n <- 100
p <- 2
rho <- 0
sigma2 <- 1
b1 <- c(1, 3, 5, 7, 10, 15, 20, 40, 60)
seedlist <- round(seq(1, 5900, length.out = 100))

# ==============================================================================
# HELPER FUNCTION
# ==============================================================================

#' Extract Log Marginal for Specific Model from BAS
#'
#' @param bas.fit A fitted BAS object
#' @param model Binary vector indicating which variables are included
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
# DATA GENERATION
# ==============================================================================

#' Generate Data for Conditional Lindley Paradox Experiment
#'
#' @param n Sample size
#' @param p Number of predictors
#' @param rho Correlation between predictors
#' @param b0 Intercept (default 0.5)
#' @param b1 Vector of beta_1 values to test
#' @param seed Random seed
#' @return List of datasets, one per beta_1 value
generate.condLP.data <- function(n, p, rho, b0 = 0.5, b1, seed = 2) {
  set.seed(seed)
  J <- matrix(1, nr = p, nc = p)
  I <- diag(p)
  Sigma <- rho * J + (1 - rho) * I

  X <- rmvnorm(n, sigma = Sigma)
  X <- apply(X, 2, function(x) x - mean(x))
  X <- apply(X, 2, function(x) x / sqrt(sum(x^2)))

  dat.list <- list()
  for (i in seq_along(b1)) {
    beta0 <- c(b1[i], 1)
    y <- rnorm(n, mean = b0 + X %*% beta0, sd = sqrt(sigma2))
    dat.list[[i]] <- list(X = X, y = y, beta0 = beta0)
  }
  return(dat.list)
}

# ==============================================================================
# RUN SIMULATION ACROSS ALL REPLICATES
# ==============================================================================

dat.gprior <- data.frame()

for (ind in seq_along(seedlist)) {
  cat(sprintf("Replicate %d/%d\n", ind, length(seedlist)))

  D <- generate.condLP.data(
    n = n, p = p, rho = rho, b1 = b1,
    seed = seedlist[ind]
  )

  for (i in seq_along(b1)) {
    X <- D[[i]]$X
    y <- D[[i]]$y
    beta0 <- D[[i]]$beta0
    sim.data <- as.data.frame(cbind(X, y))

    # Fit g-prior via BAS with hyper-g/n
    mod <- bas.lm(
      y ~ .,
      data = sim.data,
      prior = "hyper-g-n",
      alpha = 3,
      method = "BAS"
    )

    # Bayes factor: M_2 (both variables) vs M_1 (only beta_1)
    BF_M21 <- bas.logmarg(mod, c(1, 1)) - bas.logmarg(mod, c(1, 0))

    BF.mod <- cbind(BF_M21, b1[i])
    colnames(BF.mod) <- c("logBF21", "beta1")
    dat.gprior <- rbind(dat.gprior, BF.mod)
  }
}

dat.gprior$beta1 <- factor(dat.gprior$beta1)

# ==============================================================================
# SAVE AND PLOT
# ==============================================================================

results_dir <- "results"
if (!dir.exists(results_dir)) {
  dir.create(results_dir, recursive = TRUE)
}

# Save results
res <- list(BF_beta1 = dat.gprior)
save(res, file = file.path(results_dir, "g-prior-hyper-g-n-cond-lindley-paradox.rda"))

# Create boxplot
pdf(file.path(results_dir, "g-prior-hyper-g-n-cond-lindley-paradox.pdf"),
    width = 8.5, height = 6.5)
print(
  ggplot(dat.gprior, aes(x = beta1, y = logBF21, fill = beta1)) +
    geom_boxplot() +
    theme_bw() +
    xlab(expression(beta[1])) +
    ylab(expression(log(BF["2:1"]))) +
    ggtitle("Conditional Lindley Paradox with Standard g-Prior") +
    theme(legend.position = "none")
)
dev.off()

cat("Results saved to", results_dir, "\n")
