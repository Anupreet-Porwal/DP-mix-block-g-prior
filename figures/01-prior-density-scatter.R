#' ============================================================================
#' Prior Density Scatter Plots for Different Priors
#' ============================================================================
#'
#' This script generates scatter plots comparing the prior distributions
#' of coefficients under different priors:
#'   - g-prior: Single shared shrinkage parameter
#'   - GL-g prior: Group Lasso style with separate g per coefficient
#'   - DP block-g prior: Dirichlet Process mixture of block g-priors
#'   - Horseshoe: Global-local shrinkage prior
#'   - Som: Semi-orthogonal block prior
#'
#' Output:
#'   Generates PDF scatter plots showing joint prior distribution of (beta1, beta2)
#'
#' @author Anupreet Porwal
#' ============================================================================

rm(list = ls())

# ==============================================================================
# LOAD DEPENDENCIES
# ==============================================================================

library(mvtnorm)
library(invgamma)
library(ggplot2)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

n <- 100          # Sample size
p <- 2            # Number of predictors
rho <- 0.5        # Correlation between predictors
sigma2 <- 1       # Error variance
samp <- 10000     # Number of samples

# Output directory for figures
figures_dir <- "results/figures"
if (!dir.exists(figures_dir)) {
  dir.create(figures_dir, recursive = TRUE)
}

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

#' Sample from Hyper-g Prior on g
#'
#' @param n Number of samples
#' @param a Hyperparameter (a = 3 for hyper-g)
#' @return Vector of g values
rhyperg <- function(n, a) {
  h <- rbeta(n, 1, a / 2 - 1)
  while (any(h / (1 - h) == Inf)) {
    h <- rbeta(n, 1, a / 2 - 1)
  }
  return(h / (1 - h))
}

#' Sample from Hyper-g/n Prior on g
#'
#' @param x Number of samples
#' @param a Hyperparameter
#' @param n Sample size
#' @return Vector of g values (scaled by n)
rhypergn <- function(x, a, n) {
  h <- rbeta(x, 1, a / 2 - 1)
  return(n * h / (1 - h))
}

# ==============================================================================
# GENERATE DESIGN MATRIX
# ==============================================================================

# Compound symmetry covariance structure
J <- matrix(1, nr = p, nc = p)
I <- diag(p)
Sigma <- rho * J + (1 - rho) * I

# Generate and center/scale design matrix
X <- rmvnorm(n, sigma = Sigma)
X <- apply(X, 2, function(x) x - mean(x))
X <- apply(X, 2, function(x) x / sqrt(sum(x^2)))

xtx_inv <- solve(t(X) %*% X)

# ==============================================================================
# SAMPLE FROM DIFFERENT PRIORS
# ==============================================================================

# ------------------------------------------------------------------------------
# Unit Information Prior (UIP)
# ------------------------------------------------------------------------------
df_uip <- rmvnorm(samp, mean = rep(0, 2), sigma = n * sigma2 * xtx_inv)
df_uip <- as.data.frame(df_uip)
df_uip$method <- "UIP"

# ------------------------------------------------------------------------------
# Standard g-prior (single g for all coefficients)
# ------------------------------------------------------------------------------
g_val <- rhypergn(samp, 3, n)

df_gprior <- apply(as.matrix(g_val), 1, function(g) {
  rmvnorm(1, mean = rep(0, 2), sigma = g * sigma2 * xtx_inv)
})
df_gprior <- t(df_gprior)
df_gprior <- as.data.frame(df_gprior)
df_gprior$method <- "g-prior"

# ------------------------------------------------------------------------------
# GL-g prior (separate g for each coefficient)
# ------------------------------------------------------------------------------
g_val1 <- rhypergn(samp, 3, n)
g_val2 <- rhypergn(samp, 3, n)
g_val <- cbind(g_val1, g_val2)

df_glg <- apply(as.matrix(g_val), 1, function(g) {
  g_half <- diag(sqrt(g), nrow = length(g))
  rmvnorm(1, mean = rep(0, 2), sigma = sigma2 * g_half %*% xtx_inv %*% g_half)
})
df_glg <- t(df_glg)
df_glg <- as.data.frame(df_glg)
df_glg$method <- "GL-g prior"

# ------------------------------------------------------------------------------
# DP block-g prior (mixture of 1 or 2 clusters)
# ------------------------------------------------------------------------------
a0 <- 1
K <- sample(1:2, samp, replace = TRUE)
g_val <- matrix(NA, nrow = length(K), ncol = 2)

for (i in 1:length(K)) {
  if (K[i] == 1) {
    # Both coefficients share same g
    g1 <- rhypergn(1, 3, n)
    g_val[i, ] <- rep(g1, 2)
  } else {
    # Each coefficient has its own g
    g_val[i, ] <- c(rhypergn(1, 3, n), rhypergn(1, 3, n))
  }
}

df_dpbg <- apply(as.matrix(g_val), 1, function(g) {
  g_half <- diag(sqrt(g), nrow = length(g))
  rmvnorm(1, mean = rep(0, 2), sigma = sigma2 * g_half %*% xtx_inv %*% g_half)
})
df_dpbg <- t(df_dpbg)
df_dpbg <- as.data.frame(df_dpbg)
df_dpbg$method <- "DP block-g prior"

# ------------------------------------------------------------------------------
# Horseshoe prior
# ------------------------------------------------------------------------------
nu1 <- rinvgamma(samp, 1 / 2, 1)
nu2 <- rinvgamma(samp, 1 / 2, 1)
xi <- rinvgamma(samp, 1 / 2, 1)

l1 <- rinvgamma(samp, 1 / 2, 1 / nu1)
l2 <- rinvgamma(samp, 1 / 2, 1 / nu2)
tau <- rinvgamma(samp, 1 / 2, 1 / xi)

df_hs <- data.frame(
  V1 = rnorm(samp, 0, sd = sqrt(l1 * tau * sigma2)),
  V2 = rnorm(samp, 0, sd = sqrt(l2 * tau * sigma2)),
  method = "Horseshoe"
)

# ------------------------------------------------------------------------------
# Som block-g prior (orthogonal blocks)
# ------------------------------------------------------------------------------
g_val1 <- rhypergn(samp, 3, n)
g_val2 <- rhypergn(samp, 3, n)
x1tx1_inv <- 1 / sum(X[, 1]^2)
x2tx2_inv <- 1 / sum(X[, 2]^2)

df_somg <- data.frame(
  V1 = rnorm(samp, 0, sd = sqrt(g_val1 * sigma2 * x1tx1_inv)),
  V2 = rnorm(samp, 0, sd = sqrt(g_val2 * sigma2 * x2tx2_inv)),
  method = "Som"
)

# ==============================================================================
# GENERATE PLOTS
# ==============================================================================

df_to_plot <- rbind(df_gprior, df_glg, df_dpbg, df_hs, df_somg)

# g-prior scatter
p_gprior <- df_gprior %>%
  ggplot(aes(x = V1, y = V2)) +
  geom_point(size = 0.25, alpha = 0.25) +
  xlim(-80, 80) + ylim(-80, 80) +
  theme_bw() +
  xlab(expression(beta[1])) +
  ylab(expression(beta[2]))

pdf(file.path(figures_dir, "density_scatter_gprior.pdf"), width = 2.5, height = 2)
print(p_gprior)
dev.off()

# GL-g scatter
p_glg <- df_glg %>%
  ggplot(aes(x = V1, y = V2)) +
  geom_point(size = 0.25, alpha = 0.25) +
  xlim(-80, 80) + ylim(-80, 80) +
  theme_bw() +
  xlab(expression(beta[1])) +
  ylab(expression(beta[2]))

pdf(file.path(figures_dir, "density_scatter_glg.pdf"), width = 2.5, height = 2)
print(p_glg)
dev.off()

# DP block-g scatter
p_dpbg <- df_dpbg %>%
  ggplot(aes(x = V1, y = V2)) +
  geom_point(size = 0.25, alpha = 0.25) +
  xlim(-80, 80) + ylim(-80, 80) +
  theme_bw() +
  xlab(expression(beta[1])) +
  ylab(expression(beta[2]))

pdf(file.path(figures_dir, "density_scatter_dpbg.pdf"), width = 2.5, height = 2)
print(p_dpbg)
dev.off()

# Horseshoe scatter
p_HS <- df_hs %>%
  ggplot(aes(x = V1, y = V2)) +
  geom_point(size = 0.25, alpha = 0.25) +
  xlim(-80, 80) + ylim(-80, 80) +
  theme_bw() +
  xlab(expression(beta[1])) +
  ylab(expression(beta[2]))

pdf(file.path(figures_dir, "density_scatter_hs.pdf"), width = 2.5, height = 2)
print(p_HS)
dev.off()

# Som scatter
p_somg <- df_somg %>%
  ggplot(aes(x = V1, y = V2)) +
  geom_point(size = 0.25, alpha = 0.25) +
  xlim(-80, 80) + ylim(-80, 80) +
  theme_bw() +
  xlab(expression(beta[1])) +
  ylab(expression(beta[2]))

pdf(file.path(figures_dir, "density_scatter_somg.pdf"), width = 2.5, height = 2)
print(p_somg)
dev.off()

cat("Density plots saved to:", figures_dir, "\n")
