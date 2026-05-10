#' ============================================================================
#' Plot Conditional Lindley Paradox Results - DP Block-g Method
#' ============================================================================
#'
#' This script generates plots showing how the DP block-g method handles the
#' conditional Lindley paradox, where increasing beta1 should not decrease
#' evidence for beta2.
#'
#' Plots generated:
#'   - log(BF_2:1) vs beta1 across 100 simulated datasets
#'   - P(xi_1 != xi_2 | Y) vs beta1 (probability of different shrinkage)
#'
#' Prerequisites:
#'   Run 02-run-dpbg-simulation.R to generate result files
#'
#' Output:
#'   PDF plots in results/cond-lindley-paradox/graphics/
#'
#' @author Anupreet Porwal
#' ============================================================================

rm(list = ls())

# ==============================================================================
# LOAD DEPENDENCIES
# ==============================================================================

library(gridExtra)
library(ggplot2)
library(dplyr)
library(cowplot)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

results_dir <- "results/cond-lindley-paradox"
figures_dir <- file.path(results_dir, "graphics")

if (!dir.exists(figures_dir)) {
  dir.create(figures_dir, recursive = TRUE)
}

# Method and prior settings
method <- "DP-b-g-tau-1-alpha-jeffreys"
method.type <- "hyper-g-n"
rho <- 0

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

#' Compute Confidence Interval for Quantile
#'
#' @param y Numeric vector of data
#' @param q Quantile of interest (default: 0.5 for median)
#' @param conf.level Confidence level (default: 0.95)
#' @param na.rm Remove NA values (default: TRUE)
#' @return Data frame with y (quantile), ymin, ymax
quantile_cl <- function(y, q = 0.5, conf.level = 0.95, na.rm = TRUE) {
  alpha <- 1 - conf.level
  if (na.rm) y <- y[!is.na(y)]
  n <- length(y)
  l <- qbinom(alpha / 2, size = n, prob = q)
  u <- 1 + n - l
  ys <- sort.int(c(-Inf, y, Inf), partial = c(1 + l, 1 + u))
  data.frame(
    y = quantile(y, probs = q, na.rm = na.rm, type = 8),
    ymin = ys[1 + l],
    ymax = ys[1 + u]
  )
}

#' Compute Confidence Interval for Median
#'
#' @param y Numeric vector of data
#' @param conf.level Confidence level (default: 0.95)
#' @param na.rm Remove NA values (default: TRUE)
#' @return Data frame with y (median), ymin, ymax
median_cl <- function(y, conf.level = 0.95, na.rm = TRUE) {
  quantile_cl(y, q = 0.5, conf.level = conf.level, na.rm = na.rm)
}

#' Calculate Posterior Probabilities for All Models
#'
#' @param gamsamp Matrix of gamma (inclusion) samples
#' @return Vector of posterior model probabilities
postprobs <- function(gamsamp) {
  p <- ncol(gamsamp)
  model.list <- as.matrix(expand.grid(replicate(p, 0:1, simplify = FALSE)))
  freq <- rep(0, 2^p)
  for (i in 1:nrow(model.list)) {
    freq[i] <- sum(apply(gamsamp, 1, function(x) {
      all(x == model.list[i, ])
    }))
  }
  return(freq / sum(freq))
}

#' Calculate Probability of Different Shrinkage Parameters
#'
#' @param df Data frame containing gsamples element
#' @return Probability that g1 != g2
calculate_probability <- function(df) {
  temp <- df$gsamples
  prob <- mean(temp[complete.cases(temp), 1] != temp[complete.cases(temp), 2])
  return(prob)
}

# ==============================================================================
# LOAD AND PROCESS RESULTS
# ==============================================================================

res.bf <- data.frame()

for (k in 1:100) {
  file.name <- file.path(
    results_dir,
    paste(method, method.type, rho, k, "paradox.rda", sep = "-")
  )

  if (file.exists(file.name)) {
    load(file.name)
  } else {
    next
  }

  cat("Processing dataset:", k, "\n")

  # Calculate probability that g1 != g2 for each beta1 value

prob_gi_not_equal_given_M2 <- unlist(lapply(res$models, function(model) {
    calculate_probability(model)
  }))

  res$BF_beta1 <- cbind(res$BF_beta1, k, prob_gi_not_equal_given_M2)
  colnames(res$BF_beta1)[6] <- "Dataset"

  res.bf <- rbind(res.bf, res$BF_beta1)
}

# ==============================================================================
# PREPARE DATA FOR PLOTTING
# ==============================================================================

res.bf$Dataset <- factor(res.bf$Dataset)
res.bf$beta1 <- as.numeric(as.character(res.bf$beta1))

# Filter to beta1 <= 250
res.bf <- res.bf %>% filter(beta1 <= 250)

# ==============================================================================
# GENERATE PLOTS
# ==============================================================================

# ------------------------------------------------------------------------------
# Log Bayes Factor Plot
# ------------------------------------------------------------------------------
plot_dif_datasets <- ggplot(res.bf, aes(x = beta1, y = logBF21, group = Dataset)) +
  scale_x_continuous(breaks = seq(0, 250, by = 20), expand = c(0, 0)) +
  geom_line(aes(color = Dataset), alpha = 0.5) +
  scale_color_manual(values = rep("gray70", length(levels(res.bf$Dataset)))) +
  stat_summary(fun = median, geom = "line", aes(group = 1), color = "blue", size = 1.5) +
  ylab(expression(log(BF[2:1]))) +
  xlab(expression(beta[1])) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 8, angle = 45),
    legend.position = "None"
  )

pdf(file.path(figures_dir, paste(method, method.type, rho, "paradox_logBF.pdf", sep = "-")),
    width = 8.5, height = 6.5)
print(plot_dif_datasets)
dev.off()

# ------------------------------------------------------------------------------
# Probability of Different Shrinkage Parameters Plot
# ------------------------------------------------------------------------------
plot_dif_datasets_prob_gi_not_equal <- ggplot(
  res.bf,
  aes(x = beta1, y = prob_gi_not_equal_given_M2, group = Dataset)
) +
  scale_x_continuous(breaks = seq(0, 250, by = 20), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(0, 1, by = 0.1), expand = c(0, 0)) +
  geom_line(aes(color = Dataset), alpha = 0.5) +
  scale_color_manual(values = rep("gray70", length(levels(res.bf$Dataset)))) +
  stat_summary(fun = median, geom = "line", aes(group = 1), color = "blue", size = 1.5) +
  ylab(expression(paste("P(", xi[1] != xi[2], "| Y)"))) +
  xlab(expression(beta[1])) +
  theme_bw() +
  theme(
    axis.text.x = element_text(size = 8, angle = 45),
    legend.position = "None"
  )

pdf(file.path(figures_dir, paste(method, method.type, rho, "paradox_prob_gi_not_equal.pdf", sep = "-")),
    width = 8.5, height = 6.5)
print(plot_dif_datasets_prob_gi_not_equal)
dev.off()

cat("Lindley paradox plots saved to:", figures_dir, "\n")
