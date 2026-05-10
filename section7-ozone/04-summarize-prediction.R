#' ============================================================================
#' Real Data Prediction Summary (Ozone Dataset)
#' ============================================================================
#'
#' This script summarizes prediction results from cross-validation on the
#' ozone dataset, generating boxplots for prediction MSE, MIS, and model size.
#'
#' Prerequisites:
#'   Run 02-run-prediction-cv.R to generate result files
#'
#' Output:
#'   PDF boxplots in results/real-data/pred/
#'
#' @author Anupreet Porwal
#' ============================================================================

rm(list = ls())

# ==============================================================================
# LOAD DEPENDENCIES
# ==============================================================================

library(tidyverse)
library(dplyr)
library(gridExtra)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Dataset to summarize
data.name <- "ozone"

# Results directory
results_dir <- file.path("results/real-data/pred", data.name)

# Methods to compare
method.names <- c(
  "different-g-tau-1",
  "DP-b-g-tau-1-alpha-jeffreys",
  "BAS-g"
)

# Add prior suffix
method.names <- paste(method.names, "hyper-g-n", sep = "-")

# Add non-Bayesian methods
method.names <- c(
  method.names,
  "adaptive-lasso-alasso",
  "HSM-a-gam",
  "Horseshoe-hs"
)

# Display name mapping
METHOD_DISPLAY_NAMES <- c(
  "BAS-g-hyper-g-n" = "g-prior",
  "different-g-tau-1-hyper-g-n" = "GL-g",
  "DP-b-g-tau-1-alpha-jeffreys-hyper-g-n" = "DP block-g",
  "Som-hyper-g-n" = "Som et al.",
  "adaptive-lasso-alasso" = "ALasso",
  "HSM-a-gam" = "HSM",
  "Horseshoe-hs" = "Horseshoe"
)

# ==============================================================================
# LOAD AND PROCESS RESULTS
# ==============================================================================

setwd(results_dir)

df_pred_full <- data.frame()
df_post_a0 <- data.frame()

for (i in 1:length(method.names)) {
  # Find result files for this method
  method.files <- list.files(pattern = paste(method.names[i], "-", data.name, sep = ""))

  # Exclude fold-specific files if any
  if (length(grep("Fold", method.files)) != 0) {
    method.files <- method.files[-grep("Fold", method.files)]
  }

  if (length(method.files) == 0) {
    warning("No result files found for: ", method.names[i])
    next
  }

  for (k in 1:length(method.files)) {
    load(method.files[k])

    # Extract DP concentration parameter posterior for DP methods
    if (method.names[i] %in% c(
      "DP-b-g-tau-1-alpha-jeffreys-hyper-g-n",
      "DP-b-g-tau-random-alpha-jeffreys-hyper-g-n"
    )) {
      df_temp <- data.frame(
        mean = mean(res$mod.obj$aBNPSamples),
        median = median(res$mod.obj$aBNPSamples),
        lowerCI = quantile(res$mod.obj$aBNPSamples, 0.025),
        upperCI = quantile(res$mod.obj$aBNPSamples, 0.975),
        method = method.names[i],
        fold = k
      )
      df_post_a0 <- rbind(df_post_a0, df_temp)
    }

    # Process prediction results
    res$pred.res <- as.data.frame(res$pred.res)
    res$confint.res <- as.data.frame(res$confint.res)

    res$pred.res <- res$pred.res %>%
      mutate(
        method = method.names[i],
        coverage = (y >= lower & y <= upper),
        width = upper - lower,
        mis = upper - lower +
          2 / 0.025 * (lower - y) * (y < lower) +
          2 / 0.025 * (y - upper) * (y > upper),
        mse = (yhat - y)^2,
        pipmodsize = sum(res$confint.res$pip > 0.5)
      )

    df_pred_full <- rbind(df_pred_full, res$pred.res)
  }
}

# ==============================================================================
# COMPUTE SUMMARY STATISTICS
# ==============================================================================

# Summary by fold
df_pred_by_fold <- df_pred_full %>%
  group_by(method, foldno) %>%
  summarise(
    amse = mean(mse, na.rm = TRUE),
    acov = mean(coverage, na.rm = TRUE),
    awidth = mean(width, na.rm = TRUE),
    amis = mean(mis, na.rm = TRUE),
    amodsize = mean(pipmodsize, na.rm = TRUE),
    .groups = "drop"
  )

# DP concentration parameter summary
if (nrow(df_post_a0) > 0) {
  df_a0sum_by_fold <- df_post_a0 %>%
    group_by(method) %>%
    summarise(
      avg = mean(mean),
      med = mean(median),
      alower = mean(lowerCI),
      aupper = mean(upperCI)
    )
}

# Median summary
pred_sum_median <- df_pred_by_fold %>%
  group_by(method) %>%
  summarise(
    mmse = median(amse),
    mcov = median(acov),
    mwidth = median(awidth),
    mmis = median(amis),
    mmodsize = median(amodsize)
  )

# Mean summary
pred_sum_mean <- df_pred_full %>%
  group_by(method) %>%
  summarise(
    amse = mean(mse),
    acov = mean(coverage),
    awidth = mean(width),
    amis = mean(mis),
    amodsize = mean(pipmodsize)
  )

# ==============================================================================
# APPLY DISPLAY NAMES
# ==============================================================================

for (old_name in names(METHOD_DISPLAY_NAMES)) {
  df_pred_by_fold$method <- replace(
    df_pred_by_fold$method,
    df_pred_by_fold$method == old_name,
    METHOD_DISPLAY_NAMES[old_name]
  )
}

# Set factor levels for consistent ordering
df_pred_by_fold$method <- factor(
  df_pred_by_fold$method,
  levels = c("g-prior", "Som et al.", "GL-g", "DP block-g", "Horseshoe", "HSM", "ALasso")
)

# ==============================================================================
# GENERATE PLOTS
# ==============================================================================

figures_dir <- "results/real-data/pred"

# Combined plot
p1 <- ggplot(df_pred_by_fold, aes(x = method, y = amse, group = method)) +
  geom_boxplot() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylab("Prediction MSE")

p2 <- ggplot(df_pred_by_fold, aes(x = method, y = amis, group = method)) +
  geom_boxplot() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylab("Prediction MIS")

p3 <- ggplot(df_pred_by_fold, aes(x = method, y = amodsize, group = method)) +
  geom_boxplot() +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylab("Average model size")

pdf(file.path(figures_dir, paste0("pred-", data.name, ".pdf")), width = 8.5, height = 5.5)
grid.arrange(p1, p2, p3, ncol = 3)
dev.off()

# Individual plots
pdf(file.path(figures_dir, paste0("amse-pred-", data.name, ".pdf")))
print(p1)
dev.off()

pdf(file.path(figures_dir, paste0("amodsize-pred-", data.name, ".pdf")))
ggplot(df_pred_by_fold, aes(x = method, y = amodsize, group = method)) +
  geom_boxplot() +
  theme_bw() +
  ylim(0, 25) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  ylab("Average model size")
dev.off()

pdf(file.path(figures_dir, paste0("amis-pred-", data.name, ".pdf")))
print(p2)
dev.off()

cat("Prediction summary plots saved to:", figures_dir, "\n")
