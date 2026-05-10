#' ============================================================================
#' Summarize Denti Simulation Results Across 100 Datasets
#' ============================================================================
#'
#' This script summarizes the results from the Denti simulation study across
#' 100 replicate datasets for a given rho (correlation) level.
#'
#' Computes:
#'   - Coefficient estimation metrics: MSE, coverage, interval width, MIS
#'   - Prediction metrics: MSE, coverage, interval width, MIS
#'   - Model selection metrics: F1 score, AUPRC, model size
#'   - Power and Type I error rates by coefficient type
#'
#' Generates boxplots comparing methods across scenarios (p = 250, 500, 750).
#'
#' Usage:
#'   Rscript section6.2-simulation/03-summarize-results.R
#'
#' Note: Set rho.choice and results_dir before running.
#'
#' @author Anupreet Porwal
#' ============================================================================

rm(list = ls())

# ==============================================================================
# LOAD DEPENDENCIES
# ==============================================================================

library(tidyverse)
library(dplyr)
library(ggplot2)
library(PRROC)  # For pr.curve() function

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Directory containing simulation results
results_dir <- "results/denti-simulation"

# Output directory for figures
figures_dir <- file.path(results_dir, "figures")
if (!dir.exists(figures_dir)) {
  dir.create(figures_dir, recursive = TRUE)
}

# Correlation level to summarize (0, 0.5, or 0.9)
rho.choice <- 0.5

# Convert rho to file naming suffix
# File naming: rho-{rho*10+1} so rho=0 -> rho-1, rho=0.5 -> rho-6, rho=0.9 -> rho-10
rho.suffix <- rho.choice * 10 + 1

# Scenario configurations: c(nsim, burnin, thinning, n, p, n_per_signal_class)
s1 <- c(5000, 5000, 5, 500, 250, 100)
s2 <- c(5000, 5000, 5, 500, 500, 100)
s3 <- c(5000, 5000, 5, 500, 750, 100)
Scenario <- list(s1, s2, s3)

# ==============================================================================
# HELPER FUNCTIONS
# ==============================================================================

#' Compute Area Under Precision-Recall Curve
#'
#' @param probs Predicted probabilities (e.g., posterior inclusion probabilities)
#' @param lab Binary labels (TRUE = non-zero coefficient)
#' @return AUPRC value or NA if all probabilities are missing
auprc <- function(probs, lab) {
  if (all(is.na(probs))) {
    return(NA)
  } else {
    fg <- probs[lab == TRUE]
    bg <- probs[lab == FALSE]
    pr <- pr.curve(scores.class0 = fg, scores.class1 = bg)
    return(pr$auc.integral)
  }
}

#' Compute F1 Score
#'
#' @param x Predicted binary values (model selection)
#' @param t True binary values (non-zero coefficients)
#' @return F1 score (harmonic mean of precision and sensitivity)
F1score <- function(x, t) {
  sens <- sum(t == 1 & x == 1) / sum(t)  # Sensitivity (recall)
  prec <- sum(t == 1 & x == 1) / sum(x)  # Precision
  F1 <- 2 * sens * prec / (sens + prec)
  return(F1)
}

#' Remove Outliers Based on IQR
#'
#' @param df Data frame with normamse column
#' @return Data frame with outliers removed
remove_outliers <- function(df) {
  Q1 <- quantile(df$normamse, 0.25)
  Q3 <- quantile(df$normamse, 0.75)
  IQR <- Q3 - Q1
  df %>%
    filter(normamse >= (Q1 - 1.5 * IQR) & normamse <= (Q3 + 1.5 * IQR))
}

# ==============================================================================
# METHOD NAMES CONFIGURATION
# ==============================================================================

# Methods to analyze
method.names <- c(
  "different-g-tau-1",
  "DP-b-g-tau-1-alpha-jeffreys",
  "Som2-g",
  "Som3-g",
  "BAS-g"
)
method.names <- paste(method.names, "hyper-g-n", sep = "-")

# Add non-Bayesian methods
method.names <- c(
  method.names,
  "adaptive-lasso-alasso",
  "HSM-a-gam",
  "HSM-oracle",
  "Horseshoe-hs"
)

# Display names mapping for plots
METHOD_DISPLAY_NAMES <- c(
  "BAS-g-hyper-g-n" = "g-prior",
  "different-g-tau-1-hyper-g-n" = "GL-g",
  "different-g-tau-random-hyper-g-n" = "GL-g (tau2/n~HC)",
  "DP-b-g-tau-1-alpha-jeffreys-hyper-g-n" = "DP block-g",
  "DP-b-g-tau-random-alpha-jeffreys-hyper-g-n" = "DP block-g (tau2/n~HC)",
  "Som2-g-hyper-g-n" = "Som et al. (K=2)",
  "Som3-g-hyper-g-n" = "Som et al. (K=3)",
  "adaptive-lasso-alasso" = "ALasso",
  "Horseshoe-hs" = "Horseshoe",
  "HSM-a-gam" = "HSM",
  "HSM-oracle" = "HSM-oracle"
)

# ==============================================================================
# INITIALIZE RESULT MATRICES
# ==============================================================================

# Coefficient estimation metrics (by signal strength)
signal_1_MIS <- signal_10_MIS <- noise_MIS <- matrix(
  NA, nrow = length(method.names), ncol = length(Scenario)
)
signal_1_cov <- signal_10_cov <- noise_cov <- matrix(
  NA, nrow = length(method.names), ncol = length(Scenario)
)
signal_1_width <- signal_10_width <- noise_width <- matrix(
  NA, nrow = length(method.names), ncol = length(Scenario)
)
signal_1_mse <- signal_10_mse <- noise_mse <- matrix(
  NA, nrow = length(method.names), ncol = length(Scenario)
)

# Model selection metrics
F1_mat <- auprc_mat <- modsize_mat <- matrix(
  NA, nrow = length(method.names), ncol = length(Scenario)
)

# Prediction metrics
pred_MIS <- pred_cov <- pred_width <- pred_mse <- matrix(
  NA, nrow = length(method.names), ncol = length(Scenario)
)

# Set row names
rownames(signal_1_MIS) <- rownames(signal_10_MIS) <- rownames(noise_MIS) <- method.names
rownames(signal_1_cov) <- rownames(signal_10_cov) <- rownames(noise_cov) <- method.names
rownames(signal_1_width) <- rownames(signal_10_width) <- rownames(noise_width) <- method.names
rownames(signal_1_mse) <- rownames(signal_10_mse) <- rownames(noise_mse) <- method.names
rownames(F1_mat) <- rownames(auprc_mat) <- rownames(modsize_mat) <- method.names
rownames(pred_MIS) <- rownames(pred_cov) <- rownames(pred_width) <- rownames(pred_mse) <- method.names

# Summary data frames
df_coef_summary <- df_pred_summary <- df_coef_perds_summary <- data.frame()
df_pred_perds_summary <- df_modsel_summary <- df_modsel_perds_summary <- data.frame()
df_power_type_1_perds_summary <- data.frame()

# ==============================================================================
# LOAD AND PROCESS RESULTS
# ==============================================================================

cat(sprintf("Processing results for rho = %s\n", rho.choice))

for (i in seq_along(method.names)) {
  cat(sprintf("  Method %d/%d: %s\n", i, length(method.names), method.names[i]))

  # Find all result files for this method and rho
  # File naming: rho-{rho*10+1} so rho=0 -> rho-1, rho=0.5 -> rho-6, rho=0.9 -> rho-10
  method.files <- list.files(
    results_dir,
    pattern = paste0(method.names[i], "-rho-", rho.suffix),
    full.names = TRUE
  )

  df_full <- data.frame()
  df_pred_full <- data.frame()

  for (k in seq_along(method.files)) {
    if (!file.exists(method.files[k])) next

    load(method.files[k])

    # Process coefficient results
    df <- res$confint.res
    df_full <- rbind(df_full, df %>%
      mutate(
        coverage = (beta0 >= lower & beta0 <= upper),
        width = upper - lower,
        mis = upper - lower +
          2 / 0.025 * (lower - beta0) * (beta0 < lower) +
          2 / 0.025 * (beta0 - upper) * (beta0 > upper),
        mse = (betahat - beta0)^2,
        method = method.names[i],
        gam = abs(beta0) > 0,
        mpm.mod = pip >= 0.5
      ))

    # For shrinkage methods, compute PIP from credible intervals
    if (method.names[i] %in% tail(method.names, 3)) {
      df_full <- df_full %>% mutate(pip = !(0 >= lower & 0 <= upper))
      df_full <- df_full %>% mutate(mpm.mod = pip >= 0.5)
    }

    # Process prediction results
    df_pred <- res$pred.res
    df_pred <- as.data.frame(df_pred)
    df_pred_full <- rbind(df_pred_full, df_pred %>%
      mutate(
        coverage = (y >= lower & y <= upper),
        width = upper - lower,
        mis = upper - lower +
          2 / 0.025 * (lower - y) * (y < lower) +
          2 / 0.025 * (y - upper) * (y > upper),
        mse = (yhat - y)^2,
        method = method.names[i]
      ))
  }

  if (nrow(df_full) == 0) next

  # --------------------------------------------------------------------------
  # Compute Power and Type I Error
  # --------------------------------------------------------------------------
  df_power_type_1_method_perds <- df_full %>%
    group_by(p, rho, method, dno, coef_type) %>%
    summarise(
      power = mean(gam == 1 & mpm.mod == 1),
      type_1_error = mean(gam == 0 & mpm.mod == 1),
      .groups = "drop"
    )

  # --------------------------------------------------------------------------
  # Model Selection Metrics (Per Dataset)
  # --------------------------------------------------------------------------
  df_modsel_perds <- df_full %>%
    group_by(p, rho, method, dno) %>%
    dplyr::select(method, p, rho, dno, gam, mpm.mod, pip) %>%
    summarise(
      F1 = F1score(mpm.mod, gam),
      auprc = auprc(pip, gam),
      mpm.modsize = sum(mpm.mod),
      .groups = "drop"
    ) %>%
    as.data.frame()

  # --------------------------------------------------------------------------
  # Prediction Metrics (Per Dataset)
  # --------------------------------------------------------------------------
  df_pred_method_perds_summary <- df_pred_full %>%
    group_by(p, rho, method, dno) %>%
    summarise(
      acov = mean(coverage),
      awidth = mean(width),
      amis = mean(mis),
      amse = mean(mse),
      .groups = "drop"
    ) %>%
    as.data.frame()

  # --------------------------------------------------------------------------
  # Coefficient Metrics (Per Dataset, by Signal Type)
  # --------------------------------------------------------------------------
  df_coef_perds <- df_full %>%
    group_by(p, rho, coef_type, method, dno) %>%
    dplyr::select(method, p, coef_type, rho, coverage, width, mis, mse, dno) %>%
    summarise(
      acov = mean(coverage),
      awidth = mean(width),
      amis = mean(mis),
      amse = mean(mse),
      .groups = "drop"
    ) %>%
    as.data.frame()

  # --------------------------------------------------------------------------
  # Aggregate Summaries
  # --------------------------------------------------------------------------
  df_pred_method_summary <- df_pred_full %>%
    group_by(p, rho, method) %>%
    summarise(
      acov = mean(coverage),
      awidth = mean(width),
      amis = mean(mis),
      amse = mean(mse),
      .groups = "drop"
    ) %>%
    as.data.frame()

  df_coef <- df_full %>%
    group_by(p, rho, coef_type, method) %>%
    dplyr::select(method, p, coef_type, rho, coverage, width, mis, mse) %>%
    summarise(
      acov = mean(coverage),
      awidth = mean(width),
      amis = mean(mis),
      amse = mean(mse),
      .groups = "drop"
    ) %>%
    as.data.frame()

  df_modsel <- df_modsel_perds %>%
    group_by(p, rho, method) %>%
    dplyr::select(method, p, rho, F1, auprc, mpm.modsize) %>%
    summarize(
      avgF1 = mean(F1),
      avgauprc = mean(auprc),
      amodsize = mean(mpm.modsize),
      .groups = "drop"
    )

  # Metrics by signal strength
  df_1 <- data.frame(df_full %>%
    filter(method == method.names[i] & coef_type == 1 & rho == rho.choice) %>%
    group_by(p) %>%
    dplyr::select(p, coverage, width, mis, mse) %>%
    summarise(
      acov = mean(coverage),
      awidth = mean(width),
      amis = mean(mis),
      amse = mean(mse)
    ))

  df_10 <- data.frame(df_full %>%
    filter(method == method.names[i] & coef_type == 10 & rho == rho.choice) %>%
    group_by(p) %>%
    dplyr::select(p, coverage, width, mis, mse) %>%
    summarise(
      acov = mean(coverage),
      awidth = mean(width),
      amis = mean(mis),
      amse = mean(mse)
    ))

  df_0 <- data.frame(df_full %>%
    filter(method == method.names[i] & coef_type == 0 & rho == rho.choice) %>%
    group_by(p) %>%
    dplyr::select(p, coverage, width, mis, mse) %>%
    summarise(
      acov = mean(coverage),
      awidth = mean(width),
      amis = mean(mis),
      amse = mean(mse)
    ))

  # --------------------------------------------------------------------------
  # Store Results in Matrices
  # --------------------------------------------------------------------------
  F1_mat[i, ] <- df_modsel$avgF1
  auprc_mat[i, ] <- df_modsel$avgauprc
  modsize_mat[i, ] <- df_modsel$amodsize

  pred_cov[i, ] <- df_pred_method_summary$acov
  pred_MIS[i, ] <- df_pred_method_summary$amis
  pred_width[i, ] <- df_pred_method_summary$awidth
  pred_mse[i, ] <- df_pred_method_summary$amse

  signal_1_MIS[i, ] <- df_1$amis
  signal_1_cov[i, ] <- df_1$acov
  signal_1_width[i, ] <- df_1$awidth
  signal_1_mse[i, ] <- df_1$amse

  signal_10_MIS[i, ] <- df_10$amis
  signal_10_cov[i, ] <- df_10$acov
  signal_10_width[i, ] <- df_10$awidth
  signal_10_mse[i, ] <- df_10$amse

  noise_MIS[i, ] <- df_0$amis
  noise_cov[i, ] <- df_0$acov
  noise_width[i, ] <- df_0$awidth
  noise_mse[i, ] <- df_0$amse

  # Accumulate per-dataset summaries

  df_coef_perds_summary <- rbind(df_coef_perds_summary, df_coef_perds)
  df_modsel_perds_summary <- rbind(df_modsel_perds_summary, df_modsel_perds)
  df_pred_perds_summary <- rbind(df_pred_perds_summary, df_pred_method_perds_summary)
  df_power_type_1_perds_summary <- rbind(df_power_type_1_perds_summary, df_power_type_1_method_perds)

  df_coef_summary <- rbind(df_coef_summary, df_coef)
  df_modsel_summary <- rbind(df_modsel_summary, df_modsel)
  df_pred_summary <- rbind(df_pred_summary, df_pred_method_summary)
}

# ==============================================================================
# COMPUTE POWER AND TYPE I ERROR SUMMARIES
# ==============================================================================

mean_power_non_zero_coef <- df_power_type_1_perds_summary %>%
  filter(coef_type %in% c(1, 10)) %>%
  group_by(p, rho, method, coef_type) %>%
  summarise(mean_power = mean(power), .groups = "drop")

mean_type1_zero_coef <- df_power_type_1_perds_summary %>%
  filter(coef_type == 0) %>%
  group_by(p, rho, method, coef_type) %>%
  summarise(mean_type_1_error = mean(type_1_error), .groups = "drop")

# Filter methods for power/type I error presentation
methods_to_exclude <- c(
  "Horseshoe-hs",
  "HSM-a-gam",
  "HSM-oracle",
  "DP-b-g-tau-1-hyper-g-n",
  "DP-b-g-tau-random-hyper-g-n"
)

mean_power_non_zero_coef_filtered <- mean_power_non_zero_coef %>%
  filter(!(method %in% methods_to_exclude))

mean_type1_zero_coef_filtered <- mean_type1_zero_coef %>%
  filter(!(method %in% methods_to_exclude))

# Apply display names
for (old_name in names(METHOD_DISPLAY_NAMES)) {
  new_name <- METHOD_DISPLAY_NAMES[old_name]
  mean_power_non_zero_coef_filtered$method <- replace(
    mean_power_non_zero_coef_filtered$method,
    mean_power_non_zero_coef_filtered$method == old_name,
    new_name
  )
  mean_type1_zero_coef_filtered$method <- replace(
    mean_type1_zero_coef_filtered$method,
    mean_type1_zero_coef_filtered$method == old_name,
    new_name
  )
}

# Reshape to wide format
mean_power_non_zero_coef_filtered_wide <- mean_power_non_zero_coef_filtered %>%
  pivot_wider(
    names_from = coef_type,
    values_from = mean_power,
    names_prefix = "power_"
  )

mean_type1_zero_coef_filtered_wide <- mean_type1_zero_coef_filtered %>%
  pivot_wider(
    names_from = coef_type,
    values_from = mean_type_1_error,
    names_prefix = "Type1error_"
  )

power_type_1_df <- inner_join(
  mean_power_non_zero_coef_filtered_wide,
  mean_type1_zero_coef_filtered_wide,
  by = c("p", "rho", "method")
)

# ==============================================================================
# NORMALIZE PREDICTION MSE RELATIVE TO STANDARD G-PRIOR
# ==============================================================================

df_pred_perds_norm_summary <- df_pred_perds_summary %>%
  group_by(p, rho, dno) %>%
  mutate(
    normamse = amse / amse[method == "BAS-g-hyper-g-n"],
    normamis = amis / amis[method == "BAS-g-hyper-g-n"]
  )

# Filter methods for presentation
methods_for_prediction <- c(
  "different-g-tau-1-hyper-g-n",
  "DP-b-g-tau-1-alpha-jeffreys-hyper-g-n",
  "Som2-g-hyper-g-n",
  "Som3-g-hyper-g-n",
  "HSM-a-gam",
  "Horseshoe-hs",
  "adaptive-lasso-alasso"
)

df_pred_perds_norm_summary_filtered <- df_pred_perds_norm_summary %>%
  filter(method %in% methods_for_prediction)

# Apply display names
for (old_name in names(METHOD_DISPLAY_NAMES)) {
  new_name <- METHOD_DISPLAY_NAMES[old_name]
  df_pred_perds_norm_summary_filtered$method <- replace(
    df_pred_perds_norm_summary_filtered$method,
    df_pred_perds_norm_summary_filtered$method == old_name,
    new_name
  )
}

# Set factor levels for plot ordering
df_pred_perds_norm_summary_filtered$method <- factor(
  df_pred_perds_norm_summary_filtered$method,
  levels = c(
    "Som et al. (K=2)",
    "Som et al. (K=3)",
    "GL-g",
    "DP block-g",
    "Horseshoe",
    "HSM",
    "ALasso"
  )
)

# ==============================================================================
# GENERATE PREDICTION MSE PLOTS
# ==============================================================================

# Relative Prediction MSE boxplot
pdf(
  file.path(figures_dir, paste0("pred-normMSE-rho-", rho.choice, "-sigma-1.pdf")),
  width = 8, height = 6
)
df_pred_perds_norm_summary_filtered %>%
  ggplot(aes(x = method, y = normamse)) +
  geom_boxplot() +
  theme_bw() +
  ylab("Relative Prediction MSE") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
  facet_wrap(~p, scales = "free_y")
dev.off()

# Log Relative Prediction MSE boxplot
pdf(
  file.path(figures_dir, paste0("pred-log-normMSE-rho-", rho.choice, "-sigma-1.pdf")),
  width = 8, height = 6
)
df_pred_perds_norm_summary_filtered %>%
  ggplot(aes(x = method, y = log(normamse))) +
  geom_boxplot() +
  theme_bw() +
  ylab("Log Relative Prediction MSE") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8)) +
  facet_wrap(~p, scales = "free_y")
dev.off()

# ==============================================================================
# NORMALIZE COEFFICIENT MSE RELATIVE TO STANDARD G-PRIOR
# ==============================================================================

df_coef_perds_norm_summary <- df_coef_perds_summary %>%
  group_by(p, rho, coef_type, dno) %>%
  mutate(normamse = amse / amse[method == "BAS-g-hyper-g-n"])

df_coef_perds_norm_summary_filtered <- df_coef_perds_norm_summary %>%
  filter(method %in% methods_for_prediction)

# Apply display names
for (old_name in names(METHOD_DISPLAY_NAMES)) {
  new_name <- METHOD_DISPLAY_NAMES[old_name]
  df_coef_perds_norm_summary_filtered$method <- replace(
    df_coef_perds_norm_summary_filtered$method,
    df_coef_perds_norm_summary_filtered$method == old_name,
    new_name
  )
}

# Set factor levels for plot ordering
df_coef_perds_norm_summary_filtered$method <- factor(
  df_coef_perds_norm_summary_filtered$method,
  levels = c(
    "Som et al. (K=2)",
    "Som et al. (K=3)",
    "GL-g",
    "DP block-g",
    "Horseshoe",
    "HSM",
    "ALasso"
  )
)

# Create facet labels
df_coef_perds_norm_summary_filtered$facet_label <- with(
  df_coef_perds_norm_summary_filtered,
  paste("Coef. Block:", coef_type, "| p =", p)
)

# ==============================================================================
# GENERATE COEFFICIENT MSE PLOTS
# ==============================================================================

# Relative AMSE boxplot
pdf(
  file.path(figures_dir, paste0("normMSE-rho-", rho.choice, "-sigma-1.pdf"))
)
df_coef_perds_norm_summary_filtered %>%
  ggplot(aes(x = method, y = normamse)) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  ylab("Relative AMSE") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~facet_label, scales = "free_y")
dev.off()

# Log Relative AMSE boxplot
pdf(
  file.path(figures_dir, paste0("log-normMSE-rho-", rho.choice, "-sigma-1.pdf"))
)
df_coef_perds_norm_summary_filtered %>%
  ggplot(aes(x = method, y = normamse)) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  ylab("Relative AMSE") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~facet_label, scales = "free_y") +
  scale_y_log10()
dev.off()

cat("Summary complete. Figures saved to:", figures_dir, "\n")
