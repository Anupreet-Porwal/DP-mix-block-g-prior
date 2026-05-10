#' ============================================================================
#' Denti Simulation Summary Plots - Prediction Metrics
#' ============================================================================
#'
#' This script generates boxplots comparing prediction performance metrics
#' across different methods for the Denti et al. simulation study.
#'
#' Metrics visualized:
#'   - Relative Prediction MSE (normalized by oracle)
#'   - Relative Prediction Mean Interval Score (MIS)
#'
#' Prerequisites:
#'   Run denti-exercise-summary-100-datasets-rho.R to generate summary RData files
#'
#' Output:
#'   PDF boxplots in results/denti-simulation/figures/
#'
#' @author Anupreet Porwal
#' ============================================================================

# ==============================================================================
# LOAD DEPENDENCIES
# ==============================================================================

library(tidyverse)
library(dplyr)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

results_dir <- "results/denti-simulation"
figures_dir <- file.path(results_dir, "figures")

if (!dir.exists(figures_dir)) {
  dir.create(figures_dir, recursive = TRUE)
}

# Correlation values to include (main paper uses rho = 0, 0.9)
# Change to c(0, 0.5) or c(0.5, 0.9) for supplementary plots
rho_values <- c(0, 0.9)

# ==============================================================================
# LOAD AND COMBINE RESULTS
# ==============================================================================

df_pred_rho <- data.frame()

for (rho in rho_values) {
  # File naming uses rho*10: rho=0 -> 0, rho=0.5 -> 5, rho=0.9 -> 9
  summary_file <- file.path(results_dir, paste0("summary_rho_", rho * 10, "_sigma_1_hgn.RData"))
  if (file.exists(summary_file)) {
    load(summary_file)
    df_pred_rho <- rbind(df_pred_rho, df_pred_perds_norm_summary_filtered)
  } else {
    warning("Summary file not found: ", summary_file)
  }
}

# ==============================================================================
# PREPARE DATA FOR PLOTTING
# ==============================================================================

# Facet labels
p.labs <- c("p=250", "p=500", "p=750")
names(p.labs) <- c("250", "500", "750")

rho.labs <- c("rho=0", "rho=0.9")
names(rho.labs) <- c("0", "0.9")

# Create combined facet label
df_pred_rho$p_rho <- paste("p=", df_pred_rho$p, ", eta=", df_pred_rho$rho, sep = "")

# Method ordering for plots
method_order <- c(
  "Som et al. (K=2)",
  "Som et al. (K=3)",
  "GL-g",
  "DP block-g",
  "Horseshoe",
  "HSM",
  "ALasso"
)

# ==============================================================================
# GENERATE PLOTS
# ==============================================================================

# ------------------------------------------------------------------------------
# Relative Prediction MSE
# ------------------------------------------------------------------------------
pdf(file.path(figures_dir, "relative-pmse-plot-diff-rho.pdf"))
df_pred_rho %>%
  mutate(method = fct_relevel(method, method_order)) %>%
  ggplot(aes(x = method, y = normamse)) +
  geom_boxplot() +
  theme_bw() +
  ylab("Relative Prediction MSE") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~p_rho, scales = "free_y", ncol = 2)
dev.off()

# ------------------------------------------------------------------------------
# Log-scale Relative Prediction MSE
# ------------------------------------------------------------------------------
pdf(file.path(figures_dir, "log-relative-pmse-plot-diff-rho.pdf"))
df_pred_rho %>%
  mutate(method = fct_relevel(method, method_order)) %>%
  ggplot(aes(x = method, y = normamse)) +
  geom_boxplot() +
  theme_bw() +
  ylab("Relative Prediction MSE") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~p_rho, scales = "free_y", ncol = 2) +
  scale_y_log10()
dev.off()

# ------------------------------------------------------------------------------
# Relative Prediction Mean Interval Score
# ------------------------------------------------------------------------------
pdf(file.path(figures_dir, "relative-pmis-plot-diff-rho.pdf"))
df_pred_rho %>%
  mutate(method = fct_relevel(method, method_order)) %>%
  ggplot(aes(x = method, y = normamis)) +
  geom_boxplot() +
  theme_bw() +
  ylab("Relative Prediction mean interval score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_wrap(~p_rho, scales = "free_y", ncol = 2)
dev.off()

cat("Prediction summary plots saved to:", figures_dir, "\n")
