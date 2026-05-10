#' ============================================================================
#' Denti Simulation Model Selection Summary Plots
#' ============================================================================
#'
#' This script generates F1 score and AUPRC boxplots from the Denti simulation
#' study, combining results across multiple rho (correlation) levels.
#'
#' Prerequisites:
#'   Run 03-summarize-results.R for each rho value to generate
#'   the summary files: summary_rho_{rho*10}_sigma_1_hgn.RData
#'
#' Output:
#'   PDF boxplots in results/denti-simulation/figures/:
#'     - F1-plot-diff-rho.pdf: F1 score comparison
#'     - auprc-plot-diff-rho.pdf: AUPRC comparison
#'     - Power/Type I error table (printed via xtable)
#'
#' @author Anupreet Porwal
#' ============================================================================

rm(list = ls())

# ==============================================================================
# LOAD DEPENDENCIES
# ==============================================================================

library(tidyverse)
library(dplyr)
library(xtable)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Results directory
results_dir <- "results/denti-simulation"

# Output directory for figures
figures_dir <- file.path(results_dir, "figures")
if (!dir.exists(figures_dir)) {
  dir.create(figures_dir, recursive = TRUE)
}

# Correlation values to combine
# File naming uses rho*10: rho=0 -> 0, rho=0.5 -> 5, rho=0.9 -> 9
# Main paper uses rho = 0, 0.9; supplementary uses rho = 0.5
rho_values <- c(0, 0.5)  # Adjust as needed for your analysis

# ==============================================================================
# LOAD AND COMBINE RESULTS
# ==============================================================================

df_modsel_rho <- data.frame()
df_power_type1_rho <- data.frame()

for (rho in rho_values) {
  # Load summary file for this rho level
  # File naming: summary_rho_{rho*10}_sigma_1_hgn.RData
  summary_file <- file.path(results_dir, paste0("summary_rho_", rho * 10, "_sigma_1_hgn.RData"))

  if (!file.exists(summary_file)) {
    warning("Summary file not found: ", summary_file)
    next
  }

  load(summary_file)

  # Combine model selection and power/type I error summaries
  df_modsel_rho <- rbind(df_modsel_rho, df_modsel_perds_summary)
  df_power_type1_rho <- rbind(df_power_type1_rho, power_type_1_df)
}

# ==============================================================================
# POWER AND TYPE I ERROR TABLE
# ==============================================================================

# Reshape power/type I error data to wide format
df_power_type1_rho_wider <- df_power_type1_rho %>%
  pivot_wider(
    names_from = rho,
    values_from = c(power_1, power_10, Type1error_0),
    names_glue = "{.value}_rho_{rho}"
  )

# Extract column names
col_names <- colnames(df_power_type1_rho_wider)

# Separate columns based on rho value
rho_0_cols <- col_names[grep("rho_0$", col_names)]
rho_05_cols <- col_names[grep("rho_0.5$", col_names)]

# Combine columns with rho = 0 first, then rho = 0.5
new_col_order <- c(
  setdiff(col_names, c(rho_0_cols, rho_05_cols)),  # non-rho columns (e.g., p, method)
  rho_0_cols,   # columns for rho = 0
  rho_05_cols   # columns for rho = 0.5
)

# Reorder columns
df_power_type1_rho_wider <- df_power_type1_rho_wider[, new_col_order]

# Print LaTeX table
cat("\n=== Power and Type I Error Table ===\n")
print(xtable(df_power_type1_rho_wider[, -1], digits = 3), include.rownames = FALSE)

# ==============================================================================
# PREPARE DATA FOR PLOTTING
# ==============================================================================

# Filter out methods not needed for main plots
methods_to_exclude <- c(
  "Horseshoe-hs",
  "HSM-a-gam",
  "HSM-oracle",
  "DP-b-g-tau-1-hyper-g-n",
  "DP-b-g-tau-random-hyper-g-n"
)

df_modsel_rho <- df_modsel_rho %>%
  filter(!(method %in% methods_to_exclude))

# Display name mapping for plots
METHOD_DISPLAY_NAMES <- c(
  "BAS-g-hyper-g-n" = "g-prior",
  "different-g-tau-1-hyper-g-n" = "GL-g",
  "different-g-tau-random-hyper-g-n" = "GL-g (tau2/n~HC)",
  "DP-b-g-tau-1-alpha-jeffreys-hyper-g-n" = "DP block-g",
  "DP-b-g-tau-random-alpha-jeffreys-hyper-g-n" = "DP block-g (tau2/n~HC)",
  "Som2-g-hyper-g-n" = "Som et al. (K=2)",
  "Som3-g-hyper-g-n" = "Som et al. (K=3)",
  "adaptive-lasso-alasso" = "ALasso"
)

# Apply display names
for (old_name in names(METHOD_DISPLAY_NAMES)) {
  df_modsel_rho$method <- replace(
    df_modsel_rho$method,
    df_modsel_rho$method == old_name,
    METHOD_DISPLAY_NAMES[old_name]
  )
}

# Facet labels for plots
p.labs <- c("p=250", "p=500", "p=750")
names(p.labs) <- c("250", "500", "750")

rho.labs <- c("eta=0", "eta=0.5")
names(rho.labs) <- c("0", "0.5")

# Method ordering for consistent plot display
method_order <- c(
  "g-prior",
  "Som et al. (K=2)",
  "Som et al. (K=3)",
  "GL-g",
  "DP block-g",
  "ALasso"
)

# ==============================================================================
# GENERATE F1 SCORE BOXPLOT
# ==============================================================================

pdf(file.path(figures_dir, "F1-plot-diff-rho.pdf"))
df_modsel_rho %>%
  mutate(method = fct_relevel(method, method_order)) %>%
  ggplot(aes(x = method, y = F1)) +
  geom_boxplot() +
  theme_bw() +
  ylab("F1 score") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_grid(p ~ rho, scales = "free",
             labeller = labeller(p = p.labs, rho = rho.labs))
dev.off()

cat("Saved: F1-plot-diff-rho.pdf\n")

# ==============================================================================
# GENERATE AUPRC BOXPLOT
# ==============================================================================

pdf(file.path(figures_dir, "auprc-plot-diff-rho.pdf"))
df_modsel_rho %>%
  mutate(method = fct_relevel(method, method_order)) %>%
  ggplot(aes(x = method, y = auprc)) +
  geom_boxplot(outlier.shape = NA) +
  theme_bw() +
  ylab("AUPRC") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  facet_grid(p ~ rho, scales = "free",
             labeller = labeller(p = p.labs, rho = rho.labs))
dev.off()

cat("Saved: auprc-plot-diff-rho.pdf\n")

cat("Model selection summary plots saved to:", figures_dir, "\n")
