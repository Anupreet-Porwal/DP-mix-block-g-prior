#' ============================================================================
#' Real Data Variable Selection Summary (Ozone Dataset)
#' ============================================================================
#'
#' This script summarizes variable selection results from the ozone dataset,
#' computing average credible interval widths and median probability model sizes.
#'
#' Prerequisites:
#'   Run 01-run-variable-selection.R to generate result files
#'
#' Output:
#'   Summary statistics printed to console
#'
#' @author Anupreet Porwal
#' ============================================================================

rm(list = ls())

# ==============================================================================
# LOAD DEPENDENCIES
# ==============================================================================

library(tidyverse)
library(dplyr)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

# Results directory
results_dir <- "results/real-data/varsel"

# Dataset to summarize
data.name <- "ozone"

# Methods to compare
method.names <- c(
  "BAS-g",
  "different-g-tau-1",
  "DP-b-g-tau-1-alpha-jeffreys"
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

# ==============================================================================
# LOAD AND PROCESS RESULTS
# ==============================================================================

setwd(results_dir)

confint.all.mod <- data.frame()
df_post_a0 <- data.frame()

for (i in 1:length(method.names)) {
  # Find result file for this method
  pattern <- paste(method.names[i], "-", data.name, sep = "")
  result_files <- list.files(pattern = pattern)

  if (length(result_files) == 0) {
    warning("No result file found for: ", pattern)
    next
  }

  load(result_files[1])

  # Extract DP concentration parameter posterior for DP methods
  if (method.names[i] %in% c(
    "DP-b-g-tau-1-hyper-g",
    "DP-b-g-tau-random-hyper-g",
    "DP-b-g-tau-1-a-gam-hyper-g",
    "DP-b-g-tau-random-a-gam-hyper-g"
  )) {
    df_temp <- data.frame(
      method = method.names[i],
      mean = mean(res$mod.obj$aBNPSamples),
      median = median(res$mod.obj$aBNPSamples),
      lowerCI = quantile(res$mod.obj$aBNPSamples, 0.025),
      upperCI = quantile(res$mod.obj$aBNPSamples, 0.975)
    )
    df_post_a0 <- rbind(df_post_a0, df_temp)
  }

  # Process credible intervals
  res$confint.res <- as.data.frame(res$confint.res)
  res$confint.res <- res$confint.res %>%
    mutate(
      method = method.names[i],
      width = upper - lower
    )

  confint.all.mod <- rbind(confint.all.mod, res$confint.res)
}

# ==============================================================================
# COMPUTE SUMMARY STATISTICS
# ==============================================================================

summary_stats <- confint.all.mod %>%
  group_by(method) %>%
  summarise(
    awidth = mean(width, na.rm = TRUE),
    mpmmodsize = sum(pip > 0.5)
  )

cat("\n=== Variable Selection Summary for", data.name, "===\n\n")
print(summary_stats)

# Print DP concentration parameter summary if available
if (nrow(df_post_a0) > 0) {
  cat("\n=== DP Concentration Parameter Posterior ===\n\n")
  print(df_post_a0)
}
