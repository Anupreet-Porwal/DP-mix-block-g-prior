#' ============================================================================
#' Denti Simulation: Model Size vs Number of Clusters Heatmaps
#' ============================================================================
#'
#' This script generates heatmaps showing the joint distribution of model size
#' and number of DP clusters from the Denti simulation results.
#'
#' Output:
#'   PDF heatmaps with marginal distributions for selected datasets
#'   in results/denti-simulation/figures/
#'
#' Prerequisites:
#'   Run denti-exercise-diff-rho.R to generate result files
#'
#' @author Anupreet Porwal
#' ============================================================================

# ==============================================================================
# LOAD DEPENDENCIES
# ==============================================================================

library(tidyverse)
library(cowplot)

# ==============================================================================
# CONFIGURATION
# ==============================================================================

results_dir <- "results/denti-simulation/rho"
figures_dir <- "results/denti-simulation/figures"

if (!dir.exists(figures_dir)) {
  dir.create(figures_dir, recursive = TRUE)
}

# Dataset indices to visualize
dataset_no <- c(9, 31, 63, 81)

# Number of predictors
p_values <- c(250, 500, 750)

# ==============================================================================
# GENERATE HEATMAPS
# ==============================================================================

# Rho value for analysis (0, 0.5, or 0.9)
rho_value <- 0

for (ds in dataset_no) {
  # Load results for this dataset
  # File naming: rho-{rho*10+1} so rho=0 -> rho-1, rho=0.5 -> rho-6, rho=0.9 -> rho-10
  result_file <- file.path(
    results_dir,
    paste0("DP-b-g-tau-1-hyper-g-rho-", rho_value * 10 + 1, "-Dataset-", ds, ".rda")
  )

  if (!file.exists(result_file)) {
    warning("Result file not found: ", result_file)
    next
  }

  load(result_file)

  for (p in p_values) {
    # Extract model object for this p
    if (p == 250) {
      mod_p <- res$mod.obj[[1]]
    } else if (p == 500) {
      mod_p <- res$mod.obj[[2]]
    } else if (p == 750) {
      mod_p <- res$mod.obj[[3]]
    }

    # Create data frame of model size and number of clusters
    df_modsize_ncluster <- cbind(rowSums(mod_p$GammaSamples), mod_p$ncluster)
    colnames(df_modsize_ncluster) <- c("modsize", "ncluster")
    df_modsize_ncluster <- as.data.frame(df_modsize_ncluster)

    # Create contingency table
    df_table <- as.data.frame(table(df_modsize_ncluster$modsize, df_modsize_ncluster$ncluster))
    colnames(df_table) <- c("modsize", "ncluster", "Count")

    # Calculate relative frequency
    df_table$RelativeFreq <- df_table$Count / sum(df_table$Count)

    # Calculate marginal relative frequencies
    modsize_marginal <- df_table %>%
      group_by(modsize) %>%
      summarise(RelativeFreq = sum(RelativeFreq))

    ncluster_marginal <- df_table %>%
      group_by(ncluster) %>%
      summarise(RelativeFreq = sum(RelativeFreq))

    # Get min and max values for color scale
    min_val <- min(df_table$RelativeFreq)
    max_val <- max(df_table$RelativeFreq)

    # --------------------------------------------------------------------------
    # Create heatmap (main plot)
    # --------------------------------------------------------------------------
    heatmap_plot <- ggplot(df_table, aes(x = modsize, y = ncluster, fill = RelativeFreq)) +
      geom_tile(color = "white") +
      scale_fill_gradientn(
        colors = c("white", "blue"),
        values = scales::rescale(c(min_val, (min_val + max_val) / 2, max_val)),
        limits = c(min_val, max_val),
        breaks = c(min_val, (min_val + max_val) / 2, max_val),
        labels = c(
          sprintf("%.2f", min_val),
          sprintf("%.2f", (min_val + max_val) / 2),
          sprintf("%.2f", max_val)
        )
      ) +
      labs(x = "Model size", y = "Number of clusters") +
      theme_minimal() +
      theme(
        legend.position = "none",
        axis.text.x = element_text(angle = 45)
      )

    # --------------------------------------------------------------------------
    # Marginal histogram for model size (top)
    # --------------------------------------------------------------------------
    modsize_hist <- ggplot(modsize_marginal, aes(x = modsize, y = RelativeFreq)) +
      geom_bar(stat = "identity", fill = "grey", color = "white") +
      theme_minimal() +
      labs(x = NULL, y = NULL) +
      theme(
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank(),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45)
      )

    # --------------------------------------------------------------------------
    # Marginal histogram for number of clusters (right)
    # --------------------------------------------------------------------------
    ncluster_hist <- ggplot(ncluster_marginal, aes(x = ncluster, y = RelativeFreq)) +
      geom_bar(stat = "identity", fill = "grey", color = "white") +
      coord_flip() +
      labs(x = NULL, y = NULL) +
      theme_minimal() +
      theme(
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid = element_blank()
      )

    # --------------------------------------------------------------------------
    # Extract legend
    # --------------------------------------------------------------------------
    legend <- get_legend(
      heatmap_plot +
        scale_fill_gradientn(
          colors = c("white", "blue"),
          values = scales::rescale(c(min_val, (min_val + max_val) / 2, max_val)),
          limits = c(min_val, max_val),
          breaks = c(min_val, (min_val + max_val) / 2, max_val),
          labels = c(
            sprintf("%.2f", min_val),
            sprintf("%.2f", (min_val + max_val) / 2),
            sprintf("%.2f", max_val)
          )
        ) +
        theme(legend.position = "bottom", legend.title = element_blank())
    )

    # --------------------------------------------------------------------------
    # Combine plots
    # --------------------------------------------------------------------------
    combined_plot <- plot_grid(
      modsize_hist, NULL,
      heatmap_plot, ncluster_hist,
      nrow = 2, ncol = 2,
      rel_heights = c(0.2, 1),
      rel_widths = c(1, 0.2),
      align = "hv"
    )

    final_plot <- plot_grid(
      combined_plot, legend,
      ncol = 1, rel_heights = c(1, 0.1)
    )

    # Save plot
    output_file <- file.path(
      figures_dir,
      paste0("modsize-ncluster-dist-p-", p, "-Dataset-", ds, ".pdf")
    )

    pdf(output_file)
    print(final_plot)
    dev.off()

    cat("Saved:", output_file, "\n")
  }
}

cat("Model size vs cluster heatmaps saved to:", figures_dir, "\n")
