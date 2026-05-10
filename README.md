# Dirichlet Process Mixtures of Block g-Priors

Code for reproducing the results in:

> Porwal, A. and Rodriguez, A. (2024). "Dirichlet process mixtures of block g priors
> for model selection and prediction in linear models." *arXiv:2411.00471*

## Dependencies

Install the following R packages before running any scripts:

```r
install.packages(c(
  # Core algorithm dependencies
  "mvtnorm",          # Multivariate normal distribution
  "invgamma",         # Inverse gamma distribution
  "truncnorm",        # Truncated normal distribution
  "extraDistr",       # Additional distributions
  "WoodburyMatrix",   # Efficient matrix operations
  "dirichletprocess", # Dirichlet process utilities

  # Comparison methods
  "BAS",              # Bayesian Adaptive Sampling for g-priors
  "horseshoe",        # Horseshoe prior implementation
  "bayesreg",         # Bayesian regularized regression
  "glmnet",           # Lasso/elastic net
  "ncvreg",           # SCAD/MCP penalties

  # Data manipulation and plotting
  "tidyverse",        # Data manipulation
  "dplyr",            # Data manipulation
  "ggplot2",          # Plotting
  "gridExtra",        # Arranging plots
  "cowplot",          # Combining plots
  "reshape2",         # Data reshaping

  # Summary and output
  "PRROC",            # Precision-recall curves
  "xtable",           # LaTeX tables
  "gss"               # Ozone dataset
))
```

## Repository Structure

The code is organized by paper section for easy navigation:

```
.
├── R/
│   └── DP-mix-block-g-prior.R                  # Core algorithm: Blockg.lm() function
│
├── section6.1-lindley-paradox/                 # Conditional Lindley Paradox (Section 6.1)
│   ├── 01-run-gprior-baseline.R                # Standard g-prior baseline (Figure 1a)
│   ├── 02-run-dpbg-simulation.R                # DP-mix-block-g simulation (Figure 1b)
│   └── 03-plot-results.R                       # Generate comparison plots
│
├── section6.2-simulation/                      # Simulation Study (Section 6.2)
│   ├── 01-generate-datasets.R                  # Generate simulated datasets
│   ├── 02-run-methods.R                        # Run all methods on simulated data
│   ├── 03-summarize-results.R                  # Compute summary statistics
│   ├── 04-plot-model-selection.R               # F1 and AUPRC plots (Figure 2)
│   ├── 05-plot-prediction.R                    # Prediction metric plots
│   └── 06-plot-cluster-heatmaps.R              # Cluster vs model size heatmaps
│
├── section7-ozone/                             # Real Data Analysis (Section 7)
│   ├── 01-run-variable-selection.R             # Variable selection on ozone data
│   ├── 02-run-prediction-cv.R                  # Prediction with cross-validation
│   ├── 03-summarize-variable-selection.R       # Summarize variable selection results
│   └── 04-summarize-prediction.R               # Summarize prediction results
│
├── figures/
│   └── 01-prior-density-scatter.R              # Prior density scatter plots (Figure S1)
│
├── data/                                       # Data directory (created by scripts)
│   └── denti-simulation/                       # Simulated datasets
│
└── results/                                    # Output directory (created by scripts)
    ├── denti-simulation/                       # Simulation study results
    │   └── figures/                            # Generated figures
    └── real-data/                              # Ozone analysis results
```

## Reproducing Results

All scripts should be run from the repository root directory.

### 1. Conditional Lindley Paradox (Section 6.1, Figure 1)

The standard g-prior exhibits the conditional Lindley paradox: as one coefficient
grows large, evidence for other (truly non-zero) coefficients decreases.

```bash
# Step 1: Run g-prior baseline (generates Figure 1a)
Rscript section6.1-lindley-paradox/01-run-gprior-baseline.R

# Step 2: Run DP-mix-block-g across 100 replicates (HPC recommended)
# Arguments: <replicate_number> <method> <prior> <rho>
for i in {1..100}; do
  Rscript section6.1-lindley-paradox/02-run-dpbg-simulation.R $i DP-b-g-tau-1-alpha-jeffreys hyper-g-n 0
done

# Step 3: Generate comparison plots (Figure 1b)
Rscript section6.1-lindley-paradox/03-plot-results.R
```

**Output:** `results/lindley-paradox/` and `results/cond-lindley-paradox/graphics/`

### 2. Simulation Study (Section 6.2, Figures 2-3, Tables 1-2)

Following Denti et al. (2023), we compare methods across scenarios with varying
numbers of predictors (p = 250, 500, 750) and correlation structures (rho = 0, 0.5, 0.9).

```bash
# Step 1: Generate 100 datasets for each rho level
Rscript section6.2-simulation/01-generate-datasets.R

# Step 2: Run methods on simulated data (HPC recommended - 1000 jobs total)
# Arguments: <job_id> <method> <prior> <results_dir>
# Job IDs: 1-100 (rho=0), 501-600 (rho=0.5), 901-1000 (rho=0.9)
#
# Methods: DP-b-g-tau-1-alpha-jeffreys, BAS-g, different-g-tau-1,
#          Som2-g, Som3-g, Horseshoe, adaptive-lasso, HSM
#
# Example for one method:
for job_id in {1..100}; do
  Rscript section6.2-simulation/02-run-methods.R $job_id DP-b-g-tau-1-alpha-jeffreys hyper-g-n results/denti-simulation/
done

# Step 3: Summarize results (set rho.choice in script: 0, 0.5, or 0.9)
Rscript section6.2-simulation/03-summarize-results.R

# Step 4: Generate model selection plots (Figure 2)
Rscript section6.2-simulation/04-plot-model-selection.R

# Step 5: Generate prediction plots
Rscript section6.2-simulation/05-plot-prediction.R

# Step 6: Generate cluster heatmaps (optional)
Rscript section6.2-simulation/06-plot-cluster-heatmaps.R
```

**Output:** `results/denti-simulation/figures/`
- `F1-plot-diff-rho.pdf` - F1 score comparison
- `auprc-plot-diff-rho.pdf` - AUPRC comparison
- `amse-plot-diff-rho.pdf` - Prediction MSE comparison

### 3. Real Data Analysis (Section 7, Figure 4, Table 3)

Variable selection and prediction on the ozone dataset from Miller (2001).

```bash
# Variable Selection
# ------------------

# Step 1: Run methods on ozone data
# Arguments: <method> <prior> <results_dir>
# Methods: DP-b-g-tau-1-alpha-jeffreys, BAS-g, different-g-tau-1,
#          Horseshoe, adaptive-lasso
Rscript section7-ozone/01-run-variable-selection.R DP-b-g-tau-1-alpha-jeffreys hyper-g-n results/real-data/varsel/
Rscript section7-ozone/01-run-variable-selection.R BAS-g hyper-g-n results/real-data/varsel/

# Step 2: Summarize variable selection results
Rscript section7-ozone/03-summarize-variable-selection.R

# Prediction with Cross-Validation
# ---------------------------------

# Step 1: Run prediction with 100 random train/test splits
# Arguments: <method> <prior> <cv_fold> <results_dir> <train_fraction>
for cv in {1..100}; do
  Rscript section7-ozone/02-run-prediction-cv.R DP-b-g-tau-1-alpha-jeffreys hyper-g-n $cv results/real-data/pred/ozone/ 0.8
done

# Step 2: Summarize prediction results
Rscript section7-ozone/04-summarize-prediction.R
```

**Output:** `results/real-data/`
- Variable selection: coefficient estimates, credible intervals, PIPs
- Prediction: MSE, coverage, interval width, model size boxplots

### 4. Prior Density Plots (Supplementary Figure S1)

```bash
Rscript figures/01-prior-density-scatter.R
```

**Output:** `results/figures/density_scatter_*.pdf`

## Main Algorithm

The core function `Blockg.lm()` in `R/DP-mix-block-g-prior.R` implements MCMC sampling
for the DP-mix-block-g prior. Key arguments:

```r
Blockg.lm(
  X,                          # Design matrix (n x p)
  Y,                          # Response vector (n x 1)
  hyper.prior = "hyper-g-n",  # Prior on g: "hyper-g-n", "hyper-g", "beta-prime"
  adaptive = TRUE,            # Use DP clustering (TRUE) or fixed groups (FALSE)
  grp_idx = NULL,             # Pre-specified grouping (if adaptive = FALSE)
  nmc = 5000,                 # MCMC iterations after burn-in
  burn = 5000,                # Burn-in iterations
  thinning = 5,               # Thinning interval
  a_BNP_prior = "Jeffreys",   # Prior on DP concentration: "Jeffreys" or "Gamma"
  tau2.fixed = TRUE,          # Fix tau^2 = 1/n (TRUE) or sample (FALSE)
  model.prior = "beta-binomial"  # Model space prior
)
```

**Returns:** A list containing:
- `BetaSamples`: Posterior samples of regression coefficients
- `GammaSamples`: Posterior samples of inclusion indicators
- `gSamples`: Posterior samples of shrinkage parameters
- `clusterSamples`: Posterior samples of cluster assignments
- `aBNPSamples`: Posterior samples of DP concentration parameter
- `logBF21`: Log Bayes factors for model comparisons

## Methods Compared

| Method | Description | Reference |
|--------|-------------|-----------|
| `DP-b-g-tau-1-alpha-jeffreys` | DP-mix-block-g (proposed) | This paper |
| `BAS-g` | Standard g-prior via BAS | Liang et al. (2008) |
| `different-g-tau-1` | GL-g prior (separate g per coefficient) | This paper |
| `Som2-g`, `Som3-g` | Semi-orthogonal block g-prior | Som et al. (2014) |
| `Horseshoe` | Horseshoe prior | Carvalho et al. (2010) |
| `HSM` | Horseshoe mixture | Denti et al. (2023) |
| `adaptive-lasso` | Adaptive LASSO | Zou (2006) |

## Contact

Anupreet Porwal - porwalanupreet@gmail.com
