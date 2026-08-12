# PGL

**P**hylogeny-**G**uided **G**lobal-**L**ocal shrinkage for microbiome regression.

PGL is a Bayesian sparse regression model for microbiome feature tables
(e.g. OTU/ASV count tables) that uses a phylogenetic tree to structure a
global-local (horseshoe-type) shrinkage prior on regression coefficients
across features. Closely related features on the tree are encouraged to
share similar effect sizes, which improves power to detect real signal
relative to a phylogeny-independent (PIND) model.

## Installation

```r
# install.packages("remotes")
remotes::install_github("bioscinema/PGL")
```

PGL links to `RcppArmadillo`, so a working C++ toolchain is required
(Rtools on Windows, Xcode command line tools on macOS, `build-essential`
on Linux).

## Usage

```r
library(PGL)
library(ape)

# 1. Check a phylogenetic tree for degenerate branch lengths
chk <- check_zero_branch_lengths(tree)
chk

# 2. Build the phylogenetic prior correlation matrix among features
C <- compute_phylogenetic_correlation(tree)

# 3. Fit the model
#    y: samples x features count matrix (columns matching tree$tip.label)
#    x: samples x covariates matrix of covariates of interest
fit <- pgl_fit(y, x, C = C, n_iter = 20000, thin = 5, seed = 1)

# phylogeny-independent (PIND) comparison model:
fit_ind <- pgl_fit(y, x, C = diag(ncol(y)), n_iter = 20000, thin = 5, seed = 1)

# 4. Variable selection from the posterior draws of a coefficient
select_variables(fit$beta[, "x1", ], method = "equitailed", level = 0.95)
select_variables(fit$beta[, "x1", ], method = "hpd", level = 0.95)
select_variables(fit$beta[, "x1", ], method = "scaled_neighborhood")

# for a linear contrast of multiple coefficients (e.g. an interaction model):
draws <- pgl_contrast(fit, c(treat = 1, treat_female = 0.5))
select_variables(draws, method = "hpd")
```

## Core functions

| Function | Purpose |
| --- | --- |
| `check_zero_branch_lengths()` | Diagnose zero-length / negative / non-finite branch lengths in a `phylo` tree |
| `compute_phylogenetic_correlation()` | Build the feature x feature phylogenetic prior correlation matrix from a tree |
| `pgl_fit()` | Fit the PGL / PIND model via adaptive Metropolis-within-Gibbs MCMC |
| `pgl_contrast()` | Extract posterior draws for a linear contrast of coefficients |
| `select_variables()` | Posterior-based variable selection (equi-tailed CI, HPD CI, or scaled-neighborhood) |
| `pgl_mcmc_run()` / `pgl_mcmc_step()` | Lower-level access to the sampler |

## License

MIT © Zhilan Xu
