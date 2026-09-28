# PGL

Phylogeny-guided global-local shrinkage for microbiome feature selection.

PGL fits an observed-support multinomial logit-normal model to a sample-by-feature count matrix. A Brownian correlation from a supplied **rooted** phylogeny enters the prior on standardized latent exposure effects. An exposure-specific weight \(\omega\) learns how much of that correlation to use. Global and local log-Cauchy scales permit sparse, heterogeneous effects, and an exact zero-sum projection gives every retained feature a coefficient.

A coefficient is a **conditional log-ratio slope relative to the mean over retained features**. The model conditions on the observed support; it does not estimate changes in prevalence or absolute abundance. Changing the feature filter changes the coefficient reference.

## Installation

~~~r
# install.packages("remotes")
remotes::install_github("bioscinema/PGL")
~~~

Installing from source requires a C++11 toolchain and the RcppArmadillo package.

## Basic use

~~~r
library(PGL)
library(ape)

set.seed(1)
tree <- rtree(6)                    # supply a rooted tree for your own data
feature_names <- tree$tip.label
y <- matrix(rpois(20 * 6, 5), 20, 6,
            dimnames = list(NULL, feature_names))
x <- matrix(rbinom(20, 1, 0.5), 20, 1,
            dimnames = list(NULL, "exposure"))

R_phylo <- compute_phylogenetic_correlation(tree, feature_names)
fit <- pgl_fit(y, x, R_phylo, n_iter = 2000, thin = 5, seed = 1)

# One row per retained feature, using 95% equal-tailed credible intervals
pgl_summary(fit, "exposure")

# Nested phylogeny-independent model: only omega changes
fit_ind <- pgl_fit(y, x, R_phylo, estimate_omega = FALSE,
                   omega_init = 0, n_iter = 2000, thin = 5, seed = 1)

# Other posterior selection rules remain available
select_variables(fit$beta[, "exposure", ], method = "hpd")
~~~

For a categorical exposure, put all non-reference indicators in x and give them the same omega_group label. They receive separate coefficient vectors and scales but share one borrowing weight. The pgl_contrast() function combines their posterior coefficient draws.

The default support matrix is eta = (y > 0) * 1. It gates only the multinomial likelihood; the Gaussian latent layer remains defined for all retained features. Supply the tree's tip labels in the order of colnames(y), or let pgl_fit() reorder a named correlation matrix. The compute_phylogenetic_correlation() function floors invalid or very short branch lengths before computing Brownian covariance. Root placement can change the resulting correlation and should be considered part of upstream tree preparation.

## Main functions

| Function | Purpose |
| --- | --- |
| check_zero_branch_lengths() | Diagnose invalid tree edges |
| compute_phylogenetic_correlation() | Brownian correlation for retained tips |
| pgl_borrowing_kernel() | Evaluate \((1-\omega)I+\omega R_{\rm phylo}\) |
| pgl_fit() | Fit adaptive PGL or nested PIND |
| pgl_summary() | Summarize one exposure's posterior effects |
| pgl_contrast() | Form a posterior linear contrast |
| select_variables() | Apply interval or scaled-neighborhood selection |

The package follows the model used in the manuscript *Phylogeny-Guided Global-Local Shrinkage for Microbiome Feature Selection*. Posterior selection by credible-interval exclusion is an operational rule, not a formal false-discovery-rate guarantee.

## License

MIT © Zhilan Xu
