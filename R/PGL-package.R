#' PGL: Phylogeny-Guided Global-Local Shrinkage for Microbiome Regression
#'
#' Bayesian sparse regression for microbiome feature tables (e.g. OTU/ASV
#' count tables) that uses a phylogenetic tree to structure a global-local
#' (horseshoe-type) shrinkage prior on regression coefficients across
#' features. Provides utilities to check a phylogenetic tree for degenerate
#' branch lengths ([check_zero_branch_lengths()]), build the phylogenetic
#' prior correlation matrix among features
#' ([compute_phylogenetic_correlation()]), fit the model via an adaptive
#' Metropolis-within-Gibbs MCMC sampler implemented in RcppArmadillo
#' ([pgl_fit()]), and perform posterior-sample-based variable selection
#' ([select_variables()]).
#'
#' @keywords internal
#' @useDynLib PGL, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
