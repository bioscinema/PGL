#' PGL: Phylogeny-Guided Global-Local Shrinkage for Microbiome Feature Selection
#'
#' Fits an observed-support multinomial logit-normal model for microbiome
#' counts. A Brownian correlation from a supplied rooted phylogeny guides
#' global-local shrinkage of ASV-specific exposure effects. Borrowing is
#' learned through exposure-specific weights, and each coefficient vector
#' is projected to sum to zero. [pgl_fit()] also fits the nested PIND model
#' when borrowing weights are fixed at zero. The effect target is a
#' conditional log-ratio slope relative to the mean over retained features.
#' [compute_phylogenetic_correlation()] constructs the tree correlation;
#' [select_variables()] applies posterior selection rules.
#'
#' @keywords internal
#' @useDynLib PGL, .registration = TRUE
#' @importFrom Rcpp sourceCpp
"_PACKAGE"
