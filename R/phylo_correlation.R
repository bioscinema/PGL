#' Project feature effects onto the compositional contrast space
#'
#' @param K Number of retained features.
#' @return the K by K matrix I - 11'/K
#' @noRd
.pgl_projection <- function(K) {
  if (length(K) != 1L || !is.finite(K) || K < 2L || K != as.integer(K)) {
    stop("K must be an integer of at least two.")
  }
  diag(K) - matrix(1 / K, K, K)
}

#' Stabilize a candidate phylogenetic correlation matrix
#'
#' @param R square numeric matrix
#' @param eigen_floor smallest permitted eigenvalue
#' @return a symmetric positive-definite correlation matrix
#' @noRd
.pgl_stabilize_correlation <- function(R, eigen_floor = 1e-8) {
  R <- as.matrix(R)
  if (nrow(R) != ncol(R) || any(!is.finite(R))) {
    stop("R must be a finite square matrix.")
  }
  if (any(diag(R) <= 0)) stop("R must have a positive diagonal.")
  labels <- dimnames(R)
  R <- (R + t(R)) / 2
  R <- stats::cov2cor(R)

  decomposition <- eigen(R, symmetric = TRUE)
  values <- pmax(decomposition$values, eigen_floor)
  R <- tcrossprod(sweep(decomposition$vectors, 2L, sqrt(values), `*`))
  R <- stats::cov2cor((R + t(R)) / 2)

  minimum <- min(eigen(R, symmetric = TRUE, only.values = TRUE)$values)
  if (minimum < eigen_floor) {
    mixing <- (eigen_floor - minimum) / (1 - minimum)
    R <- (1 - mixing) * R + mixing * diag(nrow(R))
  }
  R <- (R + t(R)) / 2
  diag(R) <- 1
  dimnames(R) <- labels
  R
}

#' Brownian-motion phylogenetic correlation among tree tips
#'
#' Uses `ape::vcv.phylo(model = "Brownian")` on a supplied rooted tree.
#' Each covariance is the shared root-to-MRCA path length, standardized
#' to unit marginal variance. Small eigenvalue adjustments ensure positive
#' definiteness. Root placement is an upstream tree choice and can change
#' this correlation.
#'
#' @param tree A rooted `ape` phylo object with branch lengths.
#' @param feature_names Optional desired order/subset of tip labels.
#' @param floor_factor Floor for non-positive and non-finite branch lengths,
#'   relative to the smallest positive branch.
#' @param eigen_floor Numerical eigenvalue floor.
#' @return A feature-by-feature Brownian correlation matrix.
#' @export
compute_phylogenetic_correlation <- function(tree, feature_names = NULL,
                                   floor_factor = 1e-6,
                                   eigen_floor = 1e-8) {
  if (!requireNamespace("ape", quietly = TRUE)) {
    stop("Package 'ape' is required to construct phylogenetic correlation.")
  }
  if (!inherits(tree, "phylo")) stop("tree must inherit from 'phylo'.")
  if (is.null(tree$edge.length)) stop("tree must contain branch lengths.")
  if (!ape::is.rooted(tree)) stop("tree must be rooted before computing Brownian correlation.")
  if (anyDuplicated(tree$tip.label)) stop("tree tip labels must be unique.")
  if (length(floor_factor) != 1L || !is.finite(floor_factor) || floor_factor <= 0 ||
      length(eigen_floor) != 1L || !is.finite(eigen_floor) ||
      eigen_floor <= 0 || eigen_floor >= 1) {
    stop("floor_factor and eigen_floor must be valid positive scalars.")
  }

  positive <- tree$edge.length[is.finite(tree$edge.length) & tree$edge.length > 0]
  if (!length(positive)) stop("tree has no positive finite branch lengths.")
  floor_length <- min(positive) * floor_factor
  bad <- !is.finite(tree$edge.length) | tree$edge.length < floor_length
  tree$edge.length[bad] <- floor_length

  covariance <- ape::vcv.phylo(tree, model = "Brownian", corr = FALSE)
  if (!is.null(feature_names)) {
    if (!is.character(feature_names) || !length(feature_names) ||
        anyNA(feature_names) || anyDuplicated(feature_names)) {
      stop("feature_names must be a nonempty vector of unique tip labels.")
    }
    missing <- setdiff(feature_names, rownames(covariance))
    if (length(missing)) {
      stop("Tree is missing feature(s): ", paste(missing, collapse = ", "))
    }
    covariance <- covariance[feature_names, feature_names, drop = FALSE]
  }
  .pgl_stabilize_correlation(stats::cov2cor(covariance), eigen_floor)
}

#' Adaptive borrowing kernel
#'
#' @param R_phylo stabilized phylogenetic correlation matrix
#' @param omega borrowing strength in [0,1]
#' @return (1-omega)I + omega R_phylo
#' @export
pgl_borrowing_kernel <- function(R_phylo, omega) {
  if (length(omega) != 1L || !is.finite(omega) || omega < 0 || omega > 1) {
    stop("omega must be a finite scalar in [0,1].")
  }
  R_phylo <- as.matrix(R_phylo)
  if (!is.numeric(R_phylo) || nrow(R_phylo) != ncol(R_phylo) ||
      any(!is.finite(R_phylo))) stop("R_phylo must be a finite square matrix.")
  K <- (1 - omega) * diag(nrow(R_phylo)) + omega * R_phylo
  dimnames(K) <- dimnames(R_phylo)
  K
}
