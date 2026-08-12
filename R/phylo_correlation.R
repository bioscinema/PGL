# Phylogenetic correlation matrix construction, generalized from the
# analysis-specific make_phylogenetic_correlation() in analysis_common.R
# and the inline computation in real_data_analysis.R.

#' Build a weighted adjacency matrix from a phylogenetic tree
#'
#' Internal helper: constructs the (tips + internal nodes) x (tips +
#' internal nodes) adjacency matrix with edge weights equal to branch
#' lengths, as used by [compute_phylogenetic_correlation()].
#'
#' @param tree an object of class `"phylo"`
#' @return a symmetric square numeric matrix with `dimnames` given by tip
#'   labels followed by `Node1, Node2, ...` for internal nodes
#' @keywords internal
#' @noRd
.pgl_build_adjacency_matrix <- function(tree) {
  n_node <- max(tree$edge)
  node_names <- c(tree$tip.label, paste0("Node", seq_len(n_node - length(tree$tip.label))))
  A <- matrix(0, n_node, n_node, dimnames = list(node_names, node_names))
  for (i in seq_len(nrow(tree$edge))) {
    parent <- tree$edge[i, 1]
    child <- tree$edge[i, 2]
    edge_length <- tree$edge.length[i]
    A[parent, child] <- edge_length
    A[child, parent] <- edge_length
  }
  A
}

#' Compute a phylogenetic correlation matrix among tree tips
#'
#' Builds the prior correlation matrix among leaves (features, e.g.
#' OTUs/taxa) of a phylogenetic tree, used as `C` in [pgl_fit()]. The
#' construction: (1) build the weighted adjacency matrix of the tree
#' (tips + internal nodes) with edge weights equal to branch lengths, (2)
#' form the normalized graph Laplacian, (3) take its Moore-Penrose
#' pseudoinverse, (4) restrict to the tip x tip submatrix and rescale to a
#' correlation matrix (unit diagonal), and (5) project to the nearest valid
#' correlation matrix for numerical stability.
#'
#' @param tree an object of class `"phylo"` with branch lengths
#'   (`tree$edge.length`)
#' @param check logical; if `TRUE` (default), branch lengths that are
#'   non-positive or non-finite are floored to
#'   `floor_factor * min(positive branch length)` before building the
#'   correlation matrix (avoids singularities from zero-length branches; see
#'   [check_zero_branch_lengths()] to inspect these first)
#' @param floor_factor multiplier used to compute the flooring value when
#'   `check = TRUE` (default `1e-3`)
#' @param jitter numeric nugget added to the diagonal before projecting to
#'   the nearest correlation matrix, for numerical stability (default
#'   `1e-8`)
#'
#' @return a K x K numeric correlation matrix (K = number of tips), with
#'   `dimnames` set to `tree$tip.label` on both margins
#'
#' @examples
#' \dontrun{
#' chk <- check_zero_branch_lengths(tree)
#' if (!chk$ok) message("tree has degenerate branch lengths; flooring them")
#' C <- compute_phylogenetic_correlation(tree)
#' fit <- pgl_fit(y, x, C = C)
#' }
#' @export
compute_phylogenetic_correlation <- function(tree, check = TRUE,
                                              floor_factor = 1e-3,
                                              jitter = 1e-8) {
  if (!inherits(tree, "phylo")) {
    stop("`tree` must be an object of class 'phylo'.")
  }
  if (is.null(tree$edge.length)) {
    stop("The phylogenetic tree has no branch lengths.")
  }

  if (check) {
    positive <- tree$edge.length[is.finite(tree$edge.length) & tree$edge.length > 0]
    if (!length(positive)) {
      stop("The phylogenetic tree has no positive branch lengths.")
    }
    floor_length <- min(positive) * floor_factor
    bad <- !is.finite(tree$edge.length) | tree$edge.length < floor_length
    tree$edge.length[bad] <- floor_length
  }

  A <- .pgl_build_adjacency_matrix(tree)
  degree <- rowSums(A)
  if (any(degree <= 0)) {
    stop(
      "The tree graph contains an isolated node (zero total branch length ",
      "touching it). Run check_zero_branch_lengths() and/or set check = TRUE."
    )
  }
  D_inv_sqrt <- diag(1 / sqrt(degree))
  L_norm <- diag(nrow(A)) - D_inv_sqrt %*% A %*% D_inv_sqrt

  L_plus <- MASS::ginv(L_norm)
  dimnames(L_plus) <- dimnames(A)

  C <- L_plus[tree$tip.label, tree$tip.label, drop = FALSE]
  scale_diag <- diag(1 / sqrt(diag(C)))
  C <- scale_diag %*% C %*% scale_diag
  dimnames(C) <- list(tree$tip.label, tree$tip.label)

  # small nugget for numerical stability before projecting to nearest
  # correlation matrix
  C <- C + jitter * diag(nrow(C))

  if (requireNamespace("Matrix", quietly = TRUE)) {
    C <- as.matrix(Matrix::nearPD(
      C, corr = TRUE, keepDiag = TRUE, maxit = 1000, eig.tol = 1e-8
    )$mat)
    dimnames(C) <- list(tree$tip.label, tree$tip.label)
  } else {
    ok <- tryCatch({ chol(C); TRUE }, error = function(e) FALSE)
    if (!ok) {
      warning(
        "Package 'Matrix' is not installed and C is not positive definite; ",
        "returning the un-projected matrix. Install 'Matrix' for a robust ",
        "nearest-correlation-matrix projection (chol(C) may fail downstream)."
      )
    }
  }
  C
}
