# Diagnostic check for zero-length / invalid branch lengths in a
# phylogenetic tree, ported from the interactive checks in
# real_data_analysis.R.

#' Check a phylogenetic tree for zero-length or invalid branch lengths
#'
#' Zero, negative, or non-finite branch lengths break the graph-Laplacian
#' construction used by [compute_phylogenetic_correlation()] (isolated or
#' degenerate nodes, singular degree matrix, etc.), so it is useful to
#' inspect a tree before fitting. This mirrors the "Check for zero-branch
#' lengths in phylogenetic tree" diagnostic used during exploratory
#' analysis.
#'
#' @param tree an object of class `"phylo"` (e.g. from [ape::read.tree()] or
#'   `phyloseq::phy_tree()`)
#' @param near_zero_tol branch lengths in `(0, near_zero_tol)` are flagged
#'   separately as "near zero" (default `1e-10`)
#'
#' @return an object of class `"pgl_branch_check"` (a list) with elements:
#'   \describe{
#'     \item{n_tips, n_internal_nodes, n_branches}{basic tree counts}
#'     \item{branch_length_summary}{`summary()` of `tree$edge.length`}
#'     \item{n_zero, n_near_zero, n_negative, n_nonfinite}{counts of
#'       problematic branches}
#'     \item{zero_edges}{data frame of edge index / parent / child / length
#'       for exactly-zero-length branches}
#'     \item{has_zero_branch_lengths}{logical, `TRUE` if any branch length is
#'       exactly zero}
#'     \item{ok}{logical, `TRUE` if there are no zero, negative, or
#'       non-finite branch lengths}
#'   }
#' @examples
#' \dontrun{
#' chk <- check_zero_branch_lengths(phy_tree(physeq_filtered))
#' chk
#' chk$zero_edges
#' }
#' @export
check_zero_branch_lengths <- function(tree, near_zero_tol = 1e-10) {
  if (!inherits(tree, "phylo")) {
    stop("`tree` must be an object of class 'phylo'.")
  }
  branch_lengths <- tree$edge.length
  if (is.null(branch_lengths)) {
    stop("The tree has no branch lengths (edge.length is NULL).")
  }

  n_tips <- length(tree$tip.label)
  n_internal_nodes <- tree$Nnode
  n_branches <- length(branch_lengths)

  zero_idx <- which(branch_lengths == 0)
  near_zero_idx <- which(branch_lengths > 0 & branch_lengths < near_zero_tol)
  negative_idx <- which(branch_lengths < 0)
  nonfinite_idx <- which(!is.finite(branch_lengths))

  zero_edges <- if (length(zero_idx)) {
    data.frame(
      edge_index = zero_idx,
      parent_node = tree$edge[zero_idx, 1],
      child_node = tree$edge[zero_idx, 2],
      length = branch_lengths[zero_idx]
    )
  } else {
    data.frame(
      edge_index = integer(0), parent_node = integer(0),
      child_node = integer(0), length = numeric(0)
    )
  }

  result <- list(
    n_tips = n_tips,
    n_internal_nodes = n_internal_nodes,
    n_branches = n_branches,
    branch_length_summary = summary(branch_lengths),
    n_zero = length(zero_idx),
    n_near_zero = length(near_zero_idx),
    n_negative = length(negative_idx),
    n_nonfinite = length(nonfinite_idx),
    zero_edges = zero_edges,
    has_zero_branch_lengths = length(zero_idx) > 0,
    ok = length(zero_idx) == 0 && length(negative_idx) == 0 && length(nonfinite_idx) == 0
  )
  class(result) <- "pgl_branch_check"
  result
}

#' @export
#' @noRd
print.pgl_branch_check <- function(x, ...) {
  cat("Phylogenetic tree branch-length check\n")
  cat("  Tips:", x$n_tips, " Internal nodes:", x$n_internal_nodes,
      " Branches:", x$n_branches, "\n")
  cat("  Zero-length branches:  ", x$n_zero, "\n")
  cat("  Near-zero branches:    ", x$n_near_zero, "\n")
  cat("  Negative branches:     ", x$n_negative, "\n")
  cat("  Non-finite branches:   ", x$n_nonfinite, "\n")
  if (x$n_zero > 0) {
    cat("\nZero-length branch locations:\n")
    print(x$zero_edges)
  }
  cat(if (x$ok) {
    "\nOK: no zero/negative/non-finite branch lengths.\n"
  } else {
    "\nWARNING: issues found in branch lengths (see above); consider flooring\nthem before calling compute_phylogenetic_correlation().\n"
  })
  invisible(x)
}
