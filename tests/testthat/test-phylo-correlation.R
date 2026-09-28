test_that("Brownian correlation matches shared-path covariance", {
  skip_if_not_installed("ape")
  set.seed(1)
  tree <- ape::rtree(8)

  C <- compute_phylogenetic_correlation(tree)
  expected <- stats::cov2cor(ape::vcv.phylo(tree, model = "Brownian"))

  expect_equal(dim(C), c(8, 8))
  expect_equal(rownames(C), tree$tip.label)
  expect_equal(colnames(C), tree$tip.label)
  expect_equal(unname(diag(C)), rep(1, 8), tolerance = 1e-6)
  expect_equal(C, t(C), tolerance = 1e-8)
  expect_equal(unname(C), unname(expected), tolerance = 1e-7)
  expect_true(all(C >= -1e-8))
  expect_silent(chol(C))

  reversed <- rev(tree$tip.label)
  expect_equal(compute_phylogenetic_correlation(tree, reversed),
               C[reversed, reversed], tolerance = 1e-8)
  expect_equal(unname(pgl_borrowing_kernel(C, 0)), diag(8))
  expect_equal(unname(pgl_borrowing_kernel(C, 1)), unname(C))
})

test_that("compute_phylogenetic_correlation floors degenerate branch lengths", {
  skip_if_not_installed("ape")
  set.seed(2)
  tree <- ape::rtree(6)
  tree$edge.length[1] <- 0

  # with flooring (default), a zero-length branch is repaired and the
  # correlation matrix can still be built
  C <- compute_phylogenetic_correlation(tree)
  expect_equal(dim(C), c(6, 6))
  expect_silent(chol(C))
})

test_that("Brownian correlation requires an explicitly rooted tree", {
  skip_if_not_installed("ape")
  tree <- ape::rtree(6)
  expect_error(compute_phylogenetic_correlation(ape::unroot(tree)), "rooted")
})
