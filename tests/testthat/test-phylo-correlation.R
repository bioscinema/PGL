test_that("compute_phylogenetic_correlation returns a valid correlation matrix", {
  skip_if_not_installed("ape")
  set.seed(1)
  tree <- ape::rtree(8)

  C <- compute_phylogenetic_correlation(tree)

  expect_equal(dim(C), c(8, 8))
  expect_equal(rownames(C), tree$tip.label)
  expect_equal(colnames(C), tree$tip.label)
  expect_equal(unname(diag(C)), rep(1, 8), tolerance = 1e-6)
  expect_equal(C, t(C), tolerance = 1e-8)
  # must be usable with chol() downstream in pgl_fit()
  expect_silent(chol(C))
})

test_that("compute_phylogenetic_correlation floors degenerate branch lengths", {
  skip_if_not_installed("ape")
  set.seed(2)
  tree <- ape::rtree(6)
  tree$edge.length[1] <- 0

  # with flooring (default), a zero-length branch is repaired and the
  # correlation matrix can still be built
  C <- compute_phylogenetic_correlation(tree, check = TRUE)
  expect_equal(dim(C), c(6, 6))
  expect_silent(chol(C))
})
