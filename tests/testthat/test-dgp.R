test_that("model-based generator supplies centered effects and Brownian correlation", {
  sim <- generate_microbiome_data(
    N = 12, K = 10, p = 1, d = 1, depth = 500,
    presence_prob = 0.5, sparsity_level = 0.3, seed = 11
  )
  expect_true(ape::is.rooted(sim$tree))
  expect_equal(sim$C,
               compute_phylogenetic_correlation(sim$tree, colnames(sim$y)),
               tolerance = 1e-8)
  expect_lt(max(abs(colSums(sim$truth$beta))), 1e-10)
  expect_equal(colnames(sim$y), sim$tree$tip.label)
  expect_true(all(sim$y[sim$eta == 0] == 0))
  expect_true(all(rowSums(sim$y) == 500))
})
