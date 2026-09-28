test_that("PGL and nested PIND produce centered coefficients and omega draws", {
  skip_if_not_installed("ape")
  set.seed(3)
  tree <- ape::rtree(4)
  features <- tree$tip.label
  y <- matrix(2 + stats::rpois(8 * 4, 3), 8, 4,
              dimnames = list(NULL, features))
  x <- matrix(rep(c(0, 1), 4), 8, 1,
              dimnames = list(NULL, "group"))
  R_phylo <- compute_phylogenetic_correlation(tree)

  fit <- pgl_fit(y, x, R_phylo, n_iter = 40, thin = 2, seed = 7)
  expect_equal(dim(fit$beta), c(4, 1, 10))
  expect_equal(dim(fit$omega), c(10, 1))
  expect_lt(max(abs(vapply(seq_len(10), function(i)
    sum(fit$beta[, 1, i]), numeric(1)))), 1e-8)
  expect_true(all(fit$omega > 0 & fit$omega < 1))
  expect_equal(nrow(pgl_summary(fit, "group")), 4)
  expect_equal(rownames(pgl_contrast(fit, c(group = 1))), features)

  pind <- pgl_fit(y, x, R_phylo, estimate_omega = FALSE, omega_init = 0,
                  n_iter = 40, thin = 2, seed = 7)
  expect_true(all(pind$omega == 0))
  expect_lt(max(abs(vapply(seq_len(10), function(i)
    sum(pind$beta[, 1, i]), numeric(1)))), 1e-8)
})

test_that("fit rejects incompatible support and input tree labels", {
  skip_if_not_installed("ape")
  tree <- ape::rtree(4)
  y <- matrix(2, 5, 4, dimnames = list(NULL, tree$tip.label))
  x <- matrix(1, 5, 1)
  R_phylo <- compute_phylogenetic_correlation(tree)
  eta <- (y > 0) * 1
  eta[1, 1] <- 0

  expect_error(pgl_fit(y, x, R_phylo, eta = eta, n_iter = 10),
               "positive count")
  dimnames(R_phylo) <- list(paste0("bad", 1:4), paste0("bad", 1:4))
  expect_error(pgl_fit(y, x, R_phylo, n_iter = 10), "missing taxa")
})

test_that("columns of one exposure share a borrowing weight", {
  skip_if_not_installed("ape")
  tree <- ape::rtree(4)
  y <- matrix(3, 6, 4, dimnames = list(NULL, tree$tip.label))
  x <- cbind(level_b = c(0, 1, 0, 1, 0, 1),
             level_c = c(0, 0, 1, 0, 0, 1))
  fit <- pgl_fit(y, x, compute_phylogenetic_correlation(tree),
                 omega_group = c("treatment", "treatment"),
                 n_iter = 20, thin = 2, seed = 2)
  expect_equal(dim(fit$omega), c(5, 1))
  expect_equal(colnames(fit$omega), "treatment")
  expect_equal(unname(fit$omega_group), c("treatment", "treatment"))
  expect_lt(max(abs(apply(fit$beta, c(2, 3), sum))), 1e-8)
})
