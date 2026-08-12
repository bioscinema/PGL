test_that("check_zero_branch_lengths flags zero branches", {
  skip_if_not_installed("ape")
  tree <- ape::rtree(6)
  tree$edge.length[1] <- 0

  chk <- check_zero_branch_lengths(tree)
  expect_s3_class(chk, "pgl_branch_check")
  expect_equal(chk$n_zero, 1)
  expect_false(chk$ok)
  expect_true(chk$has_zero_branch_lengths)
  expect_equal(nrow(chk$zero_edges), 1)
})

test_that("check_zero_branch_lengths passes a clean tree", {
  skip_if_not_installed("ape")
  tree <- ape::rtree(6)

  chk <- check_zero_branch_lengths(tree)
  expect_equal(chk$n_zero, 0)
  expect_equal(chk$n_negative, 0)
  expect_true(chk$ok)
})

test_that("check_zero_branch_lengths validates input", {
  expect_error(check_zero_branch_lengths(1:5), "class 'phylo'")
})
