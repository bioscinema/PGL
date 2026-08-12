test_that("select_variables equitailed/hpd flag an obvious nonzero effect", {
  set.seed(1)
  draws <- rbind(
    stats::rnorm(2000, mean = 3, sd = 1),   # clearly positive
    stats::rnorm(2000, mean = 0, sd = 1)    # centered at zero
  )
  rownames(draws) <- c("feat_signal", "feat_null")

  eq <- select_variables(draws, method = "equitailed", level = 0.95)
  expect_s3_class(eq, "pgl_selection")
  expect_true(eq$selected[eq$feature == "feat_signal"])
  expect_false(eq$selected[eq$feature == "feat_null"])
  expect_equal(eq$direction[eq$feature == "feat_signal"], "positive")

  hp <- select_variables(draws, method = "hpd", level = 0.95)
  expect_true(hp$selected[hp$feature == "feat_signal"])
  expect_false(hp$selected[hp$feature == "feat_null"])
})

test_that("select_variables scaled_neighborhood flags an obvious nonzero effect", {
  set.seed(2)
  draws <- rbind(
    stats::rnorm(2000, mean = 5, sd = 1),
    stats::rnorm(2000, mean = 0, sd = 1)
  )
  rownames(draws) <- c("feat_signal", "feat_null")

  sn <- select_variables(draws, method = "scaled_neighborhood")
  expect_true(sn$selected[sn$feature == "feat_signal"])
  expect_false(sn$selected[sn$feature == "feat_null"])
})

test_that("select_variables validates inputs", {
  expect_error(select_variables(matrix(rnorm(10), 1), level = 1.5), "level")
  expect_error(select_variables(matrix(rnorm(10), 1), method = "scaled_neighborhood",
                                 rope_threshold = 1.5), "rope_threshold")
})
