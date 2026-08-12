# Posterior-sample-based variable selection, generalizing the three
# ad hoc selection rules used in real_data_analysis.R:
#   - equi-tailed (central) credible interval excluding zero
#   - highest posterior density (HPD) credible interval excluding zero
#   - "scaled neighborhood" / ROPE-style rule based on the posterior
#     probability mass within +/- posterior SD of zero

#' Coerce posterior draws to a feature x draw matrix
#' @keywords internal
#' @noRd
.pgl_as_draw_matrix <- function(draws) {
  if (is.matrix(draws)) return(draws)
  if (is.vector(draws)) return(matrix(draws, nrow = 1))
  stop(
    "`beta_draws` must be a K x n_draws matrix (features x posterior draws), ",
    "e.g. fit$beta[, \"x1\", ] or the output of pgl_contrast()."
  )
}

#' Highest posterior density interval for a single vector of draws
#' @keywords internal
#' @noRd
.pgl_hpd_interval <- function(x, level = 0.95) {
  x <- sort(as.numeric(x))
  n <- length(x)
  n_in_interval <- max(1, min(n, floor(level * n)))
  n_candidates <- n - n_in_interval
  if (n_candidates <= 0) {
    return(c(lower = x[1], upper = x[n]))
  }
  widths <- x[(n_in_interval + 1):n] - x[seq_len(n_candidates)]
  best <- which.min(widths)
  c(lower = x[best], upper = x[best + n_in_interval])
}

#' Variable selection from posterior samples of regression coefficients
#'
#' Selects features ("signals") from MCMC posterior draws of a
#' coefficient (or linear contrast of coefficients, see [pgl_contrast()])
#' using one of three rules:
#' \describe{
#'   \item{`"equitailed"`}{feature selected if the central (equi-tailed)
#'     `level` credible interval excludes zero}
#'   \item{`"hpd"`}{feature selected if the `level` highest posterior
#'     density (HPD) credible interval excludes zero}
#'   \item{`"scaled_neighborhood"`}{feature selected if the posterior
#'     probability that `|beta|` falls within `n_sd` posterior standard
#'     deviations of zero is at most `rope_threshold` (default: selected
#'     when that "in-neighborhood" probability is `<= 0.5`)}
#' }
#'
#' @param beta_draws a K x n_draws matrix of posterior draws (features x
#'   draws), e.g. `fit$beta[, "x1", ]` from [pgl_fit()], or the output of
#'   [pgl_contrast()]. A plain numeric vector is treated as a single
#'   feature.
#' @param method selection rule: `"equitailed"`, `"hpd"`, or
#'   `"scaled_neighborhood"` (partial matching allowed).
#' @param level credible level used for `"equitailed"` and `"hpd"` (default
#'   `0.95`, i.e. `alpha = 0.05`).
#' @param n_sd number of posterior standard deviations defining the
#'   "neighborhood of zero" for `"scaled_neighborhood"` (default `1`).
#' @param rope_threshold probability threshold for `"scaled_neighborhood"`:
#'   a feature is selected when its posterior probability of lying within
#'   the neighborhood of zero is `<= rope_threshold` (default `0.5`).
#' @param feature_names optional character vector of feature names; if
#'   `NULL`, uses `rownames(beta_draws)` or generic names.
#'
#' @return a data frame with one row per feature, class
#'   `"pgl_selection"`, containing `feature`, `posterior_mean`,
#'   `posterior_sd`, method-specific columns (`lower`/`upper` for
#'   `"equitailed"`/`"hpd"`, or `prob_in_neighborhood` for
#'   `"scaled_neighborhood"`), `selected` (logical), and `direction`
#'   (`"positive"`, `"negative"`, or `"none"`).
#'
#' @examples
#' \dontrun{
#' fit <- pgl_fit(y, x, C = C)
#' select_variables(fit$beta[, "x1", ], method = "equitailed", level = 0.80)
#' select_variables(fit$beta[, "x1", ], method = "hpd", level = 0.95)
#' select_variables(fit$beta[, "x1", ], method = "scaled_neighborhood")
#'
#' # for a contrast of multiple coefficients:
#' draws <- pgl_contrast(fit, c(tcdd = 1, tcdd_female = 0.5))
#' select_variables(draws, method = "hpd")
#' }
#' @export
select_variables <- function(beta_draws,
                              method = c("equitailed", "hpd", "scaled_neighborhood"),
                              level = 0.95,
                              n_sd = 1,
                              rope_threshold = 0.5,
                              feature_names = NULL) {
  method <- match.arg(method)
  draws <- .pgl_as_draw_matrix(beta_draws)

  if (is.null(feature_names)) feature_names <- rownames(draws)
  if (is.null(feature_names)) feature_names <- paste0("feature", seq_len(nrow(draws)))

  post_mean <- rowMeans(draws)
  post_sd <- apply(draws, 1, stats::sd)

  if (method %in% c("equitailed", "hpd")) {
    if (level <= 0 || level >= 1) stop("`level` must be in (0, 1).")
    alpha <- 1 - level
    if (method == "equitailed") {
      lower <- apply(draws, 1, stats::quantile, probs = alpha / 2, names = FALSE)
      upper <- apply(draws, 1, stats::quantile, probs = 1 - alpha / 2, names = FALSE)
    } else {
      hpd <- t(apply(draws, 1, .pgl_hpd_interval, level = level))
      lower <- hpd[, "lower"]
      upper <- hpd[, "upper"]
    }
    selected <- (lower > 0) | (upper < 0)
    direction <- ifelse(!selected, "none", ifelse(post_mean > 0, "positive", "negative"))
    out <- data.frame(
      feature = feature_names,
      posterior_mean = post_mean,
      posterior_sd = post_sd,
      lower = lower,
      upper = upper,
      selected = selected,
      direction = direction,
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  } else {
    if (n_sd <= 0) stop("`n_sd` must be positive.")
    if (rope_threshold <= 0 || rope_threshold >= 1) stop("`rope_threshold` must be in (0, 1).")
    prob_in_neighborhood <- vapply(seq_len(nrow(draws)), function(k) {
      mean(abs(draws[k, ]) <= n_sd * post_sd[k])
    }, numeric(1))
    selected <- prob_in_neighborhood <= rope_threshold
    direction <- ifelse(!selected, "none", ifelse(post_mean > 0, "positive", "negative"))
    out <- data.frame(
      feature = feature_names,
      posterior_mean = post_mean,
      posterior_sd = post_sd,
      prob_in_neighborhood = prob_in_neighborhood,
      selected = selected,
      direction = direction,
      row.names = NULL,
      stringsAsFactors = FALSE
    )
  }

  attr(out, "method") <- method
  attr(out, "level") <- if (method %in% c("equitailed", "hpd")) level else NA_real_
  class(out) <- c("pgl_selection", class(out))
  out
}

#' @export
#' @noRd
print.pgl_selection <- function(x, ...) {
  method <- attr(x, "method")
  cat("PGL variable selection (method =", method, ")\n")
  cat("  Features:", nrow(x), " Selected:", sum(x$selected), "\n")
  NextMethod()
}
