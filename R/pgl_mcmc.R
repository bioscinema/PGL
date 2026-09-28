#' Default priors for the PGL model
#'
#' The default log-Cauchy scale is one for both global and local scales,
#' matching the manuscript analyses. Each borrowing weight has a uniform
#' Beta(1, 1) prior.
#' @param sigma_s0 Half-normal prior scale for sample residual SDs.
#' @param gamma_sd Normal prior SD for nuisance coefficients.
#' @param tau_logcauchy_scale,lambda_logcauchy_scale Cauchy scale on the
#'   logarithm of the positive global or local scale.
#' @param omega_a,omega_b Beta prior shape parameters for borrowing weights.
#' @return A prior list for [pgl_fit()].
#' @export
pgl_default_prior <- function(sigma_s0 = 0.63, gamma_sd = 0.71,
                               tau_logcauchy_scale = 1,
                               lambda_logcauchy_scale = 1,
                               omega_a = 1, omega_b = 1) {
  list(
    sigma_halfnorm_s0 = sigma_s0,
    gamma_sd = gamma_sd,
    tau_logcauchy_scale = tau_logcauchy_scale,
    lambda_logcauchy_scale = lambda_logcauchy_scale,
    omega_a = omega_a,
    omega_b = omega_b
  )
}

#' Default proposal controls
#' @param s_u,s_tau,s_lambda,s_sigma,s_omega Initial random-walk proposal SDs.
#' @param use_gate Whether the observed support gates the multinomial likelihood.
#' @param update_omega Whether to update the borrowing weights.
#' @return A control list for [pgl_fit()].
#' @export
pgl_default_control <- function(s_u = 0.10, s_tau = 0.10,
                                 s_lambda = 0.10, s_sigma = 0.10,
                                 s_omega = 0.20, use_gate = TRUE,
                                 update_omega = TRUE) {
  list(
    s_u = s_u,
    s_tau = s_tau,
    s_lambda = s_lambda,
    s_sigma = s_sigma,
    s_omega = s_omega,
    use_gate = use_gate,
    update_omega = update_omega
  )
}

#' Default Robbins-Monro adaptation
#' @param target Target acceptance rate.
#' @param a,b,kappa Gain schedule parameters.
#' @param clamp Bounds on log proposal SDs.
#' @param adapt_fraction Fraction of iterations used for adaptation.
#' @return An adaptation list for [pgl_fit()].
#' @export
pgl_default_adapt <- function(target = 0.40, a = 1, b = 10,
                               kappa = 0.75,
                               clamp = c(log(1e-4), log(10)),
                               adapt_fraction = 0.5) {
  list(
    target_u = target,
    target_tau = target,
    target_lambda = target,
    target_sigma = target,
    target_omega = target,
    a = a,
    b = b,
    kappa = kappa,
    clamp = clamp,
    adapt_fraction = adapt_fraction
  )
}

#' Construct an initial sampler state
#' @param n Number of samples.
#' @param K Number of retained features.
#' @param p Number of exposure columns.
#' @param d Number of nuisance columns.
#' @param n_omega Number of borrowing-weight groups.
#' @param omega_init Initial borrowing weight, recycled across groups.
#' @param sigma_init Initial sample residual SD.
#' @param u_sd Initial latent log-abundance SD.
#' @param seed Optional RNG seed.
#' @return A sampler state list.
#' @export
pgl_init_state <- function(n, K, p, d, n_omega,
                               omega_init = 0.5, sigma_init = 0.5,
                               u_sd = 0.25, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  omega_init <- rep_len(omega_init, n_omega)
  list(
    u = matrix(stats::rnorm(n * K, sd = u_sd), n, K),
    beta = matrix(0, K, p),
    latent_effect = matrix(0, K, p),
    lambda = matrix(1, K, p),
    tau = rep(0.1, p),
    gamma = matrix(0, K, d),
    sigma = rep(sigma_init, n),
    omega = omega_init
  )
}

.pgl_validate_inputs <- function(y, x, z, eta, R_phylo) {
  if (ncol(y) < 2L || nrow(y) < 1L || ncol(x) < 1L) {
    stop("y must contain at least two features and x at least one exposure.")
  }
  if (!is.numeric(y) || any(!is.finite(y)) || any(y < 0)) {
    stop("y must be a finite non-negative numeric count matrix.")
  }
  if (any(abs(y - round(y)) > 1e-8)) stop("y must contain counts, not fractions.")
  if (nrow(x) != nrow(y) || nrow(z) != nrow(y) ||
      !all(dim(eta) == dim(y))) {
    stop("y, x, z, and eta have incompatible dimensions.")
  }
  if (any(!is.finite(x)) || any(!is.finite(z))) {
    stop("x and z must contain only finite numeric values.")
  }
  if (any(!is.finite(eta)) || any(!eta %in% c(0, 1))) {
    stop("eta must be a binary matrix with no missing values.")
  }
  if (nrow(R_phylo) != ncol(y) || ncol(R_phylo) != ncol(y)) {
    stop("R_phylo must be K by K, where K = ncol(y).")
  }
  if (any(rowSums(eta > 0.5) == 0)) {
    stop("Every sample must have at least one present feature in eta.")
  }
  if (any(y[eta <= 0.5] > 0)) {
    stop("A positive count cannot occur where eta is zero.")
  }
  if (any(rowSums(y) <= 0)) stop("Every sample must have positive total count.")
  invisible(TRUE)
}

#' Fit phylogeny-guided global--local shrinkage (PGL)
#'
#' For each exposure column, the feature effects are exactly centered:
#' `beta_j = P (tau_j * lambda_j * latent_j)`, where `P = I - 11'/K` and
#' `latent_j` has correlation `(1-omega_g)I + omega_g R_phylo`.
#' A coefficient is a conditional log-ratio slope relative to the mean over
#' retained features. Columns of one categorical exposure can share `omega_g`
#' through `omega_group`. Setting `estimate_omega = FALSE, omega_init = 0`
#' fits the nested phylogeny-independent model (PIND).
#'
#' @param y n by K count matrix
#' @param x n by p exposure design matrix; include all non-reference dummies
#'   simultaneously for a categorical exposure
#' @param R_phylo K by K Brownian phylogenetic correlation from
#'   [compute_phylogenetic_correlation()]. Its tip names must match the count
#'   columns when both have names.
#' @param z optional nuisance design; defaults to an intercept
#' @param eta optional binary observed-support matrix; defaults to `y > 0`.
#'   It gates only the multinomial likelihood. The Gaussian latent layer
#'   includes all K coordinates.
#' @param omega_group length-p labels. Columns with the same label share omega
#' @param estimate_omega if FALSE, omega is held at omega_init; omega_init=0
#'   is the centered PIND nested model
#' @param omega_init scalar or one value per omega group
#' @param n_iter,thin,burn_in MCMC controls
#' @param prior,control,adapt optional overrides of defaults
#' @param seed random seed
#' @return A `pgl_fit` object containing post-warm-up `beta`, `tau`, and
#'   `omega` draws, sampler diagnostics, the stabilized tree correlation,
#'   and run settings.
#' @export
pgl_fit <- function(y, x, R_phylo, z = NULL, eta = NULL,
                     omega_group = NULL, estimate_omega = TRUE,
                     omega_init = 0.5,
                     n_iter = 20000, thin = 5, burn_in = 0.5,
                     prior = NULL, control = NULL, adapt = NULL,
                     seed = NULL) {
  y <- as.matrix(y)
  x <- as.matrix(x)
  if (!is.numeric(y) || !is.numeric(x)) stop("y and x must be numeric matrices.")
  storage.mode(y) <- storage.mode(x) <- "double"
  n <- nrow(y)
  K <- ncol(y)
  p <- ncol(x)
  if (p < 1L) stop("x must contain at least one exposure column.")
  if (anyDuplicated(colnames(y))) stop("y feature names must be unique.")
  if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(p))
  if (is.null(colnames(y))) colnames(y) <- paste0("taxon", seq_len(K))

  if (is.null(z)) {
    z <- matrix(1, n, 1L, dimnames = list(rownames(y), "(Intercept)"))
  } else {
    z <- as.matrix(z)
  }
  if (!is.numeric(z)) stop("z must be a numeric matrix.")
  storage.mode(z) <- "double"
  if (is.null(eta)) eta <- (y > 0) * 1
  eta <- as.matrix(eta)
  if (!is.numeric(eta)) stop("eta must be a numeric binary matrix.")
  storage.mode(eta) <- "double"

  R_phylo <- as.matrix(R_phylo)
  if (!is.null(rownames(R_phylo)) && !is.null(colnames(R_phylo))) {
    missing <- setdiff(colnames(y), rownames(R_phylo))
    if (length(missing)) {
      stop("R_phylo is missing taxa: ", paste(missing, collapse = ", "))
    }
    R_phylo <- R_phylo[colnames(y), colnames(y), drop = FALSE]
  }
  if (!is.null(rownames(R_phylo)) &&
      !identical(rownames(R_phylo), colnames(R_phylo))) {
    stop("R_phylo row and column names must agree.")
  }
  R_phylo <- .pgl_stabilize_correlation(R_phylo)
  .pgl_validate_inputs(y, x, z, eta, R_phylo)

  if (is.null(omega_group)) omega_group <- seq_len(p)
  if (length(omega_group) != p || anyNA(omega_group)) {
    stop("omega_group must contain one non-missing label per column of x.")
  }
  group_labels <- unique(as.character(omega_group))
  group_index <- match(as.character(omega_group), group_labels)
  n_omega <- length(group_labels)
  if (!length(omega_init) || !length(omega_init) %in% c(1L, n_omega)) {
    stop("omega_init must be scalar or have one value per omega group.")
  }
  omega_init <- rep_len(as.numeric(omega_init), n_omega)
  if (any(!is.finite(omega_init)) || any(omega_init < 0 | omega_init > 1)) {
    stop("omega_init values must lie in [0,1].")
  }
  if (isTRUE(estimate_omega)) {
    omega_init <- pmin(1 - 1e-6, pmax(1e-6, omega_init))
  }

  prior <- utils::modifyList(pgl_default_prior(), prior %||% list())
  control <- utils::modifyList(pgl_default_control(), control %||% list())
  control$update_omega <- isTRUE(estimate_omega)
  adapt <- utils::modifyList(pgl_default_adapt(), adapt %||% list())
  if (length(n_iter) != 1L || !is.finite(n_iter) || n_iter < 1 ||
      n_iter != as.integer(n_iter) || length(thin) != 1L ||
      !is.finite(thin) || thin < 1 || thin != as.integer(thin) || thin > n_iter) {
    stop("n_iter and thin must be positive integers, with thin <= n_iter.")
  }
  if (length(burn_in) != 1L || !is.finite(burn_in) || burn_in < 0) {
    stop("burn_in must be non-negative and finite.")
  }
  if (length(adapt$adapt_fraction) != 1L ||
      !is.finite(adapt$adapt_fraction) || adapt$adapt_fraction < 0 ||
      adapt$adapt_fraction > 1) {
    stop("adapt_fraction must lie in [0, 1].")
  }
  adapt$adapt_n <- as.integer(floor(
    n_iter * (adapt$adapt_fraction %||% 0.5)
  ))
  adapt$adapt_n <- max(0L, min(as.integer(n_iter), adapt$adapt_n))

  decomposition <- eigen(R_phylo, symmetric = TRUE)
  data <- list(
    x = x,
    z = z,
    eta = eta,
    y = y,
    phylo_eigenvectors = decomposition$vectors,
    phylo_eigenvalues = decomposition$values,
    omega_group = as.integer(group_index - 1L),
    projection = .pgl_projection(K)
  )
  initial_state <- pgl_init_state(
    n, K, p, ncol(z), n_omega,
    omega_init = omega_init,
    seed = seed
  )

  if (!is.null(seed)) set.seed(seed)
  raw <- pgl_mcmc_run_cpp(
    as.integer(n_iter), as.integer(thin), initial_state,
    data, prior, control, adapt
  )

  n_stored <- length(raw$chain)
  n_burn <- if (burn_in < 1) floor(burn_in * n_stored) else as.integer(burn_in)
  if (n_burn < 0 || n_burn >= n_stored) {
    stop("burn_in must retain at least one stored draw.")
  }
  kept <- raw$chain[(n_burn + 1L):n_stored]
  n_draws <- length(kept)
  beta <- array(
    unlist(lapply(kept, `[[`, "beta"), use.names = FALSE),
    dim = c(K, p, n_draws),
    dimnames = list(colnames(y), colnames(x), NULL)
  )
  tau <- matrix(
    unlist(lapply(kept, `[[`, "tau"), use.names = FALSE),
    nrow = n_draws, byrow = TRUE,
    dimnames = list(NULL, colnames(x))
  )
  omega <- matrix(
    unlist(lapply(kept, `[[`, "omega"), use.names = FALSE),
    nrow = n_draws, byrow = TRUE,
    dimnames = list(NULL, group_labels)
  )

  result <- list(
    beta = beta,
    tau = tau,
    omega = omega,
    omega_group = stats::setNames(group_labels[group_index], colnames(x)),
    R_phylo = R_phylo,
    acceptance = raw$acceptance,
    step_size = raw$step_size,
    final_state = raw$final_state,
    n_iter = n_iter,
    thin = thin,
    n_burn = n_burn,
    prior = prior,
    control = control,
    adapt = adapt
  )
  class(result) <- "pgl_fit"
  result
}

#' Run one sampler sweep
#' @param state Initial or current sampler state from [pgl_init_state()].
#' @param data Sampler data as assembled by [pgl_fit()].
#' @param prior,control Prior and proposal lists from the default helpers.
#' @return A list with the updated state and blockwise acceptance indicators.
#' @export
pgl_mcmc_step <- function(state, data, prior = pgl_default_prior(),
                          control = pgl_default_control()) {
  pgl_mcmc_step_cpp(state, data, prior, control)
}

#' Run the compiled sampler
#' @param n_iter Number of MCMC iterations.
#' @param thin Store every `thin`th draw.
#' @param init_state Initial state from [pgl_init_state()].
#' @param data Sampler data as assembled by [pgl_fit()].
#' @param prior,control,adapt Prior, proposal, and adaptation lists.
#' @return Raw chain, acceptance and step-size traces, and final state.
#' @export
pgl_mcmc_run <- function(n_iter, thin, init_state, data,
                          prior = pgl_default_prior(),
                          control = pgl_default_control(),
                          adapt = pgl_default_adapt()) {
  if (is.null(adapt$adapt_n)) {
    adapt$adapt_n <- as.integer(floor(n_iter * adapt$adapt_fraction))
  }
  pgl_mcmc_run_cpp(as.integer(n_iter), as.integer(thin), init_state,
                   data, prior, control, adapt)
}

#' Summarize one exposure's feature effects
#' @param fit A fitted object from [pgl_fit()].
#' @param exposure Exposure column name or index.
#' @param level Equal-tailed credible interval level.
#' @return A data frame with posterior locations, intervals, sign
#'   probabilities, and interval-based selections.
#' @export
pgl_summary <- function(fit, exposure = 1L, level = 0.95) {
  if (!inherits(fit, "pgl_fit")) stop("fit must be returned by pgl_fit().")
  if (is.character(exposure)) exposure <- match(exposure, dimnames(fit$beta)[[2]])
  if (length(exposure) != 1L || is.na(exposure) || exposure < 1L ||
      exposure > dim(fit$beta)[2]) stop("Unknown exposure.")
  if (length(level) != 1L || !is.finite(level) || level <= 0 || level >= 1) {
    stop("level must lie in (0, 1).")
  }
  draws <- fit$beta[, exposure, , drop = FALSE]
  draws <- matrix(draws, nrow = dim(fit$beta)[1],
                  dimnames = list(dimnames(fit$beta)[[1]], NULL))
  alpha <- (1 - level) / 2
  data.frame(
    feature = rownames(draws),
    mean = rowMeans(draws),
    median = apply(draws, 1L, stats::median),
    lower = apply(draws, 1L, stats::quantile, probs = alpha),
    upper = apply(draws, 1L, stats::quantile, probs = 1 - alpha),
    prob_positive = rowMeans(draws > 0),
    selected = apply(draws, 1L, function(value) {
      interval <- stats::quantile(value, c(alpha, 1 - alpha))
      interval[1L] > 0 || interval[2L] < 0
    }),
    row.names = NULL
  )
}

#' Posterior draws for a linear contrast of exposure columns
#' @param fit A fitted object from [pgl_fit()].
#' @param weights Named numeric vector with names matching exposure columns.
#' @return A feature-by-draw matrix of the requested contrast.
#' @export
pgl_contrast <- function(fit, weights) {
  if (!is.numeric(weights) || !length(weights) ||
      is.null(names(weights)) || anyNA(weights) || any(!is.finite(weights)) ||
      anyDuplicated(names(weights))) {
    stop("weights must be a nonempty, finite, uniquely named numeric vector.")
  }
  terms <- dimnames(fit$beta)[[2]]
  missing <- setdiff(names(weights), terms)
  if (length(missing)) stop("Unknown term(s): ", paste(missing, collapse = ", "))
  answer <- matrix(0, dim(fit$beta)[1], dim(fit$beta)[3],
                   dimnames = list(dimnames(fit$beta)[[1]], NULL))
  for (term in names(weights)) {
    term_draws <- matrix(fit$beta[, term, , drop = FALSE],
                         nrow = dim(fit$beta)[1])
    answer <- answer + weights[[term]] * term_draws
  }
  answer
}
