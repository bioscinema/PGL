# R interface to the RcppArmadillo MCMC backend implemented in
# src/mcmc_step_logc.cpp. That file exports two functions, compiled and
# registered when the package is installed:
#   - mcmc_step_with_acc_cpp(): a single Metropolis-within-Gibbs sweep
#   - mcmc_run_cpp():           a full adaptive MCMC run
# The wrappers below provide default priors/control/adaptation settings,
# initial-value construction, and a high-level pgl_fit() that returns
# post-burn-in posterior draws ready for downstream summarisation and
# variable selection (see variable_selection.R).

#' Default prior hyperparameters for [pgl_fit()]
#'
#' @param log_scale log-Cauchy scale parameter shared by the local (lambda)
#'   and global (tau) shrinkage priors (default `pi`, matching the original
#'   analysis scripts).
#' @param sigma_s0 half-normal scale for the residual SD `sigma` (default
#'   0.63).
#' @param gamma_sd normal prior SD for adjustment-covariate coefficients
#'   `gamma` (default 0.71).
#' @return a list suitable for the `prior` argument of [pgl_fit()] /
#'   [pgl_mcmc_run()].
#' @export
pgl_default_prior <- function(log_scale = pi, sigma_s0 = 0.63, gamma_sd = 0.71) {
  list(
    sigma_halfnorm_s0 = sigma_s0,
    gamma_sd = gamma_sd,
    lambda_prior = list(name = "logcauchy", params = list(log_scale = log_scale)),
    tau_prior = list(name = "logcauchy", params = list(log_scale = log_scale))
  )
}

#' Default Metropolis proposal / control settings for [pgl_fit()]
#'
#' @param s_u,s_tau,s_lambda,s_sigma initial random-walk proposal SDs (on the
#'   log scale for tau/lambda/sigma) for the `u`, `tau`, `lambda`, and
#'   `sigma` blocks.
#' @param use_gate logical, whether to use the presence/absence gating matrix
#'   `eta` (`TRUE`, default) or treat all entries as observed (`FALSE`).
#' @return a list suitable for the `control` argument of [pgl_fit()] /
#'   [pgl_mcmc_run()].
#' @export
pgl_default_control <- function(s_u = 0.1, s_tau = 0.1, s_lambda = 0.1, s_sigma = 0.1,
                                 use_gate = TRUE) {
  list(s_u = s_u, s_tau = s_tau, s_lambda = s_lambda, s_sigma = s_sigma,
       use_gate = use_gate)
}

#' Default Robbins-Monro adaptation settings for [pgl_fit()]
#'
#' @param target target acceptance rate applied to all adapted blocks
#'   (default 0.4).
#' @param a,b,kappa Robbins-Monro step-size schedule parameters:
#'   `gamma_t = a / (b + t)^kappa`.
#' @param clamp length-2 vector giving the (log-scale) lower/upper bounds for
#'   the adapted proposal SDs.
#' @return a list suitable for the `adapt` argument of [pgl_fit()] /
#'   [pgl_mcmc_run()].
#' @export
pgl_default_adapt <- function(target = 0.4, a = 1.0, b = 10.0, kappa = 0.75,
                               clamp = c(log(1e-4), log(10))) {
  list(target_u = target, target_tau = target, target_lambda = target,
       target_sigma = target, a = a, b = b, kappa = kappa, clamp = clamp)
}

#' Construct an initial MCMC state
#'
#' @param n number of samples
#' @param K number of features (e.g. OTUs/taxa)
#' @param p number of covariates of interest (columns of `x`)
#' @param d number of adjustment covariates (columns of `z`)
#' @param sigma0 initial residual SD (default 0.5)
#' @param u_sd SD used to jitter the initial latent `u` matrix (default 0.5)
#' @param seed optional RNG seed
#' @return a list with elements `u`, `beta_tilde`, `lambda`, `tau`, `beta`,
#'   `gamma`, `sigma`, suitable as `init_state` for [pgl_mcmc_run()].
#' @export
pgl_init_state <- function(n, K, p, d, sigma0 = 0.5, u_sd = 0.5, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  list(
    u          = matrix(stats::rnorm(n * K, 0, u_sd), n, K),
    beta_tilde = matrix(0, K, p),
    lambda     = matrix(1, K, p),
    tau        = rep(0.1, p),
    beta       = matrix(0, K, p),
    gamma      = matrix(0, K, d),
    sigma      = rep(sigma0, n)
  )
}

#' Run a single MCMC update
#'
#' R interface to the compiled `mcmc_step_with_acc_cpp()` routine. Mainly
#' useful for debugging or step-by-step inspection of the sampler; for full
#' posterior inference use [pgl_mcmc_run()] or the high-level [pgl_fit()].
#'
#' @param state a list with elements `u`, `beta`, `beta_tilde`, `lambda`,
#'   `tau`, `gamma`, `sigma` (as produced by [pgl_init_state()])
#' @param data a list with elements `x`, `z`, `eta`, `C_inv`, `chol_C`, `y`
#' @param prior a prior list, see [pgl_default_prior()]
#' @param control a control list, see [pgl_default_control()]
#' @return a list with elements `state` (the updated state) and `acc`
#'   (per-parameter acceptance indicators for this step)
#' @export
pgl_mcmc_step <- function(state, data, prior = pgl_default_prior(),
                           control = pgl_default_control()) {
  tau_a <- prior$tau_prior$params$log_scale %||% prior$tau_prior$params$a %||% pi
  lam_a <- prior$lambda_prior$params$log_scale %||% prior$lambda_prior$params$a %||% pi
  mcmc_step_with_acc_cpp(
    state$u, state$beta, state$beta_tilde, state$lambda, state$tau,
    state$gamma, state$sigma,
    data$x, data$z, data$eta, data$C_inv, data$chol_C, data$y,
    prior$sigma_halfnorm_s0, prior$gamma_sd,
    control$s_u, control$s_tau, control$s_lambda, control$s_sigma,
    isTRUE(control$use_gate), tau_a, lam_a
  )
}

#' Run the full adaptive MCMC chain
#'
#' R interface to the compiled `mcmc_run_cpp()` routine.
#'
#' @param n_iter total number of MCMC iterations
#' @param thin thinning interval for stored draws
#' @param init_state initial state, see [pgl_init_state()]
#' @param data a list with elements `x`, `z`, `eta`, `C_inv`, `chol_C`, `y`
#' @param prior,control,adapt see [pgl_default_prior()],
#'   [pgl_default_control()], [pgl_default_adapt()]
#' @return a list with elements `chain` (list of stored `beta`/`tau` draws),
#'   `acc` (per-iteration acceptance rates), and `steps` (per-iteration
#'   adapted proposal SDs)
#' @export
pgl_mcmc_run <- function(n_iter, thin, init_state, data,
                          prior = pgl_default_prior(),
                          control = pgl_default_control(),
                          adapt = pgl_default_adapt()) {
  mcmc_run_cpp(n_iter, thin, init_state, data, prior, control, adapt)
}

#' Fit the PGL / PIND sparse phylogenetically-structured regression model
#'
#' High-level interface to the RcppArmadillo Metropolis-within-Gibbs sampler.
#' Builds default priors, control and adaptation settings and an initial
#' state, runs the sampler, and returns post-burn-in posterior draws of the
#' regression coefficients `beta` (and the global shrinkage parameters
#' `tau`).
#'
#' @param y n x K matrix of counts (samples x features), e.g. an OTU/ASV
#'   table with samples as rows and features as columns.
#' @param x n x p matrix (or data.frame coercible to one) of covariates of
#'   primary interest.
#' @param C K x K feature-by-feature correlation matrix, used as the prior
#'   correlation of the regression coefficients across features. Use
#'   [compute_phylogenetic_correlation()] for the phylogeny-aware (PGL)
#'   model, or `diag(ncol(y))` for the phylogeny-independent (PIND) model.
#' @param z optional n x d matrix of adjustment/nuisance covariates.
#'   Defaults to a single intercept column if `NULL`.
#' @param eta optional n x K presence/absence gating matrix; defaults to
#'   `(y > 0) * 1`.
#' @param n_iter total number of MCMC iterations (default 20000).
#' @param thin thinning interval for stored draws (default 5).
#' @param burn_in fraction in `(0, 1)` of stored draws discarded as burn-in,
#'   or an integer number of stored draws to discard (default `0.5`, i.e.
#'   the first half of the stored chain).
#' @param prior,control,adapt optional lists overriding the corresponding
#'   entries of [pgl_default_prior()], [pgl_default_control()],
#'   [pgl_default_adapt()].
#' @param seed optional integer RNG seed for reproducibility.
#'
#' @return An object of class `"pgl_fit"`, a list with elements:
#'   \describe{
#'     \item{beta}{K x p x n_draws array of post-burn-in posterior draws of
#'       the regression coefficients (feature x covariate x draw)}
#'     \item{tau}{n_draws x p matrix of global shrinkage draws}
#'     \item{acceptance}{per-iteration acceptance-rate data frame}
#'     \item{step_size}{per-iteration adapted proposal-SD data frame}
#'     \item{n_iter, thin, n_burn}{run metadata}
#'     \item{prior, control, adapt}{the settings actually used}
#'   }
#' @seealso [pgl_contrast()] to extract draws for a linear combination of
#'   coefficients, and [select_variables()] for posterior-based variable
#'   selection.
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 20; K <- 6
#' y <- matrix(rpois(n * K, 5), n, K)
#' x <- matrix(rbinom(n, 1, 0.5), n, 1, dimnames = list(NULL, "treat"))
#' C <- diag(K)  # phylogeny-independent (PIND) example
#' fit <- pgl_fit(y, x, C = C, n_iter = 200, thin = 2, burn_in = 0.5, seed = 1)
#' dim(fit$beta)
#' }
#' @export
pgl_fit <- function(y, x, C, z = NULL, eta = NULL,
                     n_iter = 20000, thin = 5, burn_in = 0.5,
                     prior = NULL, control = NULL, adapt = NULL,
                     seed = NULL) {
  y <- as.matrix(y)
  x <- as.matrix(x)
  n <- nrow(y)
  K <- ncol(y)
  if (is.null(colnames(x))) colnames(x) <- paste0("x", seq_len(ncol(x)))

  if (is.null(z)) {
    z <- matrix(1, n, 1, dimnames = list(rownames(y), "(Intercept)"))
  } else {
    z <- as.matrix(z)
  }
  if (is.null(eta)) eta <- (y > 0) * 1

  C <- as.matrix(C)
  if (!is.null(colnames(y)) && !is.null(dimnames(C)[[1]]) && !is.null(dimnames(C)[[2]])) {
    C <- C[colnames(y), colnames(y), drop = FALSE]
  }
  chol_C <- tryCatch(
    chol(C),
    error = function(e) {
      stop(
        "chol(C) failed: ", conditionMessage(e),
        ". Consider projecting C to the nearest correlation matrix first ",
        "(compute_phylogenetic_correlation() does this automatically)."
      )
    }
  )

  p <- ncol(x)
  d <- ncol(z)
  prior <- utils::modifyList(pgl_default_prior(), prior %||% list())
  control <- utils::modifyList(pgl_default_control(), control %||% list())
  adapt <- utils::modifyList(pgl_default_adapt(), adapt %||% list())

  init_state <- pgl_init_state(n, K, p, d, seed = seed)
  data <- list(x = x, z = z, eta = eta, C_inv = solve(C), chol_C = chol_C, y = y)

  if (!is.null(seed)) set.seed(seed)
  out <- pgl_mcmc_run(n_iter, thin, init_state, data, prior, control, adapt)

  n_stored <- length(out$chain)
  n_burn <- if (burn_in < 1) floor(burn_in * n_stored) else as.integer(burn_in)
  if (n_burn >= n_stored) stop("burn_in discards the entire stored chain; reduce it.")
  keep <- (n_burn + 1):n_stored
  chain <- out$chain[keep]

  beta <- simplify2array(lapply(chain, function(s) s$beta))
  tau <- do.call(rbind, lapply(chain, function(s) as.numeric(s$tau)))
  dimnames(beta) <- list(colnames(y), colnames(x), NULL)
  colnames(tau) <- colnames(x)

  result <- list(
    beta = beta,
    tau = tau,
    acceptance = out$acc,
    step_size = out$steps,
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

#' Extract posterior draws for a linear contrast of coefficients
#'
#' Combines posterior draws across covariate columns of `fit$beta`, e.g. to
#' obtain the effect of a treatment in a specific subgroup from a model with
#' a treatment-by-covariate interaction.
#'
#' @param fit an object returned by [pgl_fit()]
#' @param weights a named numeric vector giving weights on columns of
#'   `fit$beta` (names must match `dimnames(fit$beta)[[2]]`, i.e.
#'   `colnames(x)`)
#' @return a K x n_draws matrix of posterior draws for
#'   `sum_j weights[j] * beta[, j, ]`, ready to pass to
#'   [select_variables()]
#' @export
pgl_contrast <- function(fit, weights) {
  beta <- fit$beta
  missing <- setdiff(names(weights), dimnames(beta)[[2]])
  if (length(missing)) {
    stop("Unknown coefficient(s) in contrast: ", paste(missing, collapse = ", "))
  }
  result <- matrix(0, dim(beta)[1], dim(beta)[3],
                    dimnames = list(dimnames(beta)[[1]], NULL))
  for (term in names(weights)) result <- result + weights[[term]] * beta[, term, ]
  result
}
