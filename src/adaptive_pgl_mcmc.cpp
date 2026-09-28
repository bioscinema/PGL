#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace arma;

namespace {

const double LOG_FLOOR = -1e300;

double log_prior_logcauchy(const double value, const double scale) {
  if (!std::isfinite(value) || value <= 0.0 || scale <= 0.0) return LOG_FLOOR;
  const double log_value = std::log(value);
  const double standardized = log_value / scale;
  // Constants that cancel in a Metropolis ratio are omitted.
  return -log_value - std::log(scale) - std::log1p(standardized * standardized);
}

double clamp_value(const double value, const double lower, const double upper) {
  return std::max(lower, std::min(upper, value));
}

void build_mu(const mat& x, const mat& beta, const mat& z, const mat& gamma,
              mat& mu) {
  mu = x * beta.t();
  if (z.n_cols > 0) mu += z * gamma.t();
}

vec kernel_eigenvalues(const vec& phylo_eigenvalues, const double omega) {
  vec values = (1.0 - omega) + omega * phylo_eigenvalues;
  values.transform([](double value) { return std::max(value, 1e-10); });
  return values;
}

double latent_log_kernel_density(const vec& latent,
                                 const mat& phylo_eigenvectors,
                                 const vec& phylo_eigenvalues,
                                 const double omega) {
  const vec values = kernel_eigenvalues(phylo_eigenvalues, omega);
  const vec rotated = phylo_eigenvectors.t() * latent;
  return -0.5 * (accu(log(values)) + accu(square(rotated) / values));
}

vec centered_effect(const vec& raw, const mat& projection) {
  return projection * raw;
}

void one_sweep(
    mat& u, mat& beta, mat& latent, mat& lambda, vec& tau,
    mat& gamma, vec& sigma, vec& omega,
    const mat& x, const mat& z, const mat& eta, const mat& y,
    const mat& phylo_eigenvectors, const vec& phylo_eigenvalues,
    const uvec& omega_group, const mat& projection,
    const double sigma_prior_sd, const double gamma_prior_sd,
    const double tau_prior_scale, const double lambda_prior_scale,
    const double omega_prior_a, const double omega_prior_b,
    const double s_u, const double s_tau, const double s_lambda,
    const double s_sigma, const double s_omega,
    const bool use_gate, const bool update_omega,
    mat& accept_u, vec& accept_tau, mat& accept_lambda,
    vec& accept_sigma, vec& accept_omega) {

  const int n = static_cast<int>(u.n_rows);
  const int K = static_cast<int>(u.n_cols);
  const int p = static_cast<int>(x.n_cols);
  const int d = static_cast<int>(z.n_cols);
  const int n_omega = static_cast<int>(omega.n_elem);

  mat mu(n, K);
  build_mu(x, beta, z, gamma, mu);
  mat residual = u - mu;

  mat eta_used = eta;
  if (!use_gate) eta_used.ones();

  accept_u.zeros();
  accept_tau.zeros();
  accept_lambda.zeros();
  accept_sigma.zeros();
  accept_omega.zeros();

  // 1. Latent log-abundance update under the multinomial-lognormal layer.
  vec normalizer(n, fill::zeros);
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < K; ++k) {
      if (eta_used(i, k) > 0.5) normalizer(i) += std::exp(u(i, k));
    }
    if (!(normalizer(i) > 0.0) || !std::isfinite(normalizer(i))) {
      Rcpp::stop("Each sample must have at least one present feature and a finite normalizer.");
    }
  }

  for (int i = 0; i < n; ++i) {
    const double total_count = accu(y.row(i));
    const double variance = sigma(i) * sigma(i);
    for (int k = 0; k < K; ++k) {
      const double old_value = u(i, k);
      const double new_value = old_value + R::rnorm(0.0, s_u);
      double log_ratio = -(
        std::pow(new_value - mu(i, k), 2.0) -
        std::pow(old_value - mu(i, k), 2.0)
      ) / (2.0 * variance);

      double new_normalizer = normalizer(i);
      if (eta_used(i, k) > 0.5) {
        new_normalizer += std::exp(new_value) - std::exp(old_value);
      }
      if (!(new_normalizer > 0.0) || !std::isfinite(new_normalizer)) continue;

      log_ratio += y(i, k) * (new_value - old_value) -
        total_count * (std::log(new_normalizer) - std::log(normalizer(i)));

      if (std::log(R::unif_rand()) < log_ratio) {
        u(i, k) = new_value;
        normalizer(i) = new_normalizer;
        accept_u(i, k) = 1.0;
      }
    }
  }
  residual = u - mu;

  // 2. Correlated latent effects.  beta_j = P diag(tau_j lambda_j) z_j.
  for (int j = 0; j < p; ++j) {
    mat partial_residual = residual + x.col(j) * beta.col(j).t();

    const vec local_scale = tau(j) * lambda.col(j);
    const mat loading = projection * diagmat(local_scale);
    const double weighted_x2 = accu(square(x.col(j)) / square(sigma));
    const unsigned int group = omega_group(j);
    const vec kernel_values = kernel_eigenvalues(phylo_eigenvalues, omega(group));

    if (weighted_x2 <= 1e-14) {
      latent.col(j) = phylo_eigenvectors * (sqrt(kernel_values) % randn<vec>(K));
    } else {
      const mat kernel_inverse = phylo_eigenvectors *
        diagmat(1.0 / kernel_values) * phylo_eigenvectors.t();
      mat precision = kernel_inverse + weighted_x2 * loading.t() * loading;
      precision = 0.5 * (precision + precision.t());

      vec residual_score(K, fill::zeros);
      for (int i = 0; i < n; ++i) {
        residual_score += (x(i, j) / std::pow(sigma(i), 2.0)) *
          partial_residual.row(i).t();
      }
      const vec score = loading.t() * residual_score;

      mat chol_precision;
      bool ok = chol(chol_precision, precision);
      double jitter = 1e-10;
      for (int attempt = 0; attempt < 7 && !ok; ++attempt) {
        ok = chol(chol_precision, precision + jitter * eye<mat>(K, K));
        jitter *= 10.0;
      }
      if (!ok) Rcpp::stop("Cholesky factorization failed in the latent-effect update.");

      const vec posterior_mean = solve(trimatu(chol_precision),
        solve(trimatl(chol_precision.t()), score));
      latent.col(j) = posterior_mean +
        solve(trimatu(chol_precision), randn<vec>(K));
    }

    beta.col(j) = centered_effect(local_scale % latent.col(j), projection);
    build_mu(x, beta, z, gamma, mu);
    residual = u - mu;
  }

  // 3. Adjustment coefficients retain the conjugate update from the pilot.
  if (d > 0) {
    for (int ell = 0; ell < d; ++ell) {
      mat partial_residual = residual + z.col(ell) * gamma.col(ell).t();

      double precision = 1.0 / std::pow(gamma_prior_sd, 2.0);
      precision += accu(square(z.col(ell)) / square(sigma));
      const double variance = 1.0 / precision;

      vec score(K, fill::zeros);
      for (int i = 0; i < n; ++i) {
        score += (z(i, ell) / std::pow(sigma(i), 2.0)) *
          partial_residual.row(i).t();
      }
      gamma.col(ell) = variance * score + std::sqrt(variance) * randn<vec>(K);

      build_mu(x, beta, z, gamma, mu);
      residual = u - mu;
    }
  }

  // 4. Global shrinkage.  The likelihood direction is projected as a whole.
  for (int j = 0; j < p; ++j) {
    mat partial_residual = residual + x.col(j) * beta.col(j).t();
    const vec direction = centered_effect(lambda.col(j) % latent.col(j), projection);

    const double weighted_x2 = accu(square(x.col(j)) / square(sigma));
    const double quadratic = weighted_x2 * dot(direction, direction);
    double linear = 0.0;
    for (int i = 0; i < n; ++i) {
      linear += (x(i, j) / std::pow(sigma(i), 2.0)) *
        dot(partial_residual.row(i), direction.t());
    }

    const double old_log_scale = std::log(tau(j));
    const double new_log_scale = old_log_scale + R::rnorm(0.0, s_tau);
    const double proposed = std::exp(new_log_scale);
    const double old_log_likelihood = -0.5 *
      (quadratic * tau(j) * tau(j) - 2.0 * linear * tau(j));
    const double new_log_likelihood = -0.5 *
      (quadratic * proposed * proposed - 2.0 * linear * proposed);
    const double log_ratio = new_log_likelihood - old_log_likelihood +
      log_prior_logcauchy(proposed, tau_prior_scale) -
      log_prior_logcauchy(tau(j), tau_prior_scale) +
      new_log_scale - old_log_scale;

    if (std::log(R::unif_rand()) < log_ratio) {
      tau(j) = proposed;
      beta.col(j) = tau(j) * direction;
      accept_tau(j) = 1.0;
      build_mu(x, beta, z, gamma, mu);
      residual = u - mu;
    }
  }

  // 5. Local shrinkage. A local move changes every centered coefficient.
  for (int j = 0; j < p; ++j) {
    const double weighted_x2 = accu(square(x.col(j)) / square(sigma));
    for (int k = 0; k < K; ++k) {
      const vec direction = tau(j) * latent(k, j) * projection.col(k);
      vec residual_score(K, fill::zeros);
      for (int i = 0; i < n; ++i) {
        residual_score += (x(i, j) / std::pow(sigma(i), 2.0)) *
          residual.row(i).t();
      }
      const double linear = dot(residual_score, direction);
      const double quadratic = weighted_x2 * dot(direction, direction);

      const double old_log_scale = std::log(lambda(k, j));
      const double new_log_scale = old_log_scale + R::rnorm(0.0, s_lambda);
      const double proposed = std::exp(new_log_scale);
      const double delta = proposed - lambda(k, j);
      const double log_likelihood_ratio = delta * linear -
        0.5 * delta * delta * quadratic;
      const double log_ratio = log_likelihood_ratio +
        log_prior_logcauchy(proposed, lambda_prior_scale) -
        log_prior_logcauchy(lambda(k, j), lambda_prior_scale) +
        new_log_scale - old_log_scale;

      if (std::log(R::unif_rand()) < log_ratio) {
        lambda(k, j) = proposed;
        beta.col(j) += delta * direction;
        accept_lambda(k, j) = 1.0;
        build_mu(x, beta, z, gamma, mu);
        residual = u - mu;
      }
    }
  }

  // Remove accumulated roundoff so every stored effect is exactly centered.
  for (int j = 0; j < p; ++j) {
    beta.col(j) = centered_effect(
      tau(j) * lambda.col(j) % latent.col(j), projection
    );
  }
  build_mu(x, beta, z, gamma, mu);
  residual = u - mu;

  // 6. Adaptive phylogenetic borrowing parameter(s), on the logit scale.
  if (update_omega) {
    for (int g = 0; g < n_omega; ++g) {
      const double old_omega = clamp_value(omega(g), 1e-8, 1.0 - 1e-8);
      const double old_logit = std::log(old_omega) - std::log1p(-old_omega);
      const double new_logit = old_logit + R::rnorm(0.0, s_omega);
      const double proposed = 1.0 / (1.0 + std::exp(-new_logit));

      double old_log_density = 0.0;
      double new_log_density = 0.0;
      for (int j = 0; j < p; ++j) {
        if (static_cast<int>(omega_group(j)) == g) {
          old_log_density += latent_log_kernel_density(
            latent.col(j), phylo_eigenvectors, phylo_eigenvalues, old_omega
          );
          new_log_density += latent_log_kernel_density(
            latent.col(j), phylo_eigenvectors, phylo_eigenvalues, proposed
          );
        }
      }
      old_log_density += (omega_prior_a - 1.0) * std::log(old_omega) +
        (omega_prior_b - 1.0) * std::log1p(-old_omega);
      new_log_density += (omega_prior_a - 1.0) * std::log(proposed) +
        (omega_prior_b - 1.0) * std::log1p(-proposed);

      // Jacobian of omega = logistic(q) for a symmetric proposal in q.
      const double log_ratio = new_log_density - old_log_density +
        std::log(proposed) + std::log1p(-proposed) -
        std::log(old_omega) - std::log1p(-old_omega);
      if (std::log(R::unif_rand()) < log_ratio) {
        omega(g) = proposed;
        accept_omega(g) = 1.0;
      }
    }
  }

  // 7. Sample-specific residual scales.
  for (int i = 0; i < n; ++i) {
    double sum_squares = 0.0;
    for (int k = 0; k < K; ++k) {
      // eta gates only the multinomial likelihood. The manuscript's
      // lognormal layer is defined for all K latent theta values, including
      // those whose eta is zero, so every Gaussian residual contributes.
      sum_squares += residual(i, k) * residual(i, k);
    }
    const double effective_K = static_cast<double>(K);
    const double old_log_scale = std::log(sigma(i));
    const double new_log_scale = old_log_scale + R::rnorm(0.0, s_sigma);
    const double proposed = std::exp(new_log_scale);
    const double old_log_likelihood = -effective_K * std::log(sigma(i)) -
      sum_squares / (2.0 * sigma(i) * sigma(i));
    const double new_log_likelihood = -effective_K * std::log(proposed) -
      sum_squares / (2.0 * proposed * proposed);
    const double old_log_prior = -sigma(i) * sigma(i) /
      (2.0 * sigma_prior_sd * sigma_prior_sd);
    const double new_log_prior = -proposed * proposed /
      (2.0 * sigma_prior_sd * sigma_prior_sd);
    const double log_ratio = new_log_likelihood - old_log_likelihood +
      new_log_prior - old_log_prior + new_log_scale - old_log_scale;

    if (std::log(R::unif_rand()) < log_ratio) {
      sigma(i) = proposed;
      accept_sigma(i) = 1.0;
    }
  }
}

double safe_acceptance_rate(const mat& accepted) {
  return accepted.n_elem > 0 ? accu(accepted) / accepted.n_elem : 0.0;
}

double safe_acceptance_rate(const vec& accepted) {
  return accepted.n_elem > 0 ? accu(accepted) / accepted.n_elem : 0.0;
}

} // namespace

// [[Rcpp::export]]
Rcpp::List pgl_mcmc_step_cpp(
    Rcpp::List state, Rcpp::List data, Rcpp::List prior, Rcpp::List control) {
  mat u = Rcpp::as<mat>(state["u"]);
  mat beta = Rcpp::as<mat>(state["beta"]);
  mat latent = Rcpp::as<mat>(state["latent_effect"]);
  mat lambda = Rcpp::as<mat>(state["lambda"]);
  vec tau = Rcpp::as<vec>(state["tau"]);
  mat gamma = Rcpp::as<mat>(state["gamma"]);
  vec sigma = Rcpp::as<vec>(state["sigma"]);
  vec omega = Rcpp::as<vec>(state["omega"]);

  const mat x = Rcpp::as<mat>(data["x"]);
  const mat z = Rcpp::as<mat>(data["z"]);
  const mat eta = Rcpp::as<mat>(data["eta"]);
  const mat y = Rcpp::as<mat>(data["y"]);
  const mat eigenvectors = Rcpp::as<mat>(data["phylo_eigenvectors"]);
  const vec eigenvalues = Rcpp::as<vec>(data["phylo_eigenvalues"]);
  const uvec omega_group = Rcpp::as<uvec>(data["omega_group"]);
  const mat projection = Rcpp::as<mat>(data["projection"]);

  const int n = u.n_rows;
  const int K = u.n_cols;
  const int p = x.n_cols;
  mat accept_u(n, K, fill::zeros);
  vec accept_tau(p, fill::zeros);
  mat accept_lambda(K, p, fill::zeros);
  vec accept_sigma(n, fill::zeros);
  vec accept_omega(omega.n_elem, fill::zeros);

  one_sweep(
    u, beta, latent, lambda, tau, gamma, sigma, omega,
    x, z, eta, y, eigenvectors, eigenvalues, omega_group, projection,
    Rcpp::as<double>(prior["sigma_halfnorm_s0"]),
    Rcpp::as<double>(prior["gamma_sd"]),
    Rcpp::as<double>(prior["tau_logcauchy_scale"]),
    Rcpp::as<double>(prior["lambda_logcauchy_scale"]),
    Rcpp::as<double>(prior["omega_a"]),
    Rcpp::as<double>(prior["omega_b"]),
    Rcpp::as<double>(control["s_u"]),
    Rcpp::as<double>(control["s_tau"]),
    Rcpp::as<double>(control["s_lambda"]),
    Rcpp::as<double>(control["s_sigma"]),
    Rcpp::as<double>(control["s_omega"]),
    Rcpp::as<bool>(control["use_gate"]),
    Rcpp::as<bool>(control["update_omega"]),
    accept_u, accept_tau, accept_lambda, accept_sigma, accept_omega
  );

  return Rcpp::List::create(
    Rcpp::Named("state") = Rcpp::List::create(
      Rcpp::Named("u") = u,
      Rcpp::Named("beta") = beta,
      Rcpp::Named("latent_effect") = latent,
      Rcpp::Named("lambda") = lambda,
      Rcpp::Named("tau") = tau,
      Rcpp::Named("gamma") = gamma,
      Rcpp::Named("sigma") = sigma,
      Rcpp::Named("omega") = omega
    ),
    Rcpp::Named("acceptance") = Rcpp::List::create(
      Rcpp::Named("u") = accept_u,
      Rcpp::Named("tau") = accept_tau,
      Rcpp::Named("lambda") = accept_lambda,
      Rcpp::Named("sigma") = accept_sigma,
      Rcpp::Named("omega") = accept_omega
    )
  );
}

// [[Rcpp::export]]
Rcpp::List pgl_mcmc_run_cpp(
    const int n_iter, const int thin, Rcpp::List initial_state,
    Rcpp::List data, Rcpp::List prior, Rcpp::List control, Rcpp::List adapt) {
  if (n_iter <= 0 || thin <= 0 || thin > n_iter) {
    Rcpp::stop("n_iter and thin must be positive, with thin <= n_iter.");
  }

  mat u = Rcpp::as<mat>(initial_state["u"]);
  mat beta = Rcpp::as<mat>(initial_state["beta"]);
  mat latent = Rcpp::as<mat>(initial_state["latent_effect"]);
  mat lambda = Rcpp::as<mat>(initial_state["lambda"]);
  vec tau = Rcpp::as<vec>(initial_state["tau"]);
  mat gamma = Rcpp::as<mat>(initial_state["gamma"]);
  vec sigma = Rcpp::as<vec>(initial_state["sigma"]);
  vec omega = Rcpp::as<vec>(initial_state["omega"]);

  const mat x = Rcpp::as<mat>(data["x"]);
  const mat z = Rcpp::as<mat>(data["z"]);
  const mat eta = Rcpp::as<mat>(data["eta"]);
  const mat y = Rcpp::as<mat>(data["y"]);
  const mat eigenvectors = Rcpp::as<mat>(data["phylo_eigenvectors"]);
  const vec eigenvalues = Rcpp::as<vec>(data["phylo_eigenvalues"]);
  const uvec omega_group = Rcpp::as<uvec>(data["omega_group"]);
  const mat projection = Rcpp::as<mat>(data["projection"]);

  const double sigma_prior_sd = Rcpp::as<double>(prior["sigma_halfnorm_s0"]);
  const double gamma_prior_sd = Rcpp::as<double>(prior["gamma_sd"]);
  const double tau_prior_scale = Rcpp::as<double>(prior["tau_logcauchy_scale"]);
  const double lambda_prior_scale = Rcpp::as<double>(prior["lambda_logcauchy_scale"]);
  const double omega_prior_a = Rcpp::as<double>(prior["omega_a"]);
  const double omega_prior_b = Rcpp::as<double>(prior["omega_b"]);

  double log_s_u = std::log(Rcpp::as<double>(control["s_u"]));
  double log_s_tau = std::log(Rcpp::as<double>(control["s_tau"]));
  double log_s_lambda = std::log(Rcpp::as<double>(control["s_lambda"]));
  double log_s_sigma = std::log(Rcpp::as<double>(control["s_sigma"]));
  double log_s_omega = std::log(Rcpp::as<double>(control["s_omega"]));
  const bool use_gate = Rcpp::as<bool>(control["use_gate"]);
  const bool update_omega = Rcpp::as<bool>(control["update_omega"]);

  const double target_u = Rcpp::as<double>(adapt["target_u"]);
  const double target_tau = Rcpp::as<double>(adapt["target_tau"]);
  const double target_lambda = Rcpp::as<double>(adapt["target_lambda"]);
  const double target_sigma = Rcpp::as<double>(adapt["target_sigma"]);
  const double target_omega = Rcpp::as<double>(adapt["target_omega"]);
  const double schedule_a = Rcpp::as<double>(adapt["a"]);
  const double schedule_b = Rcpp::as<double>(adapt["b"]);
  const double schedule_kappa = Rcpp::as<double>(adapt["kappa"]);
  const int adapt_n = Rcpp::as<int>(adapt["adapt_n"]);
  const Rcpp::NumericVector clamp = Rcpp::as<Rcpp::NumericVector>(adapt["clamp"]);
  const double clamp_lower = clamp[0];
  const double clamp_upper = clamp[1];

  const int n = u.n_rows;
  const int K = u.n_cols;
  const int p = x.n_cols;
  const int n_stored = n_iter / thin;
  Rcpp::List chain(n_stored);

  Rcpp::NumericVector acc_u_trace(n_iter), acc_tau_trace(n_iter),
    acc_lambda_trace(n_iter), acc_sigma_trace(n_iter), acc_omega_trace(n_iter);
  Rcpp::NumericVector s_u_trace(n_iter), s_tau_trace(n_iter),
    s_lambda_trace(n_iter), s_sigma_trace(n_iter), s_omega_trace(n_iter);

  mat accept_u(n, K, fill::zeros);
  vec accept_tau(p, fill::zeros);
  mat accept_lambda(K, p, fill::zeros);
  vec accept_sigma(n, fill::zeros);
  vec accept_omega(omega.n_elem, fill::zeros);

  for (int iteration = 0; iteration < n_iter; ++iteration) {
    const double s_u = std::exp(log_s_u);
    const double s_tau = std::exp(log_s_tau);
    const double s_lambda = std::exp(log_s_lambda);
    const double s_sigma = std::exp(log_s_sigma);
    const double s_omega = std::exp(log_s_omega);

    one_sweep(
      u, beta, latent, lambda, tau, gamma, sigma, omega,
      x, z, eta, y, eigenvectors, eigenvalues, omega_group, projection,
      sigma_prior_sd, gamma_prior_sd, tau_prior_scale, lambda_prior_scale,
      omega_prior_a, omega_prior_b,
      s_u, s_tau, s_lambda, s_sigma, s_omega,
      use_gate, update_omega,
      accept_u, accept_tau, accept_lambda, accept_sigma, accept_omega
    );

    const double rate_u = safe_acceptance_rate(accept_u);
    const double rate_tau = safe_acceptance_rate(accept_tau);
    const double rate_lambda = safe_acceptance_rate(accept_lambda);
    const double rate_sigma = safe_acceptance_rate(accept_sigma);
    const double rate_omega = update_omega ? safe_acceptance_rate(accept_omega) : 0.0;

    acc_u_trace[iteration] = rate_u;
    acc_tau_trace[iteration] = rate_tau;
    acc_lambda_trace[iteration] = rate_lambda;
    acc_sigma_trace[iteration] = rate_sigma;
    acc_omega_trace[iteration] = rate_omega;
    s_u_trace[iteration] = s_u;
    s_tau_trace[iteration] = s_tau;
    s_lambda_trace[iteration] = s_lambda;
    s_sigma_trace[iteration] = s_sigma;
    s_omega_trace[iteration] = s_omega;

    if (iteration < adapt_n) {
      const double gain = schedule_a /
        std::pow(schedule_b + iteration + 1.0, schedule_kappa);
      log_s_u = clamp_value(log_s_u + gain * (rate_u - target_u), clamp_lower, clamp_upper);
      log_s_tau = clamp_value(log_s_tau + gain * (rate_tau - target_tau), clamp_lower, clamp_upper);
      log_s_lambda = clamp_value(log_s_lambda + gain * (rate_lambda - target_lambda), clamp_lower, clamp_upper);
      log_s_sigma = clamp_value(log_s_sigma + gain * (rate_sigma - target_sigma), clamp_lower, clamp_upper);
      if (update_omega) {
        log_s_omega = clamp_value(log_s_omega + gain * (rate_omega - target_omega), clamp_lower, clamp_upper);
      }
    }

    if ((iteration + 1) % thin == 0) {
      const int index = (iteration + 1) / thin - 1;
      chain[index] = Rcpp::List::create(
        Rcpp::Named("beta") = beta,
        Rcpp::Named("tau") = tau,
        Rcpp::Named("omega") = omega
      );
    }
  }

  const Rcpp::IntegerVector iterations = Rcpp::seq(1, n_iter);
  Rcpp::DataFrame acceptance = Rcpp::DataFrame::create(
    Rcpp::Named("iter") = iterations,
    Rcpp::Named("u") = acc_u_trace,
    Rcpp::Named("tau") = acc_tau_trace,
    Rcpp::Named("lambda") = acc_lambda_trace,
    Rcpp::Named("sigma") = acc_sigma_trace,
    Rcpp::Named("omega") = acc_omega_trace
  );
  Rcpp::DataFrame step_size = Rcpp::DataFrame::create(
    Rcpp::Named("iter") = iterations,
    Rcpp::Named("u") = s_u_trace,
    Rcpp::Named("tau") = s_tau_trace,
    Rcpp::Named("lambda") = s_lambda_trace,
    Rcpp::Named("sigma") = s_sigma_trace,
    Rcpp::Named("omega") = s_omega_trace
  );

  return Rcpp::List::create(
    Rcpp::Named("chain") = chain,
    Rcpp::Named("acceptance") = acceptance,
    Rcpp::Named("step_size") = step_size,
    Rcpp::Named("final_state") = Rcpp::List::create(
      Rcpp::Named("u") = u,
      Rcpp::Named("beta") = beta,
      Rcpp::Named("latent_effect") = latent,
      Rcpp::Named("lambda") = lambda,
      Rcpp::Named("tau") = tau,
      Rcpp::Named("gamma") = gamma,
      Rcpp::Named("sigma") = sigma,
      Rcpp::Named("omega") = omega
    )
  );
}
