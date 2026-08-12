// MCMC one-step and full run. Compile with Rcpp::sourceCpp("mcmc_step.cpp"); requires RcppArmadillo

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace arma;

namespace {

double log_prior_logcauchy_positive(double x, double log_scale) {
  if (x <= 0.0 || log_scale <= 0.0) return -arma::datum::inf;
  const double log_x = std::log(x);
  return -log_x - std::log(log_scale * log_scale + log_x * log_x);
}
void build_mu(const mat& x, const mat& beta, const mat& z, const mat& gamma,
              mat& mu, int d) {
  mu = x * beta.t();
  if (d > 0) mu += z * gamma.t();
}

void do_one_step(mat& u, mat& beta, mat& bt, mat& lambda, vec& tau, mat& gamma, vec& sigma,
    const mat& x, const mat& z, const mat& eta, const mat& C_inv, const mat& chol_C, const mat& y,
    double s0_sigma, double sd_gamma,
    double s_u, double s_tau, double s_lambda, double s_sigma,
    bool use_gate, double tau_prior_a, double lambda_prior_a,
    mat& acc_u, vec& acc_tau, mat& acc_lambda, vec& acc_sigma) {
  const int n = (int) u.n_rows;
  const int K = (int) u.n_cols;
  const int p = (int) x.n_cols;
  const int d = (int) z.n_cols;
  mat mu(n, K);
  mat e(n, K);
  build_mu(x, beta, z, gamma, mu, d);
  e = u - mu;
  vec K_eff(n);
  mat eta_use = eta;
  if (use_gate) {
    for (int i = 0; i < n; i++) {
      double s = 0;
      for (int k = 0; k < K; k++) s += eta(i, k);
      K_eff(i) = (s < 0) ? 0 : s;
    }
  } else {
    eta_use.ones(n, K);
    K_eff.fill((double) K);
  }
  acc_u.zeros();
  acc_tau.zeros();
  acc_lambda.zeros();
  acc_sigma.zeros();

  // ----- 1) u update -----
  vec S(n);
  for (int i = 0; i < n; i++) {
    S(i) = 0;
    for (int k = 0; k < K; k++)
      S(i) += eta_use(i, k) * std::exp(u(i, k));
  }
  for (int i = 0; i < n; i++) {
    double Ni = 0;
    for (int k = 0; k < K; k++) Ni += y(i, k);
    for (int k = 0; k < K; k++) {
      double u_old = u(i, k);
      double u_new = u_old + R::rnorm(0.0, s_u);
      double muik = mu(i, k);
      double sig2 = sigma(i) * sigma(i);
      double logr = -((u_new - muik) * (u_new - muik) - (u_old - muik) * (u_old - muik)) / (2.0 * sig2);
      double th_old = std::exp(u_old);
      double th_new = std::exp(u_new);
      double S_new = (eta_use(i, k) == 1.0) ? (S(i) - th_old + th_new) : S(i);
      double yik = y(i, k);
      logr += yik * (u_new - u_old) - Ni * (std::log(S_new) - std::log(S(i)));
      if (std::log(R::unif_rand()) < logr) {
        u(i, k) = u_new;
        acc_u(i, k) = 1.0;
        if (eta_use(i, k) == 1.0) S(i) = S_new;
      }
    }
    for (int k = 0; k < K; k++) e(i, k) = u(i, k) - mu(i, k);
  }

  // ----- 2) beta_tilde -----
  for (int j = 0; j < p; j++) {
    vec Dj = tau(j) * lambda.col(j);
    mat rj = e;
    for (int i = 0; i < n; i++)
      for (int k = 0; k < K; k++)
        rj(i, k) += x(i, j) * beta(k, j);
    double scalar_sum = 0;
    for (int i = 0; i < n; i++)
      scalar_sum += (x(i, j) * x(i, j)) / (sigma(i) * sigma(i));
    if (scalar_sum <= 1e-12) {
      vec zz = randn(K);
      bt.col(j) = chol_C.t() * zz;
      beta.col(j) = Dj % bt.col(j);
      build_mu(x, beta, z, gamma, mu, d);
      e = u - mu;
      continue;
    }
    mat Q = C_inv + diagmat(Dj % Dj * scalar_sum);
    Q = (Q + Q.t()) * 0.5;
    mat cholQ;
    bool ok = false;
    try { ok = chol(cholQ, Q); } catch (...) { ok = false; }
    double eps = 1e-8;
    for (int attempt = 0; attempt < 6 && !ok; attempt++) {
      try { ok = chol(cholQ, Q + eps * eye(K, K)); } catch (...) { ok = false; }
      eps *= 10;
    }
    if (!ok) Rcpp::stop("Cholesky failed for Q");
    vec score = zeros<vec>(K);
    for (int i = 0; i < n; i++) {
      double fac = x(i, j) / (sigma(i) * sigma(i));
      for (int k = 0; k < K; k++)
        score(k) += fac * (Dj(k) * rj(i, k));
    }
    vec mean_bt = solve(cholQ, solve(cholQ.t(), score));
    vec zz = randn(K);
    bt.col(j) = mean_bt + solve(cholQ, zz);
    beta.col(j) = Dj % bt.col(j);
    build_mu(x, beta, z, gamma, mu, d);
    e = u - mu;
  }

  // ----- 3) gamma -----
  if (d > 0) {
    for (int ell = 0; ell < d; ell++) {
      mat rell = e;
      for (int i = 0; i < n; i++)
        for (int k = 0; k < K; k++)
          rell(i, k) += z(i, ell) * gamma(k, ell);
      double s_prec = 1.0 / (sd_gamma * sd_gamma);
      for (int i = 0; i < n; i++)
        s_prec += (z(i, ell) * z(i, ell)) / (sigma(i) * sigma(i));
      double Vsc = 1.0 / s_prec;
      vec score = zeros<vec>(K);
      for (int i = 0; i < n; i++) {
        double fac = z(i, ell) / (sigma(i) * sigma(i));
        for (int k = 0; k < K; k++)
          score(k) += fac * rell(i, k);
      }
      for (int k = 0; k < K; k++)
        gamma(k, ell) = Vsc * score(k) + std::sqrt(Vsc) * R::rnorm(0, 1);
      build_mu(x, beta, z, gamma, mu, d);
      e = u - mu;
    }
  }

  // ----- 4) tau -----
  for (int j = 0; j < p; j++) {
    mat rj = e;
    for (int i = 0; i < n; i++)
      for (int k = 0; k < K; k++)
        rj(i, k) += x(i, j) * beta(k, j);
    vec vj = lambda.col(j) % bt.col(j);
    double A = 0;
    for (int i = 0; i < n; i++)
      A += (x(i, j) * x(i, j)) / (sigma(i) * sigma(i));
    double sum_vj2 = 0;
    for (int k = 0; k < K; k++) sum_vj2 += vj(k) * vj(k);
    A *= sum_vj2;
    double B = 0;
    for (int i = 0; i < n; i++) {
      double inner = 0;
      for (int k = 0; k < K; k++) inner += rj(i, k) * vj(k);
      B += (x(i, j) / (sigma(i) * sigma(i))) * inner;
    }
    double s_old = std::log(tau(j));
    double s_new = s_old + R::rnorm(0.0, s_tau);
    double tau_new = std::exp(s_new);
    double loglik_new = -0.5 * (A * tau_new * tau_new - 2.0 * B * tau_new);
    double loglik_old = -0.5 * (A * tau(j) * tau(j) - 2.0 * B * tau(j));
    double lp_new = log_prior_logcauchy_positive(tau_new, tau_prior_a);
    double lp_old = log_prior_logcauchy_positive(tau(j), tau_prior_a);
    double logr = (loglik_new - loglik_old) + (lp_new - lp_old) + (s_new - s_old);
    if (std::log(R::unif_rand()) < logr) {
      tau(j) = tau_new;
      acc_tau(j) = 1.0;
      beta.col(j) = (tau(j) * lambda.col(j)) % bt.col(j);
      build_mu(x, beta, z, gamma, mu, d);
      e = u - mu;
    }
  }

  // ----- 5) lambda -----
  for (int j = 0; j < p; j++) {
    for (int k = 0; k < K; k++) {
      vec rkj(n);
      for (int i = 0; i < n; i++)
        rkj(i) = e(i, k) + x(i, j) * beta(k, j);
      double vkj = tau(j) * bt(k, j);
      double A = 0;
      for (int i = 0; i < n; i++)
        A += (x(i, j) * x(i, j)) * (vkj * vkj) / (sigma(i) * sigma(i));
      double B = 0;
      for (int i = 0; i < n; i++)
        B += (x(i, j) * vkj / (sigma(i) * sigma(i))) * rkj(i);
      double t_old = std::log(lambda(k, j));
      double t_new = t_old + R::rnorm(0.0, s_lambda);
      double lam_new = std::exp(t_new);
      double loglik_new = -0.5 * (A * lam_new * lam_new - 2.0 * B * lam_new);
      double loglik_old = -0.5 * (A * lambda(k, j) * lambda(k, j) - 2.0 * B * lambda(k, j));
      double lp_new = log_prior_logcauchy_positive(lam_new, lambda_prior_a);
      double lp_old = log_prior_logcauchy_positive(lambda(k, j), lambda_prior_a);
      double logr = (loglik_new - loglik_old) + (lp_new - lp_old) + (t_new - t_old);
      if (std::log(R::unif_rand()) < logr) {
        lambda(k, j) = lam_new;
        acc_lambda(k, j) = 1.0;
        beta(k, j) = tau(j) * lambda(k, j) * bt(k, j);
        build_mu(x, beta, z, gamma, mu, d);
        e = u - mu;
      }
    }
  }

  // ----- 6) sigma -----
  for (int i = 0; i < n; i++) {
    double Qi = 0, Ki = 0;
    if (use_gate) {
      for (int k = 0; k < K; k++) {
        Qi += eta_use(i, k) * (e(i, k) * e(i, k));
        Ki += eta_use(i, k);
      }
    } else {
      for (int k = 0; k < K; k++) Qi += e(i, k) * e(i, k);
      Ki = (double) K;
    }
    double w_old = std::log(sigma(i));
    double w_new = w_old + R::rnorm(0.0, s_sigma);
    double sg_new = std::exp(w_new);
    double ll_new = -(Ki / 2.0) * std::log(sg_new * sg_new) - (Qi / (2.0 * sg_new * sg_new));
    double ll_old = -(Ki / 2.0) * std::log(sigma(i) * sigma(i)) - (Qi / (2.0 * sigma(i) * sigma(i)));
    double lp_new = -(sg_new * sg_new) / (2.0 * s0_sigma * s0_sigma);
    double lp_old = -(sigma(i) * sigma(i)) / (2.0 * s0_sigma * s0_sigma);
    double logr = (ll_new - ll_old) + (lp_new - lp_old) + (w_new - w_old);
    if (std::log(R::unif_rand()) < logr) {
      sigma(i) = sg_new;
      acc_sigma(i) = 1.0;
    }
  }
}

} 

// [[Rcpp::export]]
Rcpp::List mcmc_step_with_acc_cpp(
    const arma::mat& u_in, const arma::mat& beta_in, const arma::mat& bt_in,
    const arma::mat& lambda_in, const arma::vec& tau_in,
    const arma::mat& gamma_in, const arma::vec& sigma_in,
    const arma::mat& x, const arma::mat& z, const arma::mat& eta,
    const arma::mat& C_inv, const arma::mat& chol_C, const arma::mat& y,
    double s0_sigma, double sd_gamma,
    double s_u, double s_tau, double s_lambda, double s_sigma,
    bool use_gate, double tau_prior_a, double lambda_prior_a) {
  const int n = (int) u_in.n_rows;
  const int K = (int) u_in.n_cols;
  const int p = (int) x.n_cols;
  mat u = u_in;
  mat beta = beta_in;
  mat bt = bt_in;
  mat lambda = lambda_in;
  vec tau = tau_in;
  mat gamma = gamma_in;
  vec sigma = sigma_in;
  mat acc_u = zeros<mat>(n, K);
  vec acc_tau = zeros<vec>(p);
  mat acc_lambda = zeros<mat>(K, p);
  vec acc_sigma = zeros<vec>(n);
  do_one_step(u, beta, bt, lambda, tau, gamma, sigma,
             x, z, eta, C_inv, chol_C, y,
             s0_sigma, sd_gamma, s_u, s_tau, s_lambda, s_sigma,
             use_gate, tau_prior_a, lambda_prior_a,
             acc_u, acc_tau, acc_lambda, acc_sigma);
  return Rcpp::List::create(
    Rcpp::Named("state") = Rcpp::List::create(
      Rcpp::Named("u") = u,
      Rcpp::Named("beta") = beta,
      Rcpp::Named("beta_tilde") = bt,
      Rcpp::Named("lambda") = lambda,
      Rcpp::Named("tau") = tau,
      Rcpp::Named("gamma") = gamma,
      Rcpp::Named("sigma") = sigma),
    Rcpp::Named("acc") = Rcpp::List::create(
      Rcpp::Named("u") = acc_u,
      Rcpp::Named("tau") = acc_tau,
      Rcpp::Named("lambda") = acc_lambda,
      Rcpp::Named("sigma") = acc_sigma));
}

// [[Rcpp::export]]
Rcpp::List mcmc_run_cpp(int n_iter, int thin,
    Rcpp::List init_state, Rcpp::List data, Rcpp::List prior,
    Rcpp::List ctrl, Rcpp::List adapt) {
  mat u = Rcpp::as<mat>(init_state["u"]);
  mat beta = Rcpp::as<mat>(init_state["beta"]);
  mat bt = Rcpp::as<mat>(init_state["beta_tilde"]);
  mat lambda = Rcpp::as<mat>(init_state["lambda"]);
  vec tau = Rcpp::as<vec>(init_state["tau"]);
  mat gamma = Rcpp::as<mat>(init_state["gamma"]);
  vec sigma = Rcpp::as<vec>(init_state["sigma"]);
  mat x = Rcpp::as<mat>(data["x"]);
  mat z = Rcpp::as<mat>(data["z"]);
  mat eta = Rcpp::as<mat>(data["eta"]);
  mat C_inv = Rcpp::as<mat>(data["C_inv"]);
  mat chol_C = Rcpp::as<mat>(data["chol_C"]);
  mat y = Rcpp::as<mat>(data["y"]);
  double s0_sigma = Rcpp::as<double>(prior["sigma_halfnorm_s0"]);
  double sd_gamma = Rcpp::as<double>(prior["gamma_sd"]);
  double tau_a = arma::datum::pi, lam_a = arma::datum::pi;
  if (prior.containsElementNamed("tau_prior") && Rcpp::as<Rcpp::List>(prior["tau_prior"]).containsElementNamed("params")) {
    Rcpp::List tp = Rcpp::as<Rcpp::List>(Rcpp::as<Rcpp::List>(prior["tau_prior"])["params"]);
    if (tp.containsElementNamed("log_scale")) tau_a = Rcpp::as<double>(tp["log_scale"]);
    else if (tp.containsElementNamed("a")) tau_a = Rcpp::as<double>(tp["a"]);
  }
  if (prior.containsElementNamed("lambda_prior") && Rcpp::as<Rcpp::List>(prior["lambda_prior"]).containsElementNamed("params")) {
    Rcpp::List lp = Rcpp::as<Rcpp::List>(Rcpp::as<Rcpp::List>(prior["lambda_prior"])["params"]);
    if (lp.containsElementNamed("log_scale")) lam_a = Rcpp::as<double>(lp["log_scale"]);
    else if (lp.containsElementNamed("a")) lam_a = Rcpp::as<double>(lp["a"]);
  }
  double s_u = ctrl.containsElementNamed("s_u") ? Rcpp::as<double>(ctrl["s_u"]) : 0.2;
  double s_tau = ctrl.containsElementNamed("s_tau") ? Rcpp::as<double>(ctrl["s_tau"]) : 0.1;
  double s_lambda = ctrl.containsElementNamed("s_lambda") ? Rcpp::as<double>(ctrl["s_lambda"]) : 0.1;
  double s_sigma = ctrl.containsElementNamed("s_sigma") ? Rcpp::as<double>(ctrl["s_sigma"]) : 0.1;
  bool use_gate = ctrl.containsElementNamed("use_gate") && Rcpp::as<bool>(ctrl["use_gate"]);
  double target_u = Rcpp::as<double>(adapt["target_u"]);
  double target_tau = Rcpp::as<double>(adapt["target_tau"]);
  double target_lambda = Rcpp::as<double>(adapt["target_lambda"]);
  double target_sigma = Rcpp::as<double>(adapt["target_sigma"]);
  double a = Rcpp::as<double>(adapt["a"]);
  double b = Rcpp::as<double>(adapt["b"]);
  double kappa = Rcpp::as<double>(adapt["kappa"]);
  Rcpp::NumericVector clamp_vec = Rcpp::as<Rcpp::NumericVector>(adapt["clamp"]);
  double clamp_lo = clamp_vec[0], clamp_hi = clamp_vec[1];

  int n_stored = n_iter / thin;
  Rcpp::List chain(n_stored);
  Rcpp::NumericVector acc_u_vec(n_iter), acc_tau_vec(n_iter), acc_lambda_vec(n_iter), acc_sigma_vec(n_iter);
  Rcpp::NumericVector s_u_vec(n_iter), s_tau_vec(n_iter), s_lambda_vec(n_iter), s_sigma_vec(n_iter);

  double log_s_u = std::log(s_u), log_s_tau = std::log(s_tau), log_s_lambda = std::log(s_lambda), log_s_sigma = std::log(s_sigma);
  const int n = (int) u.n_rows;
  const int K = (int) u.n_cols;
  const int p = (int) x.n_cols;
  mat acc_u = zeros<mat>(n, K);
  vec acc_tau = zeros<vec>(p);
  mat acc_lambda = zeros<mat>(K, p);
  vec acc_sigma = zeros<vec>(n);

  for (int t = 0; t < n_iter; t++) {
    s_u = std::exp(log_s_u);
    s_tau = std::exp(log_s_tau);
    s_lambda = std::exp(log_s_lambda);
    s_sigma = std::exp(log_s_sigma);
    do_one_step(u, beta, bt, lambda, tau, gamma, sigma,
                x, z, eta, C_inv, chol_C, y,
                s0_sigma, sd_gamma, s_u, s_tau, s_lambda, s_sigma,
                use_gate, tau_a, lam_a,
                acc_u, acc_tau, acc_lambda, acc_sigma);

    double acc_u_rate = arma::accu(acc_u) / (double) acc_u.n_elem;
    double acc_tau_rate = arma::accu(acc_tau) / (double) acc_tau.n_elem;
    double acc_lambda_rate = arma::accu(acc_lambda) / (double) acc_lambda.n_elem;
    double acc_sigma_rate = arma::accu(acc_sigma) / (double) acc_sigma.n_elem;
    acc_u_vec[t] = acc_u_rate;
    acc_tau_vec[t] = acc_tau_rate;
    acc_lambda_vec[t] = acc_lambda_rate;
    acc_sigma_vec[t] = acc_sigma_rate;
    s_u_vec[t] = std::exp(log_s_u);
    s_tau_vec[t] = std::exp(log_s_tau);
    s_lambda_vec[t] = std::exp(log_s_lambda);
    s_sigma_vec[t] = std::exp(log_s_sigma);

    double gamma_t = a / std::pow(b + (t + 1), kappa);
    log_s_u = std::max(clamp_lo, std::min(clamp_hi, log_s_u + gamma_t * (acc_u_rate - target_u)));
    log_s_tau = std::max(clamp_lo, std::min(clamp_hi, log_s_tau + gamma_t * (acc_tau_rate - target_tau)));
    log_s_lambda = std::max(clamp_lo, std::min(clamp_hi, log_s_lambda + gamma_t * (acc_lambda_rate - target_lambda)));
    log_s_sigma = std::max(clamp_lo, std::min(clamp_hi, log_s_sigma + gamma_t * (acc_sigma_rate - target_sigma)));

    if ((t + 1) % thin == 0) {
      int idx = (t + 1) / thin - 1;
      chain[idx] = Rcpp::List::create(
        Rcpp::Named("beta") = beta,
        Rcpp::Named("tau") = tau);
    }
  }

  Rcpp::IntegerVector iter = Rcpp::seq(1, n_iter);
  Rcpp::List acc_df = Rcpp::List::create(
    Rcpp::Named("iter") = iter,
    Rcpp::Named("acc_u") = acc_u_vec,
    Rcpp::Named("acc_tau") = acc_tau_vec,
    Rcpp::Named("acc_lambda") = acc_lambda_vec,
    Rcpp::Named("acc_sigma") = acc_sigma_vec);
  acc_df.attr("class") = "data.frame";
  acc_df.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, -n_iter);

  Rcpp::List steps_df = Rcpp::List::create(
    Rcpp::Named("iter") = iter,
    Rcpp::Named("s_u") = s_u_vec,
    Rcpp::Named("s_tau") = s_tau_vec,
    Rcpp::Named("s_lambda") = s_lambda_vec,
    Rcpp::Named("s_sigma") = s_sigma_vec);
  steps_df.attr("class") = "data.frame";
  steps_df.attr("row.names") = Rcpp::IntegerVector::create(NA_INTEGER, -n_iter);

  return Rcpp::List::create(
    Rcpp::Named("chain") = chain,
    Rcpp::Named("acc") = acc_df,
    Rcpp::Named("steps") = steps_df);
}
