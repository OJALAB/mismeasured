// src/core.cpp
// High-performance simulation step for SIMEX and MC-SIMEX
//
// Contains:
//   - IRLS GLM solver (Gaussian/Poisson/Binomial)
//   - Matrix exponentiation via eigendecomposition (for MC-SIMEX)
//   - Multinomial resampling (for MC-SIMEX)
//   - simex_sim_cpp: SIMEX simulation loop for continuous measurement error
//   - mcsimex_sim_cpp: MC-SIMEX simulation loop for misclassification

#include <RcppEigen.h>
#include <complex>
#include <random>

// [[Rcpp::depends(RcppEigen)]]

using Eigen::MatrixXd;
using Eigen::MatrixXcd;
using Eigen::VectorXd;
using Eigen::VectorXcd;
using Eigen::VectorXi;

// =========================================================================
// IRLS GLM solver
// =========================================================================
// dist_code: 1 = Gaussian (identity), 2 = Poisson (log), 3 = Binomial (logit)

// Inverse link functions
inline double mu_gaussian(double eta) { return eta; }
inline double mu_poisson(double eta)  { return std::exp(eta); }
inline double mu_binomial(double eta) { return 1.0 / (1.0 + std::exp(-eta)); }

// d mu / d eta
inline double mu_dot_gaussian(double)    { return 1.0; }
inline double mu_dot_poisson(double eta) { return std::exp(eta); }
inline double mu_dot_binomial(double eta) {
  double p = 1.0 / (1.0 + std::exp(-eta));
  return p * (1.0 - p);
}

// Variance function V(mu)
inline double var_gaussian(double)   { return 1.0; }
inline double var_poisson(double mu) { return mu; }
inline double var_binomial(double mu) { return mu * (1.0 - mu); }

// Deviance of the working model (up to the dispersion), used for the
// convergence test and for step-halving. y may be a proportion with prior
// weights (grouped binomial).
inline double xlogy_ratio(double y, double mu) {
  return (y > 0.0) ? y * std::log(y / mu) : 0.0;
}

double irls_deviance(const VectorXd& y, const VectorXd& eta,
                     const VectorXd& wt, int dist_code) {
  int n = y.size();
  double dev = 0.0;
  for (int i = 0; i < n; i++) {
    if (wt(i) == 0.0) continue;
    double d;
    if (dist_code == 1) {
      double r = y(i) - eta(i);
      d = r * r;
    } else if (dist_code == 2) {
      double mu = std::exp(eta(i));
      d = 2.0 * (xlogy_ratio(y(i), mu) - (y(i) - mu));
    } else {
      // log(mu) and log(1 - mu) computed stably from eta
      double log_mu  = (eta(i) > 0) ? -std::log1p(std::exp(-eta(i)))
                                    : eta(i) - std::log1p(std::exp(eta(i)));
      double log_1mu = (eta(i) > 0) ? -eta(i) - std::log1p(std::exp(-eta(i)))
                                    : -std::log1p(std::exp(eta(i)));
      double yi = y(i);
      double t1 = (yi > 0.0) ? yi * (std::log(yi) - log_mu) : 0.0;
      double t0 = (yi < 1.0) ? (1.0 - yi) * (std::log(1.0 - yi) - log_1mu) : 0.0;
      d = 2.0 * (t1 + t0);
    }
    dev += wt(i) * d;
  }
  return dev;
}

// IRLS with the starting values and stopping rule of stats::glm.fit:
// the start is eta = g(mustart) with mustart built from the response (no
// column of X is assumed to be an intercept; in the MC-SIMEX designs the
// first columns are dummies), iterations stop when the relative change in
// deviance is below `tol`, and a step is halved while it gives a
// non-finite or larger deviance. `converged` (optional) reports whether the
// stopping rule was met within `max_iter` iterations.
VectorXd irls_fit(const VectorXd& y, const MatrixXd& X,
                  int dist_code, const VectorXd& wt,
                  int max_iter = 100, double tol = 1e-10,
                  bool* converged = nullptr) {
  int n = X.rows();
  int p = X.cols();

  double (*mu_fn)(double);
  double (*mu_dot_fn)(double);
  double (*var_fn)(double);

  switch (dist_code) {
    case 1: mu_fn = mu_gaussian; mu_dot_fn = mu_dot_gaussian;
            var_fn = var_gaussian; break;
    case 2: mu_fn = mu_poisson;  mu_dot_fn = mu_dot_poisson;
            var_fn = var_poisson;  break;
    case 3: mu_fn = mu_binomial; mu_dot_fn = mu_dot_binomial;
            var_fn = var_binomial; break;
    default: Rcpp::stop("Unknown dist_code: %d", dist_code);
  }

  if (converged) *converged = true;

  // Gaussian / identity: weighted least squares, no iteration needed.
  if (dist_code == 1) {
    MatrixXd Xw = X.array().colwise() * wt.array();
    MatrixXd XtWX(p, p);
    VectorXd XtWy(p);
    XtWX.noalias() = Xw.transpose() * X;
    XtWy.noalias() = Xw.transpose() * y;
    return XtWX.ldlt().solve(XtWy);
  }

  // Start from the response, as glm.fit does (poisson: y + 0.1;
  // binomial: (wt * y + 0.5) / (wt + 1)).
  VectorXd eta(n);
  for (int i = 0; i < n; i++) {
    if (dist_code == 2) {
      eta(i) = std::log(y(i) + 0.1);
    } else {
      double m = (wt(i) * y(i) + 0.5) / (wt(i) + 1.0);
      eta(i) = std::log(m / (1.0 - m));
    }
  }

  VectorXd beta = VectorXd::Zero(p);
  VectorXd w_irls(n), z_irls(n);
  double dev_old = irls_deviance(y, eta, wt, dist_code);
  bool have_beta = false;
  bool conv = false;

  for (int iter = 0; iter < max_iter; iter++) {
    for (int i = 0; i < n; i++) {
      double mu_i  = mu_fn(eta(i));
      double md    = mu_dot_fn(eta(i));
      double v     = var_fn(mu_i);
      w_irls(i)    = wt(i) * md * md / std::max(v, 1e-300);
      z_irls(i)    = eta(i) + (y(i) - mu_i) / std::max(std::abs(md), 1e-300);
    }

    MatrixXd Xw = X.array().colwise() * w_irls.array();
    MatrixXd XtWX(p, p);
    VectorXd XtWz(p);
    XtWX.noalias() = Xw.transpose() * X;
    XtWz.noalias() = Xw.transpose() * z_irls;

    VectorXd beta_new = XtWX.ldlt().solve(XtWz);
    VectorXd eta_new = X * beta_new;
    double dev = irls_deviance(y, eta_new, wt, dist_code);

    // Step-halving: the first step has no previous coefficients to fall
    // back on, so it is only halved from the second iteration on.
    if (have_beta) {
      int halvings = 0;
      while ((!std::isfinite(dev) || dev > dev_old * (1.0 + 1e-8) + 1e-8) &&
             halvings < 30) {
        beta_new = 0.5 * (beta_new + beta);
        eta_new = X * beta_new;
        dev = irls_deviance(y, eta_new, wt, dist_code);
        halvings++;
      }
    }
    if (!std::isfinite(dev)) {
      // No usable step: keep the last finite iterate and report failure.
      break;
    }

    beta = beta_new;
    eta = eta_new;
    have_beta = true;

    if (std::abs(dev - dev_old) / (std::abs(dev) + 0.1) < tol) {
      conv = true;
      break;
    }
    dev_old = dev;
  }

  if (converged) *converged = conv;
  return beta;
}


// One R warning for all simulated refits that did not converge.
void warn_not_converged(int n_failed, int n_total) {
  if (n_failed > 0) {
    Rcpp::warning(
      "The GLM fit did not converge in %d of %d simulated refits; "
      "the SIMEX estimates may be unreliable.", n_failed, n_total);
  }
}


// =========================================================================
// Matrix exponentiation: Pi^lambda via eigendecomposition
// =========================================================================
// Pi = V * diag(d) * V^{-1}  =>  Pi^lambda = V * diag(d^lambda) * V^{-1}

MatrixXd validate_transition_matrix(const MatrixXd& P,
                                    const char* context) {
  const double neg_tol = 1e-10;
  const double col_tol = 1e-6;
  int K = P.rows();
  if (P.cols() != K) Rcpp::stop("%s must be square.", context);

  MatrixXd out = P;
  for (int j = 0; j < K; j++) {
    double colsum = 0.0;
    for (int i = 0; i < K; i++) {
      double val = out(i, j);
      if (!std::isfinite(val)) {
        Rcpp::stop("%s contains non-finite entries.", context);
      }
      if (val < -neg_tol) {
        Rcpp::stop("%s contains negative probabilities.", context);
      }
      if (val < 0.0) val = 0.0;
      out(i, j) = val;
      colsum += val;
    }
    if (!std::isfinite(colsum) || colsum <= neg_tol) {
      Rcpp::stop("%s contains an invalid probability column.", context);
    }
    if (std::abs(colsum - 1.0) > col_tol) {
      Rcpp::stop("%s columns must sum to one.", context);
    }
    out.col(j) /= colsum;
  }

  return out;
}

MatrixXd mat_power(const MatrixXd& Pi, double lambda) {
  int K = Pi.rows();
  MatrixXd Pi_valid = validate_transition_matrix(Pi, "Misclassification matrix");
  if (lambda == 0.0) return MatrixXd::Identity(K, K);
  if (lambda == 1.0) return Pi_valid;

  double lambda_round = std::round(lambda);
  if (std::abs(lambda - lambda_round) < 1e-12 && lambda_round >= 1.0) {
    MatrixXd Pp = MatrixXd::Identity(K, K);
    for (int p = 0; p < static_cast<int>(lambda_round); p++) {
      Pp = (Pp * Pi_valid).eval();
    }
    return validate_transition_matrix(Pp, "Powered misclassification matrix");
  }

  Eigen::EigenSolver<MatrixXd> es(Pi_valid);
  MatrixXcd V = es.eigenvectors();
  VectorXcd d = es.eigenvalues();

  VectorXcd d_pow(K);
  for (int k = 0; k < K; k++) {
    d_pow(k) = std::pow(d(k), lambda);
  }

  MatrixXcd P_complex = V * d_pow.asDiagonal() * V.inverse();
  MatrixXd P_real = P_complex.real();

  double imag_scale = 0.0;
  double real_scale = 0.0;
  for (int j = 0; j < K; j++) {
    for (int i = 0; i < K; i++) {
      imag_scale = std::max(imag_scale, std::abs(P_complex(i, j).imag()));
      real_scale = std::max(real_scale, std::abs(P_real(i, j)));
    }
  }
  if (!std::isfinite(imag_scale) ||
      imag_scale > 1e-8 * std::max(1.0, real_scale)) {
    Rcpp::stop("Pi^lambda has a non-negligible imaginary part.");
  }

  return validate_transition_matrix(P_real, "Powered misclassification matrix");
}


// =========================================================================
// Multinomial resampling: sample z from column k of Pi^lambda
// =========================================================================

VectorXi resample_z(const VectorXi& z_hat, const MatrixXd& Pi_lam,
                    std::mt19937& rng) {
  int n = z_hat.size();
  int K = Pi_lam.rows();
  VectorXi z_new(n);
  std::uniform_real_distribution<double> unif(0.0, 1.0);

  for (int i = 0; i < n; i++) {
    int k = z_hat(i);
    double u = unif(rng);
    double cumprob = 0.0;
    int cat = K - 1;
    for (int j = 0; j < K; j++) {
      cumprob += Pi_lam(j, k);
      if (u <= cumprob) { cat = j; break; }
    }
    z_new(i) = cat;
  }
  return z_new;
}


// =========================================================================
// Build design matrix [dummies(z, K-1), x] for MC-SIMEX
// =========================================================================

MatrixXd build_design(const VectorXi& z, const MatrixXd& x, int K) {
  int n = z.size();
  int s = K - 1;
  int r = x.cols();
  int p = s + r;
  MatrixXd xi(n, p);

  for (int k = 0; k < s; k++) {
    for (int i = 0; i < n; i++) {
      xi(i, k) = (z(i) == k + 1) ? 1.0 : 0.0;
    }
  }
  xi.rightCols(r) = x;
  return xi;
}


// =========================================================================
// MC-SIMEX simulation step (exported to R)
// =========================================================================
// Returns matrix of dimension (B * n_lambda) x p

// [[Rcpp::export]]
Rcpp::NumericMatrix mcsimex_sim_cpp(
    Rcpp::NumericVector y_r,
    Rcpp::IntegerVector z_hat_r,
    Rcpp::NumericMatrix x_r,
    Rcpp::NumericMatrix Pi_r,
    int K,
    int dist_code,
    Rcpp::NumericVector lambda_r,
    int B,
    Rcpp::NumericVector wt_r,
    unsigned int seed) {

  int n = y_r.size();
  int r = x_r.ncol();
  int s = K - 1;
  int p = s + r;
  int n_lambda = lambda_r.size();

  Eigen::Map<VectorXd> y(y_r.begin(), n);
  Eigen::Map<VectorXi> z_hat(z_hat_r.begin(), n);
  Eigen::Map<MatrixXd> x(x_r.begin(), n, r);
  Eigen::Map<MatrixXd> Pi(Pi_r.begin(), K, K);
  Eigen::Map<VectorXd> wt(wt_r.begin(), n);

  // Pre-compute Pi^lambda for each lambda
  std::vector<MatrixXd> Pi_powers(n_lambda);
  for (int l = 0; l < n_lambda; l++) {
    Pi_powers[l] = mat_power(Pi, lambda_r[l]);
  }

  Rcpp::NumericMatrix result(n_lambda * B, p);
  std::mt19937 rng(seed);
  int n_failed = 0;

  for (int l = 0; l < n_lambda; l++) {
    const MatrixXd& Pi_lam = Pi_powers[l];

    for (int b = 0; b < B; b++) {
      VectorXi z_sim = resample_z(z_hat, Pi_lam, rng);
      MatrixXd xi = build_design(z_sim, x, K);
      bool ok = true;
      VectorXd beta = irls_fit(y, xi, dist_code, wt, 100, 1e-10, &ok);
      if (!ok) n_failed++;

      int row = l * B + b;
      for (int j = 0; j < p; j++) {
        result(row, j) = beta(j);
      }
    }

    Rcpp::checkUserInterrupt();
  }

  warn_not_converged(n_failed, n_lambda * B);
  return result;
}


// =========================================================================
// Multi-variable MC-SIMEX simulation step (exported to R)
// =========================================================================
// Handles multiple misclassified covariates, optionally with response
// misclassification.
//
// z_list:      list of integer vectors (0-based factor codes), one per mc covariate
// Pi_list:     list of K_j x K_j misclassification matrices for covariates
// K_vec:       integer vector of number of levels per mc covariate
// x_r:         other covariates matrix (n x r), including intercept
// y_z_hat_r:   0-based factor codes for the response (or empty if no response mc)
// Pi_y_r:      misclassification matrix for the response (or 0x0 if none)
// K_y:         number of response levels (0 if no response mc)
//
// Design matrix: [dummies_z1(K1-1) | dummies_z2(K2-1) | ... | x_other]
// Returns matrix of dimension (B * n_lambda) x p

// [[Rcpp::export]]
Rcpp::NumericMatrix mcsimex_multi_sim_cpp(
    Rcpp::NumericVector y_r,
    Rcpp::List z_list,
    Rcpp::List Pi_list,
    Rcpp::IntegerVector K_vec,
    Rcpp::NumericMatrix x_r,
    int dist_code,
    Rcpp::NumericVector lambda_r,
    int B,
    Rcpp::NumericVector wt_r,
    unsigned int seed,
    Rcpp::IntegerVector y_z_hat_r,
    Rcpp::NumericMatrix Pi_y_r,
    int K_y) {

  int n = y_r.size();
  int n_mc = z_list.size();
  int r = x_r.ncol();
  int n_lambda = lambda_r.size();
  bool has_response_mc = (K_y > 0);

  // Compute total dummy columns: sum(K_j - 1)
  int total_dummies = 0;
  for (int j = 0; j < n_mc; j++) {
    total_dummies += K_vec[j] - 1;
  }
  int p = total_dummies + r;

  Eigen::Map<VectorXd> y(y_r.begin(), n);
  Eigen::Map<MatrixXd> x(x_r.begin(), n, r);
  Eigen::Map<VectorXd> wt(wt_r.begin(), n);

  // Map covariate z vectors and Pi matrices
  std::vector<Eigen::Map<VectorXi>> z_hats;
  std::vector<Eigen::Map<MatrixXd>> Pis;
  z_hats.reserve(n_mc);
  Pis.reserve(n_mc);

  for (int j = 0; j < n_mc; j++) {
    Rcpp::IntegerVector zj = z_list[j];
    Rcpp::NumericMatrix Pj = Pi_list[j];
    z_hats.push_back(Eigen::Map<VectorXi>(zj.begin(), n));
    Pis.push_back(Eigen::Map<MatrixXd>(Pj.begin(), K_vec[j], K_vec[j]));
  }

  // Map response mc data if present
  VectorXi y_z_hat;
  MatrixXd Pi_y;
  if (has_response_mc) {
    y_z_hat = Eigen::Map<VectorXi>(y_z_hat_r.begin(), n);
    Pi_y = Eigen::Map<MatrixXd>(Pi_y_r.begin(), K_y, K_y);
  }

  // Pre-compute Pi^lambda for each (covariate, lambda)
  std::vector<std::vector<MatrixXd>> Pi_powers(n_mc);
  for (int j = 0; j < n_mc; j++) {
    Pi_powers[j].resize(n_lambda);
    for (int l = 0; l < n_lambda; l++) {
      Pi_powers[j][l] = mat_power(MatrixXd(Pis[j]), lambda_r[l]);
    }
  }

  // Pre-compute Pi_y^lambda if response mc
  std::vector<MatrixXd> Pi_y_powers;
  if (has_response_mc) {
    Pi_y_powers.resize(n_lambda);
    for (int l = 0; l < n_lambda; l++) {
      Pi_y_powers[l] = mat_power(Pi_y, lambda_r[l]);
    }
  }

  Rcpp::NumericMatrix result(n_lambda * B, p);
  std::mt19937 rng(seed);
  int n_failed = 0;

  for (int l = 0; l < n_lambda; l++) {
    for (int b = 0; b < B; b++) {
      // Resample response if response mc is present
      VectorXd y_sim = y;
      if (has_response_mc) {
        VectorXi y_resampled = resample_z(y_z_hat, Pi_y_powers[l], rng);
        for (int i = 0; i < n; i++) {
          y_sim(i) = static_cast<double>(y_resampled(i));
        }
      }

      // Build design matrix: resample each mc covariate, create dummies
      MatrixXd xi(n, p);

      int col_offset = 0;
      for (int j = 0; j < n_mc; j++) {
        int Kj = K_vec[j];
        int sj = Kj - 1;
        VectorXi z_sim = resample_z(z_hats[j], Pi_powers[j][l], rng);

        // Write dummies for variable j
        for (int k = 0; k < sj; k++) {
          for (int i = 0; i < n; i++) {
            xi(i, col_offset + k) = (z_sim(i) == k + 1) ? 1.0 : 0.0;
          }
        }
        col_offset += sj;
      }

      // Copy other covariates
      xi.rightCols(r) = x;

      bool ok = true;
      VectorXd beta = irls_fit(y_sim, xi, dist_code, wt, 100, 1e-10, &ok);
      if (!ok) n_failed++;

      int row = l * B + b;
      for (int jj = 0; jj < p; jj++) {
        result(row, jj) = beta(jj);
      }
    }

    Rcpp::checkUserInterrupt();
  }

  warn_not_converged(n_failed, n_lambda * B);
  return result;
}


// =========================================================================
// SIMEX simulation step for continuous measurement error (exported to R)
// =========================================================================
// X_r:          full model matrix (n x p) from the naive model
// simex_cols_r: 0-based column indices in X corresponding to SIMEXvariables
// me_r:         measurement error SDs (n x n_simex_vars)
//
// For each (lambda, b):
//   X_sim = X + sqrt(lambda) * N(0,1) * me  (only in simex columns)
//   fit IRLS on (y, X_sim)

// Compute GLM model-based vcov = (X'WX)^{-1} * phi at given beta
// Uses the same link/variance functions as irls_fit
MatrixXd glm_vcov(const VectorXd& beta, const MatrixXd& X,
                  const VectorXd& y, int dist_code,
                  const VectorXd& wt) {
  int n = X.rows();
  int p = X.cols();

  double (*mu_fn)(double);
  double (*mu_dot_fn)(double);
  double (*var_fn)(double);

  switch (dist_code) {
    case 1: mu_fn = mu_gaussian; mu_dot_fn = mu_dot_gaussian;
            var_fn = var_gaussian; break;
    case 2: mu_fn = mu_poisson;  mu_dot_fn = mu_dot_poisson;
            var_fn = var_poisson;  break;
    case 3: mu_fn = mu_binomial; mu_dot_fn = mu_dot_binomial;
            var_fn = var_binomial; break;
    default: mu_fn = mu_gaussian; mu_dot_fn = mu_dot_gaussian;
             var_fn = var_gaussian; break;
  }

  VectorXd eta = X * beta;
  VectorXd w_irls(n);
  double wt_sum = 0;
  double pearson_sum = 0;

  for (int i = 0; i < n; i++) {
    double mu_i = mu_fn(eta(i));
    double md = mu_dot_fn(eta(i));
    double v = var_fn(mu_i);
    w_irls(i) = wt(i) * md * md / std::max(v, 1e-10);
    wt_sum += wt(i);

    double resid = (y(i) - mu_i) / std::max(std::sqrt(v), 1e-10);
    pearson_sum += wt(i) * resid * resid;
  }

  MatrixXd XtWX = (X.array().colwise() * w_irls.array()).matrix().transpose() * X;
  MatrixXd XtWX_inv = XtWX.ldlt().solve(MatrixXd::Identity(p, p));

  // Dispersion: 1 for Poisson/Binomial, Pearson estimate for Gaussian.
  // The weights are frequency weights, so the residual degrees of freedom
  // are sum(wt) - p (n - p without weights), as for the expanded data;
  // stats::glm divides by the number of rows minus p instead.
  double df = wt_sum - p;
  if (df <= 0) df = n - p;
  double phi = (dist_code == 1) ? pearson_sum / df : 1.0;

  return XtWX_inv * phi;
}


// Classical additive error only: X_sim = X + sqrt(lambda) * N(0, 1) * sd.
// A non-zero error mean is removed from the variable in R before this is
// called; Berkson error is not supported (remeasurement does not correct it).

// [[Rcpp::export]]
Rcpp::List simex_sim_cpp(
    Rcpp::NumericVector y_r,
    Rcpp::NumericMatrix X_r,
    Rcpp::IntegerVector simex_cols_r,
    Rcpp::NumericMatrix me_r,
    int dist_code,
    Rcpp::NumericVector lambda_r,
    int B,
    Rcpp::NumericVector wt_r,
    unsigned int seed) {

  int n = y_r.size();
  int p = X_r.ncol();
  int n_lambda = lambda_r.size();
  int n_simex = simex_cols_r.size();

  Eigen::Map<VectorXd> y(y_r.begin(), n);
  Eigen::Map<MatrixXd> X(X_r.begin(), n, p);
  Eigen::Map<VectorXd> wt(wt_r.begin(), n);

  // Map measurement error matrix
  Eigen::Map<MatrixXd> me(me_r.begin(), n, n_simex);

  // Copy simex column indices
  std::vector<int> scols(n_simex);
  for (int j = 0; j < n_simex; j++) {
    scols[j] = simex_cols_r[j];
  }

  Rcpp::NumericMatrix result(n_lambda * B, p);
  // Accumulated model vcov per lambda: stored as n_lambda rows x p*p columns
  Rcpp::NumericMatrix vcov_acc(n_lambda, p * p);

  std::mt19937 rng(seed);
  int n_failed = 0;
  std::normal_distribution<double> rnorm(0.0, 1.0);

  for (int l = 0; l < n_lambda; l++) {
    double sqrt_lam = std::sqrt(lambda_r[l]);
    MatrixXd vcov_sum = MatrixXd::Zero(p, p);

    for (int b = 0; b < B; b++) {
      // Copy model matrix and add noise to SIMEX columns
      MatrixXd X_sim = X;

      for (int j = 0; j < n_simex; j++) {
        int col = scols[j];
        for (int i = 0; i < n; i++) {
          X_sim(i, col) += sqrt_lam * rnorm(rng) * me(i, j);
        }
      }

      bool ok = true;
      VectorXd beta = irls_fit(y, X_sim, dist_code, wt, 100, 1e-10, &ok);
      if (!ok) n_failed++;

      int row = l * B + b;
      for (int jj = 0; jj < p; jj++) {
        result(row, jj) = beta(jj);
      }

      // Accumulate model vcov from this replicate
      vcov_sum += glm_vcov(beta, X_sim, y, dist_code, wt);
    }

    // Store average vcov for this lambda
    MatrixXd vcov_avg = vcov_sum / B;
    for (int j = 0; j < p * p; j++) {
      vcov_acc(l, j) = vcov_avg(j % p, j / p);
    }

    Rcpp::checkUserInterrupt();
  }

  warn_not_converged(n_failed, n_lambda * B);
  return Rcpp::List::create(
    Rcpp::Named("theta") = result,
    Rcpp::Named("vcov_model") = vcov_acc
  );
}
