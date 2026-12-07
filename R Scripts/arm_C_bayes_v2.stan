// Arm C: hierarchical Bayesian model for lab values with within-patient dependence.
//
// v2 (OU reparameterization): same model as arm_C_bayes.stan, different sampling geometry.
//   For an exponential/OU kernel only kappa_k = sd_r_k^2 / ell_k is well identified from a path (Zhang 2004);
//   (sd_r_k, ell_k) lie on a ridge. v2 samples log_kappa_k and log_ell_k directly and derives
//   sd_r_k = sqrt(kappa_k * ell_k). Priors are unchanged: log sd_r_k ~ N(mu_lr, tau_lr) (now centered;
//   K lab types are data-rich, so centering should be fine) and ell_k ~ inv_gamma(ell_a, ell_b).
//   Jacobian: (log_kappa, log_ell) -> (log sd_r, log_ell) has constant determinant 1/2 (dropped);
//   the inverse-gamma density on ell needs + log_ell because the parameter is log_ell.
//   Data block is identical, so the R driver needs no changes (point STAN_FILE at this file).
// Fitted on standardized values z = (valuenum - mu_k) / sd_k per lab type k (a linear map, so the model
// stays a Gaussian on the raw scale, like Arm A; see the R driver's header).
//
//   z_n = alpha_k + x_i' beta_k             covariates (COPD, age group, gender) shift each lab type's mean
//       + a_{i, c(k)}                       patient effect per lab CATEGORY, correlated across categories
//       + e_{i,k}                           patient effect specific to this lab type
//       + r_n                               Ornstein-Uhlenbeck (continuous-time AR(1)) residual per series
//       + noise_n                           independent N(0, sd_n_k) measurement error
//   r_first ~ N(0, sd_r_k);  r_t | r_{t-1} ~ N(rho r_{t-1}, sd_r_k sqrt(1 - rho^2)),  rho = exp(-gap_hours / ell_k)
//
// Partial pooling: beta_k, sd_e_k, sd_r_k and sd_n_k are drawn from population distributions across
// lab types; ell_k has an inverse-gamma prior calibrated to the driver's length-scale bounds.
//
// Parallelism: the likelihood is split by PATIENT with reduce_sum (threads within each chain). Rows are sorted
// by patient, so a chunk of patients is one contiguous block of rows and every series stays inside one chunk.
// A scalar Kalman filter marginalizes the latent OU state plus measurement error. First rows reset the
// state to mean 0 and variance sd_r^2, independently of dt and ell.
functions {
  real partial_sum(array[] int pslice, int start, int end,
                   vector z, array[] int item, array[] int ser, array[] int idx_a, array[] int idx_xb,
                   array[] int pstart, array[] int pend, vector dt, vector first,
                   vector alpha, vector a_vec, vector eff, vector xb, vector sd_r, vector sd_n, vector ell) {
    int lo = pstart[start];
    int hi = pend[end];
    real lp = 0;
    real mhat = 0;
    real Phat = 0;
    for (n in lo:hi) {
      int k = item[n];
      real m = z[n] - (alpha[k] + a_vec[idx_a[n]] + eff[ser[n]] + xb[idx_xb[n]]);
      real mu = 0;
      real P = square(sd_r[k]);
      real S;
      real gain;
      if (first[n] == 0) {
        real rho = exp(-dt[n] / ell[k]);
        mu = rho * mhat;
        // -expm1 avoids cancellation when dt is small relative to ell.
        P = square(rho) * Phat + square(sd_r[k]) * (-expm1(-2 * dt[n] / ell[k]));
      }
      S = P + square(sd_n[k]);
      lp += normal_lpdf(m | mu, sqrt(S));
      gain = P / S;
      mhat = mu + gain * (m - mu);
      Phat = (1 - gain) * P;
    }
    return lp;
  }
}
data {
  int<lower=1> N;                       // lab values, sorted by patient, series, time
  int<lower=1> I;                       // patients (all, for covariates and patient effects)
  int<lower=1> K;                       // lab types
  int<lower=1> C;                       // lab categories
  int<lower=1> S;                       // series = (patient, lab type)
  int<lower=0> P;                       // patient covariates
  vector[N] z;
  array[N] int<lower=1, upper=I> pat;
  array[N] int<lower=1, upper=K> item;
  array[N] int<lower=1, upper=S> ser;
  array[K] int<lower=1, upper=C> cat;
  matrix[I, P] X;
  array[S] int<lower=1, upper=K> ser_item;
  vector<lower=0>[N] dt;                // hours since predecessor (floored upstream); 1 for first values
  vector<lower=0, upper=1>[N] first;     // 1 for the first value of each series, 0 otherwise
  int<lower=1> Ip;                      // patients that have rows
  array[Ip] int<lower=1, upper=N> pstart;
  array[Ip] int<lower=1, upper=N> pend;
  int<lower=1> grainsize;
  real<lower=0> ell_a;
  real<lower=0> ell_b;
}
transformed data {
  array[N] int idx_a;
  array[N] int idx_xb;
  array[Ip] int pslice;
  for (n in 1:N) {
    idx_a[n] = (pat[n] - 1) * C + cat[item[n]];   // column-major index into a[C, I]
    idx_xb[n] = (item[n] - 1) * I + pat[n];       // column-major index into (X * beta)[I, K]
  }
  for (p in 1:Ip) pslice[p] = p;
}
parameters {
  vector[K] alpha;
  vector[P] beta_mu;
  vector<lower=0>[P] beta_tau;
  matrix[P, K] beta_raw;
  vector<lower=0>[C] sd_a;
  cholesky_factor_corr[C] L_a;
  matrix[C, I] a_raw;
  real mu_le;
  real<lower=0> tau_le;
  vector[K] le_raw;
  vector[S] e_raw;
  real mu_lr;
  real<lower=0> tau_lr;
  vector[K] log_kappa;                  // log(sd_r^2 / ell): the well-identified OU combination
  real mu_ln;
  real<lower=0> tau_ln;
  vector[K] ln_raw;
  vector[K] log_ell;
}
transformed parameters {
  matrix[P, K] beta = rep_matrix(beta_mu, K) + diag_pre_multiply(beta_tau, beta_raw);
  vector[K] sd_e = exp(mu_le + tau_le * le_raw);
  vector[K] ell = exp(log_ell);
  vector[K] sd_r = exp(0.5 * (log_kappa + log_ell));
  vector[K] sd_n = exp(mu_ln + tau_ln * ln_raw);
}
model {
  vector[C * I] a_vec = to_vector(diag_pre_multiply(sd_a, L_a) * a_raw);
  vector[S] eff = sd_e[ser_item] .* e_raw;
  vector[I * K] xb = P > 0 ? to_vector(X * beta) : rep_vector(0, I * K);
  target += reduce_sum(partial_sum, pslice, grainsize, z, item, ser, idx_a, idx_xb, pstart, pend, dt, first,
                       alpha, a_vec, eff, xb, sd_r, sd_n, ell);

  alpha ~ normal(0, 1);
  beta_mu ~ normal(0, 1);
  beta_tau ~ normal(0, 0.5);
  to_vector(beta_raw) ~ std_normal();
  sd_a ~ normal(0, 0.5);
  L_a ~ lkj_corr_cholesky(2);
  to_vector(a_raw) ~ std_normal();
  mu_le ~ normal(-1, 1);
  tau_le ~ normal(0, 1);
  le_raw ~ std_normal();
  e_raw ~ std_normal();
  mu_lr ~ normal(-0.5, 1);
  tau_lr ~ normal(0, 1);
  // Same prior as v1 (log sd_r ~ N(mu_lr, tau_lr)), stated on the derived log sd_r; Jacobian is constant.
  target += normal_lpdf(0.5 * (log_kappa + log_ell) | mu_lr, tau_lr);
  mu_ln ~ normal(-1, 1);
  tau_ln ~ normal(0, 1);
  ln_raw ~ std_normal();
  // Same inverse-gamma prior on ell as v1, plus the log-Jacobian because the sampled parameter is log_ell.
  target += inv_gamma_lpdf(ell | ell_a, ell_b) + sum(log_ell);
}
