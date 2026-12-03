// H1: constant baseline plus an endpoint-normalized power-curve intervention effect.
functions {
#include /include/filter.stan
#include /include/power_functions.stan
}
data {
  int<lower=2> T;
  vector[T] y;
  vector<lower=0, upper=1>[T] x;   // relative post time s_t / H (0 before, 1 at the last observation)
  real<lower=0> g;                 // T * r^2 / 4
#include /include/priors_data.stan
  real<lower=0> prior_u_a;
  real<lower=0> prior_u_b;
}
transformed data {
  array[T] int observed = rep_array(1, T);
}
parameters {
  real mu;
  real<lower=0, upper=1> phi01;
  real logS;
  real<lower=0, upper=1> R;
  real<lower=0, upper=1> u;
  real z;                          // A = S * sqrt(g / q) * z
}
transformed parameters {
  real<lower=0, upper=phi_max> phi = phi_max * phi01;
  real<lower=0> S = exp(logS);
  real<lower=0> tau = S * sqrt(R);
  real<lower=0> sigma_obs = S * sqrt(1 - R);
  vector[T] shape;
  real q;
  real A;
  for (t in 1:T) shape[t] = power_endpoint_fraction(x[t], u);
  q = endpoint_information(shape, phi, R);
  if (q <= 0) reject("The endpoint information q must be positive.");
  A = exp(logS + 0.5 * (log(g) - log(q))) * z;
}
model {
  target += beta_lpdf(u | prior_u_a, prior_u_b);
  target += normal_lpdf(mu | 0, prior_mu_sd);
  target += beta_lpdf(phi01 | prior_phi_a, prior_phi_b);
  target += normal_lpdf(logS | prior_logS_mean, prior_logS_sd);
  target += beta_lpdf(R | prior_R_a, prior_R_b);
  target += std_normal_lpdf(z);
  if (use_likelihood == 1)
    target += mr_ar1_lpdf(y | observed, A * shape, mu, phi, tau, sigma_obs);
}
generated quantities {
  vector[T] level = mr_ar1_ffbs_rng(y, observed, A * shape, mu, phi, tau, sigma_obs);
  vector[T] effect = A * shape;
  real delta = A / S;
  real rho1 = R * phi;
}
