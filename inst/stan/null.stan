// H0: constant baseline, no intervention effect.
functions {
#include /include/filter.stan
}
data {
  int<lower=2> T;
  vector[T] y;
#include /include/priors_data.stan
}
transformed data {
  array[T] int observed = rep_array(1, T);
  vector[T] no_effect = rep_vector(0, T);
}
parameters {
  real mu;
  real<lower=0, upper=1> phi01;
  real logS;
  real<lower=0, upper=1> R;
}
transformed parameters {
  real<lower=0, upper=phi_max> phi = phi_max * phi01;
  real<lower=0> S = exp(logS);
  real<lower=0> tau = S * sqrt(R);
  real<lower=0> sigma_obs = S * sqrt(1 - R);
}
model {
  target += normal_lpdf(mu | 0, prior_mu_sd);
  target += beta_lpdf(phi01 | prior_phi_a, prior_phi_b);
  target += normal_lpdf(logS | prior_logS_mean, prior_logS_sd);
  target += beta_lpdf(R | prior_R_a, prior_R_b);
  if (use_likelihood == 1)
    target += mr_ar1_lpdf(y | observed, no_effect, mu, phi, tau, sigma_obs);
}
generated quantities {
  vector[T] level = mr_ar1_ffbs_rng(y, observed, no_effect, mu, phi, tau, sigma_obs);
  vector[T] effect = no_effect;
}
