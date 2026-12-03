// Endpoint power curve and transient pulse, separately or together.
functions {
#include /include/filter.stan
#include /include/power_functions.stan
}
data {
  int<lower=2> T;
  vector[T] y;
  vector<lower=0, upper=1>[T] x;
  int<lower=0, upper=1> has_endpoint;
  int<lower=0, upper=1> has_pulse;
  int<lower=-1, upper=1> endpoint_direction;
#include /include/priors_data.stan
  real<lower=0> prior_u_a;
  real<lower=0> prior_u_b;
  real<lower=0> endpoint_scale;
  real<lower=0> endpoint_df;
  real<lower=0> pulse_sd;
}
transformed data {
  array[T] int observed = rep_array(1, T);
  if (!has_endpoint && !has_pulse)
    reject("Use the flat model when both coefficients are zero.");
}
parameters {
  real mu;
  real<lower=0, upper=1> phi01;
  real logS;
  real<lower=0, upper=1> R;
  real<lower=0, upper=1> u;
  // An unrestricted delta, or log(|delta|) for a directional endpoint.
  // When present, the pulse coefficient is always the last entry.
  vector[has_endpoint + has_pulse] coefficients;
}
transformed parameters {
  real phi = phi_max * phi01;
  real S = exp(logS);
  real delta = 0;
  real beta = 0;
  real A;
  real B;
  vector[T] effect;
  if (has_endpoint) {
    if (endpoint_direction == 0)
      delta = coefficients[1];
    else
      delta = endpoint_direction * exp(coefficients[1]);
  }
  if (has_pulse)
    beta = coefficients[has_endpoint + 1];
  A = S * delta;
  B = S * beta;
  for (t in 1:T) {
    real z = power_endpoint_fraction(x[t], u);
    effect[t] = A * z + B * (4 * z * (1 - z));
  }
}
model {
  target += normal_lpdf(mu | 0, prior_mu_sd);
  target += beta_lpdf(phi01 | prior_phi_a, prior_phi_b);
  target += normal_lpdf(logS | prior_logS_mean, prior_logS_sd);
  target += beta_lpdf(R | prior_R_a, prior_R_b);
  target += beta_lpdf(u | prior_u_a, prior_u_b);
  if (has_endpoint) {
    target += student_t_lpdf(delta | endpoint_df, 0, endpoint_scale);
    if (endpoint_direction != 0)
      // Truncate a symmetric t and transform from log magnitude.
      target += log(2.0) + coefficients[1];
  }
  if (has_pulse)
    target += normal_lpdf(beta | 0, pulse_sd);
  if (use_likelihood)
    target += mr_ar1_lpdf(y | observed, effect, mu, phi, S * sqrt(R), S * sqrt(1 - R));
}
generated quantities {
  vector[T] level = mr_ar1_ffbs_rng(y, observed, effect, mu, phi, S * sqrt(R), S * sqrt(1 - R));
  real rho1 = R * phi;
}
