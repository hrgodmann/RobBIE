real mr_ar1_lpdf(vector y, array[] int observed, vector m,
                 real mu, real phi, real tau, real sigma_obs) {
  int T = num_elements(y);
  real q = square(tau) * (1 - square(phi));
  real h = square(sigma_obs);
  real a = 0;
  real P = square(tau);
  real ll = 0;

  for (t in 1:T) {
    if (observed[t] == 1) {
      real v = y[t] - mu - m[t] - a;
      real F = P + h;
      real K = P / F;
      ll += normal_lpdf(v | 0, sqrt(F));
      a += K * v;
      P *= h / F;
    }
    a = phi * a;
    P = square(phi) * P + q;
  }

  return ll;
}

vector mr_ar1_pointwise(vector y, array[] int observed, vector m,
                        real mu, real phi, real tau, real sigma_obs) {
  int T = num_elements(y);
  real q = square(tau) * (1 - square(phi));
  real h = square(sigma_obs);
  real a = 0;
  real P = square(tau);
  vector[T] ll = rep_vector(0, T);

  for (t in 1:T) {
    if (observed[t] == 1) {
      real v = y[t] - mu - m[t] - a;
      real F = P + h;
      real K = P / F;
      ll[t] = normal_lpdf(v | 0, sqrt(F));
      a += K * v;
      P *= h / F;
    }
    a = phi * a;
    P = square(phi) * P + q;
  }

  return ll;
}

vector mr_ar1_ffbs_rng(vector y, array[] int observed, vector m,
                       real mu, real phi, real tau, real sigma_obs) {
  int T = num_elements(y);
  real q = square(tau) * (1 - square(phi));
  real h = square(sigma_obs);
  real a = 0;
  real P = square(tau);
  vector[T] a_f;
  vector[T] P_f;

  for (t in 1:T) {
    if (observed[t] == 1) {
      real v = y[t] - mu - m[t] - a;
      real F = P + h;
      real K = P / F;
      a += K * v;
      P *= h / F;
    }
    a_f[t] = a;
    P_f[t] = P;
    a = phi * a;
    P = square(phi) * P + q;
  }

  vector[T] x;
  x[T] = a_f[T] + sqrt(P_f[T]) * std_normal_rng();
  for (s in 1:(T - 1)) {
    int t = T - s;
    if (P_f[t] == 0) {
      x[t] = a_f[t];
    } else {
      // Conditional moments using the predicted variance, including the q = 0 limit.
      real ratio = P_f[t] / (square(phi) * P_f[t] + q);
      real mean_ = a_f[t] + phi * ratio * (x[t + 1] - phi * a_f[t]);
      x[t] = mean_ + sqrt(q * ratio) * std_normal_rng();
    }
  }

  vector[T] theta;
  for (t in 1:T) {
    theta[t] = mu + x[t];
  }
  return theta;
}

