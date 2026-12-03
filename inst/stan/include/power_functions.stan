  // Fraction of the endpoint effect reached at relative post time x in (0, 1]:
  // f(x; u) = x^p with p = log(1/2) / log(u), so f(u) = 1/2 and f(1) = 1.
  real power_endpoint_fraction(real x, real u) {
    if (x <= 0) return 0;
    if (x >= 1) return 1;
    if (u <= 0) return 1;
    if (u >= 1) return 0;
    return exp((log(.5) / log(u)) * log(x));
  }

  // Information about the endpoint effect after projecting out a free intercept,
  // q = f'C^-1 f - (1'C^-1 f)^2 / (1'C^-1 1), with C the residual covariance in
  // units of S^2 (variance share R for the AR(1) state, 1 - R for noise).
  // Computed with the same whitening filter as the likelihood.
  real endpoint_information(vector basis, real phi, real reliability) {
    int T = num_elements(basis);
    real P = reliability;
    real h = 1 - reliability;
    real state_variance = reliability * (1 - square(phi));
    real predicted_one = 0;
    real predicted_basis = 0;
    vector[3] info = rep_vector(0, 3);
    for (t in 1:T) {
      real F = P + h;
      real K = P / F;
      real innovation_one = 1 - predicted_one;
      real innovation_basis = basis[t] - predicted_basis;
      info[1] += square(innovation_one) / F;
      info[2] += innovation_one * innovation_basis / F;
      info[3] += square(innovation_basis) / F;
      predicted_one += K * innovation_one;
      predicted_basis += K * innovation_basis;
      P *= 1 - K;
      predicted_one *= phi;
      predicted_basis *= phi;
      P = square(phi) * P + state_variance;
    }
    return info[3] - square(info[2]) / info[1];
  }
