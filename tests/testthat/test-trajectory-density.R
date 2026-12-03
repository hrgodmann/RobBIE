test_that("absolute trajectory log densities agree with dense Gaussian models", {
  set.seed(102)
  T <- 16L
  x <- c(rep(0, 7), seq_len(9) / 9)
  y <- rnorm(T)
  priors <- robbie_priors(mu_sd = 1.8, S_median = 1.2, S_logsd = .7,
                          u_shape = c(1.4, 2.1), endpoint_scale = 1.6,
                          endpoint_df = 7, pulse_sd = 1.25)
  mu <- -.3
  phi01 <- .75
  R <- .82
  S <- 1.3
  u <- .35
  phi <- phi01 * priors$phi_max
  C <- RobBIE:::residual_covariance(T, phi, R)
  z <- x^(log(.5) / log(u))
  h <- 4 * z * (1 - z)
  base <- dnorm(mu, 0, priors$mu_sd, log = TRUE) +
    dnorm(log(S), log(priors$S_median), priors$S_logsd, log = TRUE) +
    dbeta(phi01, priors$phi_shape[1], priors$phi_shape[2], log = TRUE) +
    dbeta(R, priors$R_shape[1], priors$R_shape[2], log = TRUE) +
    dbeta(u, priors$u_shape[1], priors$u_shape[2], log = TRUE) +
    sum(log(c(R * (1 - R), phi01 * (1 - phi01), u * (1 - u))))
  for (model in c("endpoint_power", "pulse", "power_pulse")) {
    for (direction in c("two.sided", "positive", "negative")) {
      d <- RobBIE:::.stan_data(model, y, x, NULL, priors, direction = direction)
      fit <- fitted_model("trajectory", d)
      # Both signs for the transient, also within either directional alternative.
      for (pulse_sign in c(-1, 1)) {
        delta <- if (d$has_endpoint) switch(direction, negative = -.9, .9) else 0
        beta <- if (d$has_pulse) pulse_sign * 1.4 else 0
        lp <- base
        coefficients <- numeric(0)
        if (d$has_endpoint) {
          lp <- lp + dt(delta / priors$endpoint_scale, priors$endpoint_df, log = TRUE) -
            log(priors$endpoint_scale)
          if (direction != "two.sided") lp <- lp + log(2) + log(abs(delta))
          coefficients <- if (direction == "two.sided") delta else log(abs(delta))
        }
        if (d$has_pulse) {
          lp <- lp + dnorm(beta, 0, priors$pulse_sd, log = TRUE)
          coefficients <- c(coefficients, beta)
        }
        p <- c(mu, qlogis(phi01), log(S), qlogis(R), qlogis(u), coefficients)
        expected <- lp + mvn_loglik(y, mu + S * (delta * z + beta * h), C, S)
        expect_equal(as.numeric(rstan::log_prob(fit, p)), expected, tolerance = 1e-9)
      }
    }
  }
})
