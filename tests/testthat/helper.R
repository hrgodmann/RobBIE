# Independent dense-matrix versions of the model, for comparison with Stan.
fitted_model <- function(model, data) suppressWarnings(rstan::sampling(RobBIE:::stanmodels[[model]], data = data, chains = 0, refresh = 0))

mvn_loglik <- function(y, mean, C, S) {
  L <- t(chol(C)); r <- forwardsolve(L, (y - mean) / S)
  -length(y) / 2 * log(2 * pi) - length(y) * log(S) - sum(log(diag(L))) - sum(r^2) / 2
}

make_data <- function(model, T, use_likelihood = TRUE, n_pre = T / 2, r = 1) {
  x <- c(rep(0, n_pre), seq_len(T - n_pre) / (T - n_pre))
  y <- rnorm(T) + if (model == "power") 1.2 * x^1.3 else 0
  RobBIE:::.stan_data(model, y, x, r, robbie_priors(), use_likelihood)
}

# Unconstrained log posterior, computed without Stan. p is named: mu, phi01, logS, R[, u, z].
dense_log_posterior <- function(p, data, power) {
  phi01 <- plogis(p[["phi01"]]); R <- plogis(p[["R"]]); S <- exp(p[["logS"]]); phi <- data$phi_max * phi01
  lj <- log(phi01 * (1 - phi01)) + log(R * (1 - R))
  pr <- dnorm(p[["mu"]], 0, 2, TRUE) + dbeta(phi01, 2, 2, log = TRUE) + dnorm(p[["logS"]], 0, .5, TRUE) + dbeta(R, 2, 2, log = TRUE)
  C <- RobBIE:::residual_covariance(data$T, phi, R); m <- rep(p[["mu"]], data$T)
  if (power) {
    u <- plogis(p[["u"]]); lj <- lj + log(u * (1 - u))
    pr <- pr + dbeta(u, 1, 1, log = TRUE) + dnorm(p[["z"]], log = TRUE)
    f <- RobBIE:::power_fraction(data$x, u); A <- S * sqrt(data$g / RobBIE:::endpoint_information(f, C)) * p[["z"]]
    m <- m + A * f
  }
  pr + lj + if (data$use_likelihood == 1) mvn_loglik(data$y, m, C, S) else 0
}

random_point <- function(power) {
  p <- c(mu = rnorm(1, 0, 1.2), phi01 = rnorm(1, 0, 1.2), logS = rnorm(1, 0, .5), R = rnorm(1, 0, 1.2))
  if (power) p <- c(p, u = rnorm(1, 0, 1.2), z = rnorm(1))
  p
}
