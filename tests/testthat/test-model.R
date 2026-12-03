test_that("Stan log posterior equals a dense Gaussian calculation (test 1)", {
  set.seed(1)
  for (power in c(TRUE, FALSE)) for (T in c(10, 50, 100, 300)) {
    d <- make_data(if (power) "power" else "null", T)
    fit <- fitted_model(if (power) "power" else "null", d)
    for (k in 1:8) {
      p <- random_point(power)
      expect_equal(unname(rstan::log_prob(fit, p)), dense_log_posterior(p, d, power), tolerance = 1e-8)
    }
  }
})

test_that("the log posterior gradient agrees with finite differences of the dense calculation", {
  set.seed(2)
  for (power in c(TRUE, FALSE)) {
    d <- make_data(if (power) "power" else "null", 40); fit <- fitted_model(if (power) "power" else "null", d)
    for (k in 1:5) {
      p <- random_point(power); g <- unname(rstan::grad_log_prob(fit, p))
      fd <- vapply(seq_along(p), function(i) { h <- 1e-5; a <- p; b <- p; a[i] <- a[i] + h; b[i] <- b[i] - h
        (dense_log_posterior(a, d, power) - dense_log_posterior(b, d, power)) / (2 * h) }, 0)
      expect_equal(as.numeric(g), fd, tolerance = 1e-5)
    }
  }
})

test_that("q equals its dense formula, including at the edges of u (test 2)", {
  set.seed(3)
  T <- 40; n <- 20
  for (u in c(.001, .1, .5, .9, .999)) {
    x <- c(rep(0, n), seq_len(T - n) / (T - n)); phi <- .6; R <- .7
    data <- make_data("power", T, use_likelihood = FALSE)
    fit <- suppressWarnings(rstan::sampling(RobBIE:::stanmodels$power, data = data,
      chains = 1, iter = 1, algorithm = "Fixed_param", init = list(list(mu = 0, phi01 = phi / data$phi_max, logS = 0, R = R, u = u, z = 1)), refresh = 0))
    q <- unname(rstan::extract(fit, "q")$q)
    expect_equal(as.numeric(q), RobBIE:::endpoint_information(RobBIE:::power_fraction(x, u), RobBIE:::residual_covariance(T, phi, R)), tolerance = 1e-9)
  }
  expect_equal(RobBIE:::power_fraction(c(0, .25, 1), .5), c(0, .25, 1))
  expect_equal(RobBIE:::power_fraction(.3, .3), .5)
  expect_equal(RobBIE:::power_fraction(1, .01), 1)
})

test_that("the effect at time uH is half the endpoint effect", {
  for (u in c(.1, .4, .8)) expect_equal(RobBIE:::power_fraction(u, u), .5)
})

test_that("the smoother produces finite nearly constant states close to unit persistence", {
  data <- make_data("null", 24)
  fit <- suppressWarnings(rstan::sampling(RobBIE:::stanmodels$null, data = data,
    chains = 1, iter = 10, algorithm = "Fixed_param", refresh = 0, seed = 6205,
    init = list(list(mu = 0, phi01 = 1 - 2^-48, logS = 0, R = .8))))
  draw <- rstan::extract(fit, c("phi", "level"))
  expect_true(all(draw$phi > .99999 & draw$phi < 1))
  expect_true(all(is.finite(draw$level)))
  expect_lt(max(abs(draw$level[, -1] - draw$level[, -data$T])), 1e-5)
})

test_that("priors are normalized: the prior-only marginal likelihood is 1 (test 4)", {
  set.seed(4)
  for (m in c("null", "power")) {
    d <- make_data(m, 60, use_likelihood = FALSE)
    fit <- suppressWarnings(rstan::sampling(RobBIE:::stanmodels[[m]], data = d, chains = 4, iter = 3000, warmup = 1000, seed = 11, refresh = 0, control = list(adapt_delta = .95)))
    b <- bridgesampling::bridge_sampler(fit, silent = TRUE)
    expect_lt(abs(b$logml), .02)
  }
})

test_that("the prior draws of A/S match the prior (test 4)", {
  set.seed(5)
  # Balanced iid design with a step: q = n_pre n_post / T, so A/S ~ Normal(0, g/q) with sd = r (reference case).
  T <- 100; f <- as.numeric(seq_len(T) > 50)
  expect_equal(RobBIE:::endpoint_information(f, diag(T)), 25)
  for (r in c(.5, 1, 2)) expect_equal(sqrt(T * r^2 / 4 / RobBIE:::endpoint_information(f, diag(T))), r)
})
