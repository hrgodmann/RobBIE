test_that("persistence uses the direct beta prior by default and respects historical caps", {
  draw <- function(...) prior_predictive(1:10, 5, n_draws = 80, model = "H0", seed = 41, ...)
  current <- draw()
  capped <- draw(priors = robbie_priors(phi_max = .99))
  expect_equal(current$priors$phi_max, 1)
  expect_equal(capped$H0$parameters$phi, .99 * current$H0$parameters$phi)
  expect_equal(draw(r = 1), draw(model_set = "legacy", priors = robbie_priors(phi_max = .99)))
  expect_equal(draw(model_set = "legacy", priors = robbie_priors())$priors$phi_max, 1)

  high <- draw(priors = robbie_priors(phi_shape = c(2, .05)))$H0$parameters$phi
  expect_true(any(high > .99) && all(high < 1))
})

test_that("noise-free prior curves implement each trajectory in outcome units", {
  models <- c("flat", "power", "pulse", "power_pulse")
  pp <- prior_predictive(50 + 3 * (1:12), 6, n_draws = 30, seed = 103, model = models)
  x <- c(rep(0, 6), (1:6) / 6)
  for (m in models) {
    d <- pp[[m]]
    p <- d$parameters
    expect_true(all(p$model == m))
    expect_equal(dim(d$effect), c(30, 12))
    expect_true(all(d$effect[, 1:6] == 0))
    expect_equal(d$effect[, 12], p$A)
    expect_equal(d$mean, d$effect + p$mu)
    expect_equal(p$A / p$S, p$delta)
    expect_equal(p$B / p$S, p$beta)
    if (m != "flat") {
      z <- x^(log(.5) / log(p$u[1]))
      expect_equal(d$effect[1, ], p$A[1] * z + p$B[1] * 4 * z * (1 - z))
    }
  }
  expect_true(all(is.na(pp$flat$parameters$u)))
  expect_true(all(pp$flat$effect == 0))
  expect_true(all(pp$pulse$parameters$A == 0))
  expect_true(all(pp$power$parameters$B == 0))
  expect_true(any(pp$pulse$effect[, 7:11] != 0))
  expect_true(all(is.finite(pp$power_pulse$y)))
  expect_output(print(pp), "power_pulse")
  g <- plot(pp, type = "effect", n_lines = 30, model = "power_pulse")
  line <- ggplot2::ggplot_build(g)$data[[1]]
  expect_equal(line$y, as.numeric(t(pp$power_pulse$effect)))
})

test_that("directed alternatives fold only the endpoint prior", {
  run <- function(direction)
    prior_predictive(1:4, 2, model = "power_pulse", direction = direction,
                     standardize = "none", n_draws = 8000, seed = 32)$power_pulse$parameters
  two <- run("two.sided")
  pos <- run("positive")
  neg <- run("negative")
  expect_equal(pos$delta, abs(two$delta))
  expect_equal(neg$delta, -pos$delta)
  expect_identical(pos$beta, neg$beta)
  expect_gt(min(c(mean(pos$beta < 0), mean(pos$beta > 0))), .47)
  expect_lt(abs(mean(pos$delta > 2) - 2 * stats::pt(-1, df = 5)), .015)
  expect_equal(stats::sd(pos$beta), 1, tolerance = .035)
})

test_that("conditional prior model weights and stationary noise match the fitted models", {
  for (p in c(0, 1)) {
    pp <- prior_predictive(1:5, 3, pulse_probability = p, n_draws = 25, seed = 4)
    expect_true(all(pp$H0$parameters$model == if (p) "pulse" else "flat"))
    expect_true(all(pp$H1$parameters$model == if (p) "power_pulse" else "power"))
  }
  pp <- prior_predictive(1:5, 3, model = "H0", pulse_probability = .2, n_draws = 10000, seed = 16)
  default <- prior_predictive(1:5, 3, n_draws = 10000, seed = 16)
  expect_equal(default$pulse_probability, 1/3)
  expect_lt(abs(mean(default$H0$parameters$model == "pulse") - 1/3), .02)
  expect_lt(abs(mean(default$H1$parameters$model == "power_pulse") - 1/3), .02)
  d <- pp$H0
  expect_lt(abs(mean(d$parameters$model == "pulse") - .2), .02)
  e <- (d$y - d$mean) / d$parameters$S
  expect_equal(mean(e[, 1]^2), 1, tolerance = .05)
  expect_lt(abs(mean(e[, 1] * e[, 2]) - mean(d$parameters$R * d$parameters$phi)), .04)
})

test_that("legacy simulation remains accessible and custom priors set the expected scales", {
  legacy <- prior_predictive(1:15, 6, r = 1, n_draws = 10, seed = 49)
  named <- prior_predictive(1:15, 6, model_set = "legacy", n_draws = 10, seed = 49)
  expect_identical(legacy$H1, named$H1)
  old_default <- prior_predictive(1:15, 6, r = 1, pulse_probability = .5, n_draws = 10, seed = 49)
  expect_identical(legacy$H1, old_default$H1)
  single <- prior_predictive(1:5, 3, model = "power", n_draws = 1, seed = 3)
  expect_equal(dim(single$power$effect), c(1, 5))
  expect_s3_class(plot(single, type = "effect"), "ggplot")
  expect_true(all(legacy$H0$effect == 0))
  expect_equal(legacy$H1$effect[, 15], legacy$H1$parameters$A * legacy$scale$scale)
  y <- 1:5
  sim <- function(priors) prior_predictive(y, 3, model = "power_pulse", priors = priors,
                                           n_draws = 20, seed = 3)$power_pulse$parameters
  p <- sim(robbie_priors())
  q <- sim(robbie_priors(endpoint_scale = 4, pulse_sd = .1))
  expect_equal(q$delta, p$delta * 2)
  expect_equal(q$beta, p$beta * .1)
  expect_error(prior_predictive(y, 3, model = "missing"), "model")
  expect_error(prior_predictive(y, 3, r = 1, model = "pulse"), "model")
  expect_error(prior_predictive(y, 3, r = 1, direction = "positive"), "legacy")
  expect_error(prior_predictive(y, 3, pulse_probability = NA_real_), "pulse_probability")
  expect_equal(RobBIE:::power_fraction(c(0, .25, 1), 1), c(0, 0, 1))
  expect_equal(RobBIE:::power_fraction(c(0, .25, 1), 0), c(0, 1, 1))
})
