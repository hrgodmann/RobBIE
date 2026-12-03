# One fitted object is shared by several tests (about half a minute).
set.seed(1)
y <- round(4 * (as.numeric(arima.sim(list(ar = .5), 60)) + c(rep(0, 30), (1:30) / 30 * 2)))
# An exactly representable pre-period mean makes the affine-invariance check
# independent of floating-point changes to the Hamiltonian trajectories.
pre_sum <- sum(y[1:30])
y[1] <- y[1] + 15 * round(pre_sum / 15) - pre_sum
fit <- robbie(y, intervention = 30, seed = 1)

test_that("the result has the expected structure", {
  expect_s3_class(fit, "robbie")
  expect_true(fit$evidence$available)
  expect_gt(bf10(fit), 0)
  expect_equal(bf10(fit, log = TRUE), log(bf10(fit)))
  expect_equal(fit$evidence$bf10 * fit$evidence$bf01, 1)
  expect_equal(fit$evidence$p_H1, bf10(fit) / (1 + bf10(fit)))
  expect_gte(nrow(posterior_draws(fit)), 8000)
  h0 <- posterior_draws(fit, "H0")
  expect_true(all(h0$A == 0 & h0$delta == 0))
  expect_true(all(fit$curves$H0[60, c("effect_low", "effect", "effect_high")] == 0))
  tab <- model_probabilities(fit)
  expected_prior <- c(flat = 1/3, pulse = 1/6, power = 1/3, power_pulse = 1/6)
  expect_equal(tab$prior, unname(expected_prior[tab$model]))
  expect_equal(fit$pulse_probability, 1/3)
  expect_equal(sum(tab$posterior), 1)
  expect_equal(sum(tab$posterior[tab$group == "H1"]), fit$evidence$p_H1)
  expect_equal(unique(posterior_draws(fit, "pulse")$model), "pulse")
  qs <- unname(quantile(posterior_draws(fit)$A, c(.025, .5, .975)))
  expect_equal(as.numeric(fit$curve[60, c("effect_low", "effect", "effect_high")]), qs)
  expect_equal(nrow(fit$curve), 60)
})

test_that("estimates are the ones of H1, also when it loses", {
  expect_equal(fit$draws$H1$A / fit$draws$H1$S, fit$draws$H1$delta, tolerance = 1e-8)
})

test_that("printing, summary, diagnostics and plots work", {
  expect_output(print(fit), "BF10")
  expect_output(print(summary(fit)), "conditional on H1")
  expect_true(all(diagnostics(fit)$sampling_ok))
  expect_s3_class(plot(fit), "ggplot"); expect_s3_class(plot(fit, "effect"), "ggplot")
})

test_that("rescaling and shifting the data leaves everything unit-free unchanged (test 6)", {
  fit2 <- robbie(2 * y + 16, intervention = 30, seed = 1)
  expect_equal(bf10(fit2, log = TRUE), bf10(fit, log = TRUE), tolerance = 1e-6)
  a <- posterior_draws(fit); b <- posterior_draws(fit2)
  for (v in c("delta", "u", "phi", "R")) expect_equal(b[[v]], a[[v]], tolerance = 1e-6)
  expect_equal(b$A, 2 * a$A, tolerance = 1e-6); expect_equal(b$S, 2 * a$S, tolerance = 1e-6)
  expect_equal(b$mu, 2 * a$mu + 16, tolerance = 1e-6)
})

test_that("a failing diagnostic withholds the Bayes factor (test 8)", {
  s <- RobBIE:::.default_settings(); s$chains <- 2L; s$iter_warmup <- 100L; s$iter_sampling <- 100L; s$retry <- NULL
  x <- RobBIE:::.relative_time(30, 30); sc <- RobBIE:::.standardize(y, 30, "pre")
  d <- RobBIE:::.stan_data("power", (y - sc$center) / sc$scale, x, 1, robbie_priors())
  f <- RobBIE:::.fit_model("power", d, s, 1L)
  expect_false(f$diagnostics$pass); expect_true(length(f$diagnostics$issues) > 0)
})

test_that("prior predictive draws have the right shape and scale", {
  pp <- prior_predictive(y, 30, n_draws = 60, seed = 3)
  expect_equal(dim(pp$H0$y), c(60, 60)); expect_equal(dim(pp$H1$y), c(60, 60))
  expect_output(print(pp), "prior predictive")
  expect_s3_class(plot(pp), "ggplot")
  expect_equal(prior_predictive(y, 30, n_draws = 10, seed = 3)$H1$y, prior_predictive(y, 30, n_draws = 10, seed = 3)$H1$y)
})
