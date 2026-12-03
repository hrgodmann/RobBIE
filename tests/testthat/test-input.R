y <- c(rnorm(30), rnorm(30, 1))

test_that("inputs that are out of scope are refused with a message", {
  expect_error(robbie(c(y, NA), 30), "Missing values")
  expect_error(robbie(y, 1), "last pre-intervention")
  expect_error(robbie(y, 59.5), "whole number")
  expect_error(robbie(y, 60), "last pre-intervention")
  expect_error(robbie(matrix(y, 2), 10), "numeric vector")
  expect_error(robbie("a", 1), "numeric vector")
  expect_error(robbie(y, 30, r = 0), "positive")
  expect_error(robbie(y, 30, r = c(1, 2)), "positive")
  expect_error(robbie(y, 30, priors = list()), "robbie_priors")
  expect_error(robbie(y, 30, chains = 1), "chains")
  expect_error(robbie(y, 30, adapt_delta = 1), "adapt_delta")
  expect_error(robbie(y, 30, seed = 1.5), "seed")
})

test_that("a constant pre-intervention period is refused under the default scaling", {
  expect_error(robbie(c(rep(1, 10), rnorm(10)), 10), "do not vary")
})

test_that("short series give a short message and nothing else", {
  expect_message(RobBIE:::.message_short_series(10, 40), "Fewer than 25 observations")
  expect_message(RobBIE:::.message_short_series(40, 24), "Fewer than 25 observations")
  expect_no_message(RobBIE:::.message_short_series(25, 25))
})

test_that("priors are validated", {
  expect_error(robbie_priors(mu_sd = 0), "mu_sd")
  expect_equal(robbie_priors()$phi_max, 1)
  expect_error(robbie_priors(phi_max = 1.01), "phi_max")
  expect_error(robbie_priors(phi_max = 0), "phi_max")
  expect_error(robbie_priors(R_shape = 2), "R_shape")
  expect_error(robbie_priors(u_shape = c(1, -1)), "u_shape")
  expect_error(robbie_priors(endpoint_scale = 0), "endpoint_scale")
  expect_error(robbie_priors(endpoint_df = -1), "endpoint_df")
  expect_error(robbie_priors(pulse_sd = 0), "pulse_sd")
  expect_output(print(robbie_priors()), "Student t")
})

test_that("standardization uses the pre-intervention period only", {
  s <- RobBIE:::.standardize(c(1:5, 100), 5, "pre")
  expect_equal(s$center, 3); expect_equal(s$scale, sd(1:5))
  expect_equal(RobBIE:::.standardize(c(1, 2, 3), 2, "none")$scale, 1)
})

test_that("the relative time runs to 1 at the last observation", {
  expect_equal(RobBIE:::.relative_time(3, 4), c(0, 0, 0, .25, .5, .75, 1))
})
