test_that("inclusion evidence uses weighted component marginals and stable log arithmetic", {
  likelihood <- c(flat = 1, power = 3, pulse = 10, power_pulse = 2)
  p <- .2
  evidence <- RobBIE:::.endpoint_evidence(log(likelihood) - 10000, p)
  null <- .8 + .2 * 10
  alternative <- .8 * 3 + .2 * 2
  expect_equal(evidence$bf10, alternative / null)
  expect_equal(evidence$p_H1, alternative / (null + alternative))
  tab <- evidence$components
  expect_equal(tab$posterior_conditional, c(.8/null, .8*3/alternative, .2*10/null, .2*2/alternative))
  expect_equal(tab$posterior, c(.8, .8*3, .2*10, .2*2) / (alternative + null))
  expect_equal(tab$prior, c(.4, .4, .1, .1))
})

test_that("pulse inclusion zero and one select only their supported components", {
  for (p in c(0, 1)) {
    likelihood <- if (p == 0) c(flat = 2, power = 7) else c(pulse = 2, power_pulse = 7)
    evidence <- RobBIE:::.endpoint_evidence(log(likelihood), p)
    expect_true(evidence$available)
    expect_equal(evidence$bf10, 3.5)
    tab <- evidence$components
    expect_equal(tab$posterior[tab$prior == 0], c(0, 0))
    expect_equal(tab$posterior_conditional[tab$prior > 0], c(1, 1))
    expect_equal(sum(tab$posterior), 1)
  }
})

test_that("a missing component likelihood withholds only the affected conditional weights", {
  ell <- c(flat = -9, power = -8, pulse = -9, power_pulse = NA_real_)
  evidence <- RobBIE:::.endpoint_evidence(ell, .5)
  expect_false(evidence$available)
  expect_true(is.na(evidence$bf10))
  tab <- evidence$components
  expect_equal(tab$posterior_conditional[tab$group == "H0"], c(.5, .5))
  expect_true(all(is.na(tab$posterior_conditional[tab$group == "H1"])))
  expect_true(all(is.na(tab$posterior)))
})

test_that("legacy-only and endpoint-only settings cannot be silently combined", {
  y <- seq_len(10)
  expect_error(robbie(y, 4, r = 1, model_set = "endpoint"), "legacy")
  expect_error(robbie(y, 4, model_set = "legacy", direction = "positive"), "endpoint")
  expect_error(robbie(y, 4, r = 1, pulse_probability = .9), "endpoint")
  expect_error(robbie(y, 4, pulse_probability = NA_real_), "pulse_probability")
  expect_error(robbie(y, 4, pulse_probability = -.01), "pulse_probability")
})
