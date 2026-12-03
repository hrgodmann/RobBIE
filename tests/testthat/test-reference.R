# Test 5: stored results of the validated T/4 pilot (data on a known scale). Slow, so only run when
# ROBBIE_FULL_TESTS is set (about 10 minutes).
test_that("log BF10 and posteriors reproduce the stored T/4 pilot results", {
  skip_if(!nzchar(Sys.getenv("ROBBIE_FULL_TESTS")), "set ROBBIE_FULL_TESTS to run the reference comparison")
  ref <- readRDS(test_path("fixtures", "reference_T4.rds"))
  diffs <- list()
  for (id in names(ref)) {
    x <- ref[[id]]
    fit <- robbie(x$y, intervention = x$n_pre, model_set = "legacy", standardize = "none", seed = 7)
    expect_true(fit$evidence$available, info = id)
    d <- fit$draws$H1; s <- RobBIE:::.summarise_draws_df(d[c("A", "delta", "u", "S", "phi", "R")])
    m <- match(x$posterior$parameter, s$parameter)
    mcse <- x$posterior$posterior_sd / sqrt(400) + s$sd[m] / sqrt(400)      # generous, accounts for both runs
    diffs[[id]] <- data.frame(id, d_logbf = bf10(fit, TRUE) - x$log_bf10, d_post = max(abs(s$median[m] - x$posterior$posterior_median) / mcse), d_sd = max(abs(s$sd[m] / x$posterior$posterior_sd - 1)))
  }
  r <- do.call(rbind, diffs); rownames(r) <- NULL
  print(r, digits = 3)
  expect_true(all(abs(r$d_logbf) < .1)); expect_true(all(r$d_post < 3)); expect_true(all(r$d_sd < .1))
})
