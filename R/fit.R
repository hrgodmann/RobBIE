# Sampling, with the diagnostics used in the simulation studies, and one longer retry.

.pars_to_check <- function(model)
  c("mu", "phi", "S", "R", switch(model,
    power = c("u", "z", "A", "delta"),
    endpoint_power = c("u", "A", "delta"),
    pulse = c("u", "B", "beta"),
    power_pulse = c("u", "A", "delta", "B", "beta")
  ))

.diagnose <- function(fit, model, max_treedepth, thresholds) {
  vars <- .pars_to_check(model)
  a <- as.array(fit, pars = c(vars, "lp__"))
  tab <- posterior::summarise_draws(posterior::as_draws_array(a), rhat = posterior::rhat,
                                    ess_bulk = posterior::ess_bulk, ess_tail = posterior::ess_tail)
  tab <- as.data.frame(tab)
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  div <- sum(vapply(sp, function(s) sum(s[, "divergent__"]), numeric(1)))
  hits <- sum(vapply(sp, function(s) sum(s[, "treedepth__"] >= max_treedepth), numeric(1)))
  bfmi <- vapply(sp, function(s) { e <- s[, "energy__"]; sum(diff(e)^2) / sum((e - mean(e))^2) }, numeric(1))
  bad <- tab$variable[!(is.finite(tab$rhat) & tab$rhat <= thresholds$rhat &
                        tab$ess_bulk >= thresholds$ess & tab$ess_tail >= thresholds$ess)]
  issues <- c(if (div > 0) paste(div, "divergent transitions"),
              if (hits > 0) paste(hits, "iterations at the maximum tree depth"),
              if (any(bfmi < thresholds$bfmi)) paste("low E-BFMI", format(min(bfmi), digits = 2)),
              if (length(bad)) paste("Rhat or effective sample size:", paste(bad, collapse = ", ")))
  list(pass = length(issues) == 0L, issues = issues, table = tab, divergences = div,
       treedepth_hits = hits, bfmi = bfmi, max_rhat = max(tab$rhat), min_ess = min(tab$ess_bulk, tab$ess_tail))
}

.sample <- function(model, data, chains, iter_warmup, iter_sampling, adapt_delta, max_treedepth, seed, cores) {
  # rstan prints compiler-style notes; keep the console clean and surface only our own diagnostics.
  kernel <- switch(model, flat = "null", endpoint_power = "trajectory",
                   pulse = "trajectory", power_pulse = "trajectory", model)
  fit <- suppressWarnings(rstan::sampling(stanmodels[[kernel]], data = data, chains = chains,
    iter = iter_warmup + iter_sampling, warmup = iter_warmup, seed = seed, cores = cores, refresh = 0,
    open_progress = FALSE, show_messages = FALSE, control = list(adapt_delta = adapt_delta, max_treedepth = max_treedepth)))
  fit
}

.default_settings <- function() list(
  chains = 4L, iter_warmup = 1000L, iter_sampling = 2000L, adapt_delta = .95, max_treedepth = 13L, cores = 1L, seed = NULL,
  thresholds = list(rhat = 1.01, ess = 400, bfmi = .3),
  retry = list(iter_warmup = 2000L, iter_sampling = 4000L, adapt_delta = .99, max_treedepth = 15L))

.fit_model <- function(model, data, settings, seed) {
  s <- settings
  fit <- .sample(model, data, s$chains, s$iter_warmup, s$iter_sampling, s$adapt_delta, s$max_treedepth, seed, s$cores)
  diag <- .diagnose(fit, model, s$max_treedepth, s$thresholds)
  retried <- FALSE
  if (!diag$pass && !is.null(s$retry)) {
    r <- s$retry
    fit2 <- .sample(model, data, s$chains, r$iter_warmup, r$iter_sampling, r$adapt_delta, r$max_treedepth, seed + 1L, s$cores)
    d2 <- .diagnose(fit2, model, r$max_treedepth, s$thresholds)
    retried <- TRUE
    if (d2$pass || length(d2$issues) < length(diag$issues)) { fit <- fit2; diag <- d2 }
  }
  list(fit = fit, diagnostics = diag, retried = retried)
}
