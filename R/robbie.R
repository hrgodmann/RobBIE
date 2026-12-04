#' Bayes factor test and estimation of an intervention effect
#'
#' Compares a zero endpoint effect (H0) with an endpoint effect (H1) for a
#' single, regularly spaced series with a known intervention point. H0 includes
#' the flat and pulse trajectories. H1 includes the power and power-plus-pulse
#' trajectories. The Bayes factor uses the weighted marginal likelihood of each
#' group. The two endpoint hypotheses receive equal prior probabilities.
#'
#' At relative post-intervention time x, the effect is `A * z + B * 4 * z * (1 - z)`,
#' where `z = x^(log(0.5) / log(u))`. A is the effect at the last observation, B is
#' the signed pulse amplitude, and u is the half-time of the power component
#' and the peak time of the pulse component. A and B are zero in components
#' where they are absent. A positive or negative test constrains A only.
#'
#' By default the series is centered at its pre-intervention mean and divided
#' by its pre-intervention standard deviation for fitting. Priors refer to the
#' fitting scale. Reported dimensional estimates and curves use the data units.
#'
#' @param y Numeric vector, the observed series (regularly spaced, no missing
#'   values).
#' @param intervention Index of the last observation before the intervention.
#' @param r Positive scale for the legacy information-scaled prior, with
#'   g = T r^2 / 4. Supplying `r` selects `model_set = "legacy"` if
#'   `model_set` is omitted. The legacy default is 1.
#' @param model_set Either `"endpoint"` (the four-component model family) or
#'   `"legacy"` (the original flat versus information-scaled power comparison).
#' @param direction Endpoint alternative: `"two.sided"`, `"positive"`, or
#'   `"negative"`. A directional alternative uses the corresponding normalized
#'   half of the endpoint prior. The legacy comparison is two-sided.
#' @param pulse_probability Prior probability of including a pulse within both
#'   H0 and H1. The default of one third gives flat and power prior probability
#'   1/3 each, and pulse and power-plus-pulse 1/6 each. Zero and one fit only
#'   the components with positive prior mass.
#' @param standardize Either `"pre"` (default) or `"none"`.
#' @param priors A list made by [robbie_priors()]. Default latent AR(1)
#'   persistence is Beta(2, 2) for the endpoint models. The legacy comparison
#'   defaults to its historical upper bound of 0.99.
#' @param chains,iter_warmup,iter_sampling,adapt_delta,max_treedepth,cores Stan settings.
#' @param seed Integer seed. If `NULL`, one is drawn.
#' @param verbose Print progress.
#'
#' @return An object of class `robbie`. Use `print()`, `summary()`,
#'   `bf10()`, `posterior_draws()`, `diagnostics()` and `plot()`.
#'   For endpoint fits, `evidence$components` contains the component marginal
#'   log likelihoods and prior and posterior probabilities. `draws` and
#'   `curves` hold results conditional on H0 and H1. Within each group,
#'   posterior draws are allocated to components in proportion to their
#'   posterior probabilities (rounded to a whole number of draws).
#'   `component_draws`, `fits` and `diagnostics` are indexed by component.
#'   Unavailable model weights withhold the affected mixture and Bayes factor.
#' @examples
#' \donttest{
#' set.seed(1)
#' y <- as.numeric(arima.sim(list(ar = .5), 100)) + c(rep(0, 50), 1:50 / 25)
#' fit <- robbie(y, intervention = 50, seed = 1)
#' fit
#' }
#' @export
robbie <- function(y, intervention, r = 1, standardize = c("pre", "none"), priors = .default_model_priors(model_set),
                   chains = 4, iter_warmup = 1000, iter_sampling = 2000, adapt_delta = .95,
                   max_treedepth = 13, cores = 1, seed = NULL, verbose = FALSE,
                   model_set = c("endpoint", "legacy"), direction = c("two.sided", "positive", "negative"),
                   pulse_probability = 1/3) {
  started <- Sys.time()
  r_supplied <- !missing(r)
  model_set <- .resolve_model_set(model_set, r_supplied, !missing(model_set))
  direction <- match.arg(direction)
  pulse_probability <- .check_pulse_probability(pulse_probability, model_set, !missing(pulse_probability))
  if (model_set == "legacy" && direction != "two.sided")
    stop("Directional tests apply only to the endpoint model set.", call. = FALSE)
  standardize <- match.arg(standardize)
  y <- .check_series(y)
  T <- length(y)
  n_pre <- .check_intervention(intervention, T)
  n_post <- T - n_pre
  r <- .check_r(r)
  priors <- .complete_priors(priors)
  verbose <- .check_flag(verbose, "verbose")
  settings <- .default_settings()
  settings$chains <- .check_count(chains, "chains", 2)
  settings$iter_warmup <- .check_count(iter_warmup, "iter_warmup", 100)
  settings$iter_sampling <- .check_count(iter_sampling, "iter_sampling", 100)
  settings$max_treedepth <- .check_count(max_treedepth, "max_treedepth", 5)
  settings$cores <- .check_count(cores, "cores", 1)
  if (!is.numeric(adapt_delta) || length(adapt_delta) != 1 || !is.finite(adapt_delta) || adapt_delta <= 0 || adapt_delta >= 1)
    stop("`adapt_delta` must lie strictly between 0 and 1.", call. = FALSE)
  settings$adapt_delta <- adapt_delta
  if (is.null(seed)) seed <- sample.int(1e6, 1)
  if (!is.numeric(seed) || length(seed) != 1 || !is.finite(seed) || seed != round(seed) || seed < 0 || seed > 2e9)
    stop("`seed` must be a whole number.", call. = FALSE)
  settings$seed <- as.integer(seed)

  scale <- .standardize(y, n_pre, standardize)
  .message_short_series(n_pre, n_post)
  y_fit <- (y - scale$center) / scale$scale
  x <- .relative_time(n_pre, n_post)

  components <- if (model_set == "legacy") c(H0 = "null", H1 = "power") else
    c(flat = "null", power = "endpoint_power", pulse = "pulse", power_pulse = "power_pulse")
  fits <- list()
  for (i in seq_along(components)) {
    name <- names(components)[i]
    model <- unname(components[i])
    if (model_set == "endpoint" && .component_priors(pulse_probability)[name] == 0) next
    if (verbose) message("Fitting ", name, " ...")
    d <- .stan_data(model, y_fit, x, r, priors, direction = direction)
    f <- .fit_model(model, d, settings, settings$seed + (i - 1L) * 500L)
    if (f$diagnostics$pass) f$bridge <- .bridge(f$fit, settings$seed + i * 100000L)
    fits[[name]] <- f
  }

  if (model_set == "legacy") {
    logml <- vapply(fits, .checked_logml, numeric(1))
    evidence <- .endpoint_odds(logml)
    draws <- list(H1 = .draws_h1(fits$H1$fit, scale), H0 = .draws_h0(fits$H0$fit, scale))
    result <- list(evidence = evidence, draws = draws, curve = .curve(fits$H1$fit, scale, T),
                   r = r, g = T * r^2 / 4)
  } else {
    evidence <- .endpoint_evidence(vapply(fits, .checked_logml, numeric(1)), pulse_probability)
    component_draws <- lapply(names(fits), function(name) .component_draws(fits[[name]]$fit, name, scale))
    names(component_draws) <- names(fits)
    groups <- lapply(c(H0 = "H0", H1 = "H1"), function(group)
      .group_posterior(group, evidence$components, fits, component_draws, scale))
    draws <- lapply(groups, "[[", "draws")
    curves <- lapply(groups, "[[", "curve")
    result <- list(evidence = evidence, draws = draws, component_draws = component_draws,
                   curve = curves$H1, curves = curves, pulse_probability = pulse_probability)
  }
  object <- c(result, list(call = match.call(), model_set = model_set, direction = direction,
    data = list(y = y, n_pre = n_pre, n_post = n_post, scale = scale), priors = priors, settings = settings,
    diagnostics = lapply(fits, .keep_diag), fits = lapply(fits, "[[", "fit"),
    elapsed = as.numeric(difftime(Sys.time(), started, units = "secs"))))
  class(object) <- "robbie"
  if (!object$evidence$available)
    warning("Evidence is not available: ", paste(.evidence_problem(object), collapse = "; "), call. = FALSE)
  object
}

.keep_diag <- function(f) c(f$diagnostics[c("pass", "issues", "divergences", "treedepth_hits", "max_rhat", "min_ess", "table")],
  list(retried = f$retried, bridge_pass = isTRUE(f$bridge$pass), bridge_range = f$bridge$range, bridge_max_cv = f$bridge$max_cv, bridge_retried = isTRUE(f$bridge$retried)))

.evidence_problem <- function(x) unlist(lapply(names(x$diagnostics), function(h) {
  d <- x$diagnostics[[h]]
  if (!d$pass) paste0(h, " sampling: ", paste(d$issues, collapse = ", "))
  else if (!d$bridge_pass) paste0(h, " bridge sampling did not agree or converge")
}))

.draws_h1 <- function(fit, scale) {
  d <- as.data.frame(fit, pars = c("mu", "S", "phi", "R", "u", "A", "delta", "rho1", "z", "q"))
  data.frame(mu = scale$center + scale$scale * d$mu, S = scale$scale * d$S, phi = d$phi, R = d$R, u = d$u,
             A = scale$scale * d$A, delta = d$delta, rho1 = d$rho1, q = d$q, z = d$z)
}

.draws_h0 <- function(fit, scale) {
  d <- as.data.frame(fit, pars = c("mu", "S", "phi", "R"))
  data.frame(mu = scale$center + scale$scale * d$mu, S = scale$scale * d$S, phi = d$phi, R = d$R, rho1 = d$R * d$phi)
}

# Pointwise posterior summaries of the effect and of the expected series (mean + state + effect), original units.
.curve <- function(fit, scale, T) {
  e <- as.matrix(fit, pars = "effect") * scale$scale
  l <- as.matrix(fit, pars = "level") * scale$scale + scale$center
  f <- l + e
  .summarise_curve(e, f)
}

.summarise_curve <- function(e, f) {
  q <- function(m) t(apply(m, 2, stats::quantile, c(.025, .5, .975)))
  qe <- q(e); qf <- q(f)
  data.frame(t = seq_len(ncol(e)), effect_low = qe[, 1], effect = qe[, 2], effect_high = qe[, 3],
             fit_low = qf[, 1], fit = qf[, 2], fit_high = qf[, 3], row.names = NULL)
}
