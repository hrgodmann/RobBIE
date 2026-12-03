#' Bayes factor for an endpoint effect
#'
#' @param object A fitted `robbie` object.
#' @param log Return the natural logarithm?
#' @param ... Not used.
#' @return BF10, or its logarithm. Returns `NA` if the evidence checks fail.
#'   For the endpoint model set this compares the selected endpoint alternative
#'   with an exactly zero endpoint, allowing a transient pulse in either group.
#' @export
bf10 <- function(object, ...) UseMethod("bf10")

#' @rdname bf10
#' @export
bf10.robbie <- function(object, log = FALSE, ...) if (log) object$evidence$log_bf10 else object$evidence$bf10

#' Evidence for the individual trajectory models
#'
#' @param object A fit using the endpoint model set.
#' @return A data frame of component marginal log likelihoods, prior and posterior
#'   probabilities. Columns ending in `_conditional` give probabilities within
#'   the corresponding endpoint hypothesis. The overall probabilities assume
#'   equal prior odds for the endpoint hypotheses. An unavailable estimate is
#'   reported as `NA`.
#' @export
model_probabilities <- function(object) {
  if (!inherits(object, "robbie") || !identical(object$model_set, "endpoint"))
    stop("model_probabilities() requires a robbie fit with model_set = 'endpoint'.", call. = FALSE)
  object$evidence$components
}

#' Posterior draws for an endpoint hypothesis or a trajectory model
#'
#' @param object A fitted `robbie` object.
#' @param model One of `"H1"` (default), `"H0"`, or a fitted component name
#'   (`"flat"`, `"pulse"`, `"power"`, `"power_pulse"`) in the endpoint model set.
#' @param ... Not used.
#' @return A data frame. Under the endpoint model set, `A` is the endpoint
#'   shift and `B` is the coefficient of the unit-height pulse, in the original
#'   units. Their standardized counterparts are `delta` and `beta`.
#'   `u` is the time of the pulse peak and half-height of the power basis and is
#'   undefined for a flat trajectory. Group draws average over trajectories
#'   within the requested hypothesis using posterior component probabilities.
#' @export
posterior_draws <- function(object, ...) UseMethod("posterior_draws")

#' @rdname posterior_draws
#' @export
posterior_draws.robbie <- function(object, model = "H1", ...) {
  choices <- c("H1", "H0", names(object$component_draws))
  model <- match.arg(model, choices)
  if (!model %in% c("H0", "H1")) return(object$component_draws[[model]])
  draws <- object$draws[[model]]
  if (is.null(draws))
    stop("Posterior weights for ", model, " are unavailable. See diagnostics() and inspect the fitted components individually.", call. = FALSE)
  draws
}

#' Sampler and bridge diagnostics
#'
#' @param object A fitted `robbie` object.
#' @param ... Not used.
#' @return A data frame with one row per fitted component.
#' @export
diagnostics <- function(object, ...) UseMethod("diagnostics")

#' @rdname diagnostics
#' @export
diagnostics.robbie <- function(object, ...) {
  do.call(rbind, lapply(names(object$diagnostics), function(model) {
    d <- object$diagnostics[[model]]
    data.frame(model = model, sampling_ok = d$pass, retried = d$retried, divergences = d$divergences,
               treedepth_hits = d$treedepth_hits, max_rhat = d$max_rhat, min_ess = d$min_ess,
               bridge_ok = d$bridge_pass, bridge_range = if (is.null(d$bridge_range)) NA_real_ else d$bridge_range,
               bridge_max_cv = if (is.null(d$bridge_max_cv)) NA_real_ else d$bridge_max_cv,
               bridge_retried = isTRUE(d$bridge_retried), issues = paste(d$issues, collapse = ", "))
  }))
}

.summarise_draws_df <- function(d) {
  q <- t(vapply(d, function(v) c(median = stats::median(v), mean = mean(v), sd = stats::sd(v),
                                 stats::quantile(v, c(.025, .975), names = FALSE)), numeric(5)))
  out <- as.data.frame(q)
  names(out) <- c("median", "mean", "sd", "q2.5", "q97.5")
  cbind(parameter = rownames(q), out, row.names = NULL)
}

#' Summarise an intervention analysis
#'
#' @param object A fitted `robbie` object.
#' @param ... Not used.
#' @return An object with endpoint evidence, parameter summaries conditional on
#'   H1, and component diagnostics. The H1 summary is `NULL` if its posterior
#'   component weights are unavailable.
#' @method summary robbie
#' @export
summary.robbie <- function(object, ...) {
  draws <- object$draws$H1
  pars <- c("A", "delta", "B", "beta", "u", "mu", "S", "phi", "R")
  s <- if (!is.null(draws)) .summarise_draws_df(draws[intersect(pars, names(draws))])
  structure(list(evidence = object$evidence, H1 = s, diagnostics = diagnostics(object),
                 model_set = object$model_set, direction = object$direction, r = object$r,
                 n_pre = object$data$n_pre, n_post = object$data$n_post,
                 standardize = object$data$scale$method), class = "summary.robbie")
}

.fmt <- function(x) formatC(x, digits = 3, format = "g", flag = "#")

.print_evidence <- function(e) {
  if (!e$available) { cat("Bayes factor unavailable. See diagnostics(fit).\n"); return(invisible()) }
  cat("BF10 =", .fmt(e$bf10), "  (BF01 =", .fmt(e$bf01), ", log BF10 =", .fmt(e$log_bf10), ")\n")
  cat("P(H1 | y) =", .fmt(e$p_H1), " for equal prior odds\n")
}

.test_description <- function(x) {
  if (!identical(x$model_set, "endpoint")) return(paste0("Legacy power test (r = ", x$r, ")"))
  alternative <- switch(x$direction, positive = "A > 0", negative = "A < 0", two.sided = "A != 0")
  paste0("Endpoint test, ", alternative, " against A = 0")
}

#' @export
print.robbie <- function(x, ...) {
  cat("RobBIE | ", .test_description(x), "\n", sep = "")
  cat(x$data$n_pre, " observations before and ", x$data$n_post, " after intervention\n\n", sep = "")
  .print_evidence(x$evidence)
  d <- x$draws$H1
  if (!is.null(d)) {
    variables <- intersect(c("A", "delta", "B", "u"), names(d))
    s <- .summarise_draws_df(d[variables])
    labels <- c(A = "Endpoint A", delta = "Endpoint A/S", B = "Pulse coefficient B", u = "Timing u")
    cat("\nEstimates conditional on H1\n")
    print(data.frame(parameter = unname(labels[s$parameter]), median = .fmt(s$median),
                     `95% interval` = paste0("[", .fmt(s$q2.5), ", ", .fmt(s$q97.5), "]"),
                     check.names = FALSE), row.names = FALSE, right = FALSE)
  }
  invisible(x)
}

#' @export
print.summary.robbie <- function(x, ...) {
  cat("RobBIE | ", .test_description(x), "\n", sep = "")
  cat(x$n_pre, " pre, ", x$n_post, " post. Standardization = ", x$standardize, "\n\n", sep = "")
  .print_evidence(x$evidence)
  if (!is.null(x$H1)) {
    cat("\nPosterior conditional on H1\n")
    o <- x$H1
    o[-1] <- lapply(o[-1], .fmt)
    print(o, row.names = FALSE)
  }
  cat("\nDiagnostics\n")
  print(x$diagnostics[c("model", "sampling_ok", "max_rhat", "min_ess", "bridge_ok", "retried")], row.names = FALSE)
  invisible(x)
}
