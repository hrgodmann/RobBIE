#' Simulate intervention trajectories and observations from the prior
#'
#' Each requested model produces independent draws from its prior. H0 and H1
#' draw their component according to `pulse_probability`. A component name
#' requests trajectories drawn exclusively from that shape. The observed
#' series supplies its length, intervention point and, when requested, its
#' pre-intervention center and scale.
#'
#' @inheritParams robbie
#' @param n_draws Number of draws per requested hypothesis or trajectory.
#' @param model Character vector containing any of `"H0"`, `"H1"`, `"flat"`,
#'   `"power"`, `"pulse"`, and `"power_pulse"`. The default draws from each
#'   endpoint hypothesis. The legacy model set accepts `"H0"` and `"H1"`.
#' @return An object of class `robbie_prior_predictive`. Each requested entry
#'   contains matrices with one row per draw for the observations (`y`), the
#'   baseline mean plus intervention (`mean`), and the intervention alone
#'   (`effect`), all in original outcome units. For the endpoint model set,
#'   `parameters` includes the component name (`model`), baseline `mu`, residual SD `S`,
#'   endpoint `A`, pulse coefficient `B` (all in outcome units), their ratios
#'   `delta = A/S` and `beta = B/S`, timing `u` (undefined for the flat
#'   component), and dependence parameters `phi` and `R`. For legacy objects,
#'   `parameters` uses fitting-scale units.
#' @examples
#' pp <- prior_predictive(1:20, 10, n_draws = 100, seed = 1,
#'                        model = "power_pulse", direction = "positive")
#' dim(pp$power_pulse$effect)
#' plot(pp, type = "effect", n_lines = 100)
#' @export
prior_predictive <- function(y, intervention, r = 1, standardize = c("pre", "none"),
                             priors = .default_model_priors(model_set), n_draws = 500, seed = NULL,
                             model_set = c("endpoint", "legacy"),
                             direction = c("two.sided", "positive", "negative"),
                             pulse_probability = 1/3, model = c("H0", "H1")) {
  model_set <- .resolve_model_set(model_set, !missing(r), !missing(model_set))
  direction <- match.arg(direction)
  pulse_probability <- .check_pulse_probability(pulse_probability, model_set, !missing(pulse_probability))
  standardize <- match.arg(standardize)
  y <- .check_series(y)
  n_pre <- .check_intervention(intervention, length(y))
  n_post <- length(y) - n_pre
  n_draws <- .check_count(n_draws, "n_draws", 1)
  priors <- .complete_priors(priors)
  choices <- c("H0", "H1")
  if (model_set == "endpoint") choices <- c(choices, "flat", "power", "pulse", "power_pulse")
  if (!is.character(model) || !length(model) || anyDuplicated(model) || any(!model %in% choices))
    stop("`model` must contain unique names from ", paste(choices, collapse = ", "), ".", call. = FALSE)
  if (!is.null(seed)) set.seed(seed)
  scale <- .standardize(y, n_pre, standardize)
  x <- .relative_time(n_pre, n_post)
  if (model_set == "legacy") {
    r <- .check_r(r)
    if (direction != "two.sided")
      stop("The legacy model set requires direction = 'two.sided'.", call. = FALSE)
    draws <- .legacy_prior_draws(n_draws, x, scale, r, priors, model)
  } else {
    draws <- lapply(model, .endpoint_prior_draws, n = n_draws, x = x, scale = scale,
                    priors = priors, direction = direction, pulse_probability = pulse_probability)
    names(draws) <- model
  }
  metadata <- list(observed = y, n_pre = n_pre, n_post = n_post, scale = scale, priors = priors,
                   model_set = model_set, direction = direction, models = model,
                   pulse_probability = if (model_set == "endpoint") pulse_probability,
                   r = if (model_set == "legacy") r, g = if (model_set == "legacy") length(y) * r^2 / 4)
  structure(c(draws, metadata), class = "robbie_prior_predictive")
}

.endpoint_prior_draws <- function(model, n, x, scale, priors, direction, pulse_probability) {
  component <- switch(model,
    H0 = ifelse(stats::runif(n) < pulse_probability, "pulse", "flat"),
    H1 = ifelse(stats::runif(n) < pulse_probability, "power_pulse", "power"),
    rep(model, n))
  has_endpoint <- component %in% c("power", "power_pulse")
  has_pulse <- component %in% c("pulse", "power_pulse")
  active <- component != "flat"
  p <- .draw_nuisance(n, priors)
  p$model <- component
  p$u <- rep(NA_real_, n)
  p$u[active] <- stats::rbeta(sum(active), priors$u_shape[1], priors$u_shape[2])
  delta <- priors$endpoint_scale * stats::rt(sum(has_endpoint), df = priors$endpoint_df)
  if (direction == "positive") delta <- abs(delta)
  if (direction == "negative") delta <- -abs(delta)
  p$delta <- p$beta <- numeric(n)
  p$delta[has_endpoint] <- delta
  p$beta[has_pulse] <- stats::rnorm(sum(has_pulse), sd = priors$pulse_sd)
  p$mu <- scale$center + scale$scale * p$mu
  p$S <- scale$scale * p$S
  p$A <- p$delta * p$S
  p$B <- p$beta * p$S
  effect <- matrix(0, n, length(x))
  for (i in which(active)) {
    z <- power_fraction(x, p$u[i])
    effect[i, ] <- p$A[i] * z + p$B[i] * (4 * z * (1 - z))
  }
  mean_curve <- effect + p$mu

  # Stationary AR(1) state plus independent observation noise, in original units.
  state_sd <- p$S * sqrt(p$R)
  innovation_sd <- state_sd * sqrt(1 - p$phi^2)
  observation_sd <- p$S * sqrt(1 - p$R)
  state <- stats::rnorm(n, sd = state_sd)
  y <- mean_curve
  for (t in seq_along(x)) {
    if (t > 1L) state <- p$phi * state + stats::rnorm(n, sd = innovation_sd)
    y[, t] <- mean_curve[, t] + state + stats::rnorm(n, sd = observation_sd)
  }
  list(y = y, mean = mean_curve, effect = effect, parameters = p)
}

# Keep the legacy dense sampler and its sequence of random draws for reproducibility.
.legacy_prior_draws <- function(n_draws, x, scale, r, priors, model) {
  T <- length(x)
  g <- T * r^2 / 4
  base <- .draw_nuisance(n_draws, priors)
  sim <- function(model) {
    p <- base
    if (model == "H1") {
      p$u <- stats::rbeta(n_draws, priors$u_shape[1], priors$u_shape[2])
      p$z <- stats::rnorm(n_draws)
      p$q <- NA_real_
    }
    yy <- matrix(NA_real_, n_draws, T)
    mu_fit <- matrix(NA_real_, n_draws, T)
    for (i in seq_len(n_draws)) {
      C <- residual_covariance(T, p$phi[i], p$R[i])
      L <- t(chol(C))
      f <- if (model == "H1") power_fraction(x, p$u[i]) else rep(0, T)
      if (model == "H1") {
        w1 <- forwardsolve(L, rep(1, T)); wf <- forwardsolve(L, f)
        p$q[i] <- sum(wf^2) - sum(w1 * wf)^2 / sum(w1^2)
      }
      A <- if (model == "H1") p$S[i] * sqrt(g / p$q[i]) * p$z[i] else 0
      mu_fit[i, ] <- p$mu[i] + A * f
      yy[i, ] <- mu_fit[i, ] + p$S[i] * drop(L %*% stats::rnorm(T))
    }
    if (model == "H1") p$A <- p$S * sqrt(g / p$q) * p$z
    list(y = scale$center + scale$scale * yy, mean = scale$center + scale$scale * mu_fit,
         effect = scale$scale * (mu_fit - p$mu), parameters = p)
  }
  draws <- list(H0 = sim("H0"), H1 = sim("H1"))
  draws[model]
}

.draw_nuisance <- function(n, pr) {
  data.frame(mu = stats::rnorm(n, 0, pr$mu_sd), S = stats::rlnorm(n, log(pr$S_median), pr$S_logsd),
             # Extreme shape parameters can make rbeta round a draw to one.
             phi = pmin(pr$phi_max * stats::rbeta(n, pr$phi_shape[1], pr$phi_shape[2]),
                        1 - .Machine$double.eps / 2),
             R = stats::rbeta(n, pr$R_shape[1], pr$R_shape[2]))
}

#' @export
print.robbie_prior_predictive <- function(x, ...) {
  models <- if (is.null(x$models)) c("H0", "H1") else x$models
  cat("RobBIE prior predictive, ", nrow(x[[models[1]]]$y), " draws per model\n", sep = "")
  if (identical(x$model_set, "endpoint"))
    cat("Endpoint direction ", x$direction, ", pulse inclusion probability ", x$pulse_probability, "\n", sep = "")
  else cat("Legacy model set, r = ", x$r, "\n", sep = "")
  for (m in models) {
    p <- x[[m]]$parameters
    a <- if (identical(x$model_set, "endpoint")) p$A else if (m == "H1") p$A * x$scale$scale else 0
    q <- stats::quantile(a, c(.025, .975))
    cat("  ", m, " endpoint in outcome units, central 95% [", .fmt(q[1]), ", ",
        .fmt(q[2]), "]\n", sep = "")
  }
  invisible(x)
}

#' Plot prior predictive observations or intervention curves
#'
#' @param x A `robbie_prior_predictive` object.
#' @param n_lines Number of simulated trajectories to display per panel.
#' @param type `"series"` shows simulated observations with central 50% and 95%
#'   prior predictive intervals. `"effect"` shows only the sampled intervention
#'   contributions, in original outcome units, without baseline or noise.
#' @param model Character vector selecting panels from the simulated models.
#'   By default all simulated models are shown.
#' @param ... Not used.
#' @return A ggplot object.
#' @method plot robbie_prior_predictive
#' @export
plot.robbie_prior_predictive <- function(x, n_lines = 12, ..., type = c("series", "effect"), model = NULL) {
  type <- match.arg(type)
  n_lines <- .check_count(n_lines, "n_lines", 1)
  available <- if (is.null(x$models)) c("H0", "H1") else x$models
  if (is.null(model)) model <- available
  if (!is.character(model) || !length(model) || anyDuplicated(model) || any(!model %in% available))
    stop("Select panels from the simulated models: ", paste(available, collapse = ", "), ".", call. = FALSE)
  T <- x$n_pre + x$n_post
  matrices <- lapply(model, function(m) {
    draws <- x[[m]]
    if (type == "series") return(draws$y)
    if (!is.null(draws$effect)) return(draws$effect)
    draws$mean - draws$mean[, 1]  # Baseline is constant in saved legacy objects.
  })
  trajectories <- do.call(rbind, lapply(seq_along(model), function(j) {
    k <- min(n_lines, nrow(matrices[[j]]))
    data.frame(model = model[j], draw = rep(seq_len(k), each = T), t = rep(seq_len(T), times = k),
               value = as.vector(t(matrices[[j]][seq_len(k), , drop = FALSE])))
  }))
  trajectories$model <- factor(trajectories$model, levels = model)
  p <- ggplot2::ggplot(trajectories, ggplot2::aes(x = .data$t))
  if (type == "series") {
    bands <- do.call(rbind, lapply(seq_along(model), function(j) {
      q <- apply(matrices[[j]], 2L, stats::quantile, c(.025, .25, .75, .975))
      data.frame(model = factor(model[j], levels = model), t = seq_len(T),
                 lo = q[1, ], l50 = q[2, ], u50 = q[3, ], hi = q[4, ])
    }))
    p <- p + ggplot2::geom_ribbon(data = bands, ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = "grey80") +
      ggplot2::geom_ribbon(data = bands, ggplot2::aes(ymin = .data$l50, ymax = .data$u50), fill = "grey60")
  }
  p + ggplot2::geom_line(ggplot2::aes(y = .data$value, group = .data$draw), alpha = .35, linewidth = .3) +
    ggplot2::geom_vline(xintercept = x$n_pre + .5, linetype = 2) +
    ggplot2::facet_wrap(~model) +
    ggplot2::labs(x = "Observation", y = if (type == "series") "Simulated outcome" else "Effect (units of the data)") +
    ggplot2::theme_bw()
}
