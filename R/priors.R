#' Prior settings
#'
#' The endpoint and pulse coefficients are standardized by the total residual
#' SD. Their prior distributions are shared across all components in which
#' they appear. The baseline mean and residual SD use the fitting scale.
#'
#' @param mu_sd Standard deviation of the normal prior on the baseline mean.
#' @param phi_max Upper bound for the latent AR(1) persistence phi, in (0, 1].
#'   The default of 1 gives phi a Beta(2, 2) prior on (0, 1).
#'   Set this to 0.99 to reproduce the earlier endpoint prior.
#' @param phi_shape Two positive Beta parameters for phi / phi_max.
#' @param R_shape Two positive Beta parameters for the share of the residual
#'   variance that belongs to the AR(1) process.
#' @param S_median,S_logsd Median and log-scale standard deviation of the
#'   lognormal prior on the total residual SD.
#' @param u_shape Two positive Beta parameters for timing u in each non-flat trajectory.
#'   The default Beta(1, 1) is the uniform prior.
#' @param endpoint_scale,endpoint_df Scale and degrees of freedom for the
#'   centered Student t on the standardized endpoint A / S when included.
#'   A directional alternative uses the corresponding normalized half.
#' @param pulse_sd Standard deviation of the centered normal prior on the
#'   signed pulse coefficient B / S when included.
#'
#' @return A list of class `robbie_priors`.
#' @examples
#' robbie_priors()
#' @export
robbie_priors <- function(mu_sd = 2, phi_max = 1, phi_shape = c(2, 2), R_shape = c(2, 2),
                          S_median = 1, S_logsd = .5, u_shape = c(1, 1),
                          endpoint_scale = 2, endpoint_df = 5, pulse_sd = 1) {
  pos <- function(x, n) is.numeric(x) && length(x) == n && all(is.finite(x)) && all(x > 0)
  if (!pos(mu_sd, 1)) stop("`mu_sd` must be a single positive number.", call. = FALSE)
  if (!pos(phi_max, 1) || phi_max > 1) stop("`phi_max` must be positive and at most 1.", call. = FALSE)
  if (!pos(phi_shape, 2)) stop("`phi_shape` must be two positive numbers.", call. = FALSE)
  if (!pos(R_shape, 2)) stop("`R_shape` must be two positive numbers.", call. = FALSE)
  if (!pos(S_median, 1) || !pos(S_logsd, 1)) stop("`S_median` and `S_logsd` must be positive.", call. = FALSE)
  if (!pos(u_shape, 2)) stop("`u_shape` must be two positive numbers.", call. = FALSE)
  if (!pos(endpoint_scale, 1)) stop("`endpoint_scale` must be a single positive number.", call. = FALSE)
  if (!pos(endpoint_df, 1)) stop("`endpoint_df` must be a single positive number.", call. = FALSE)
  if (!pos(pulse_sd, 1)) stop("`pulse_sd` must be a single positive number.", call. = FALSE)
  structure(list(mu_sd = mu_sd, phi_max = phi_max, phi_shape = phi_shape, R_shape = R_shape,
                 S_median = S_median, S_logsd = S_logsd, u_shape = u_shape,
                 endpoint_scale = endpoint_scale, endpoint_df = endpoint_df, pulse_sd = pulse_sd),
            class = "robbie_priors")
}

.default_model_priors <- function(model_set) {
  if (identical(model_set, "legacy")) return(robbie_priors(phi_max = .99))
  robbie_priors()
}

# Priors saved before endpoint and pulse settings were added.
.complete_priors <- function(priors) {
  if (!inherits(priors, "robbie_priors"))
    stop("`priors` must come from robbie_priors().", call. = FALSE)
  defaults <- robbie_priors()
  missing_fields <- setdiff(names(defaults), names(priors))
  priors[missing_fields] <- defaults[missing_fields]
  priors
}

#' @export
print.robbie_priors <- function(x, ...) {
  x <- .complete_priors(x)
  phi_label <- if (x$phi_max == 1) "phi" else paste("phi /", format(x$phi_max))
  cat("RobBIE priors (fitting scale)\n",
      "  mu         ~ Normal(0, ", format(x$mu_sd), "^2)\n",
      "  log S      ~ Normal(log ", format(x$S_median), ", ", format(x$S_logsd), "^2)\n",
      "  ", phi_label, "  ~ Beta(", paste(x$phi_shape, collapse = ", "), ")\n",
      "  R          ~ Beta(", paste(x$R_shape, collapse = ", "), ")\n",
      "  u          ~ Beta(", paste(x$u_shape, collapse = ", "), ")\n",
      "  A / S      ~ Student t(df = ", format(x$endpoint_df), ", location = 0, scale = ",
      format(x$endpoint_scale), ") when the endpoint is included; restricted to the chosen direction\n",
      "  B / S      ~ Normal(0, ", format(x$pulse_sd), "^2) when the pulse is included\n", sep = "")
  invisible(x)
}

# Data list for the Stan models. `x` is the relative post time.
.stan_data <- function(model, y_fit, x, r, priors, use_likelihood = TRUE, direction = "two.sided") {
  priors <- .complete_priors(priors)
  T <- length(y_fit)
  d <- list(T = T, y = y_fit, phi_max = priors$phi_max, prior_mu_sd = priors$mu_sd,
            prior_phi_a = priors$phi_shape[1], prior_phi_b = priors$phi_shape[2],
            prior_logS_mean = log(priors$S_median), prior_logS_sd = priors$S_logsd,
            prior_R_a = priors$R_shape[1], prior_R_b = priors$R_shape[2],
            use_likelihood = as.integer(use_likelihood))
  if (model == "power") d <- c(d, list(x = x, g = T * r^2 / 4, prior_u_a = priors$u_shape[1], prior_u_b = priors$u_shape[2]))
  if (model %in% c("endpoint_power", "pulse", "power_pulse")) {
    endpoint_direction <- switch(direction, two.sided = 0L, positive = 1L, negative = -1L,
                                 stop("Unknown endpoint direction.", call. = FALSE))
    d <- c(d, list(x = x, prior_u_a = priors$u_shape[1], prior_u_b = priors$u_shape[2],
                   has_endpoint = as.integer(model != "pulse"),
                   has_pulse = as.integer(model != "endpoint_power"),
                   endpoint_direction = endpoint_direction,
                   endpoint_scale = priors$endpoint_scale, endpoint_df = priors$endpoint_df,
                   pulse_sd = priors$pulse_sd))
  }
  d
}
