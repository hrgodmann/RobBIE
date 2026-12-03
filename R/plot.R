#' Plot an intervention analysis
#'
#' @param x A `robbie` object.
#' @param type `"fit"` shows the data with the posterior median and pointwise
#'   95% credible interval of the latent series (baseline, state and effect).
#'   `"effect"` shows the intervention contribution alone.
#' @param model `"H1"` (default) or `"H0"`. For the endpoint model set the
#'   curve is averaged across trajectories conditional on this hypothesis.
#'   An endpoint-null curve can contain a pulse.
#' @param ... Not used.
#' @return A ggplot object.
#' @method plot robbie
#' @export
plot.robbie <- function(x, type = c("fit", "effect"), ..., model = c("H1", "H0")) {
  type <- match.arg(type)
  model <- match.arg(model)
  n_pre <- x$data$n_pre
  if (identical(x$model_set, "endpoint")) {
    d <- x$curves[[model]]
    if (is.null(d))
      stop("The conditional curve for ", model, " is unavailable. See diagnostics(fit).", call. = FALSE)
  } else if (model == "H1") {
    d <- x$curve
  } else {
    level <- as.matrix(x$fits$H0, pars = "level") * x$data$scale$scale + x$data$scale$center
    q <- apply(level, 2, stats::quantile, c(.025, .5, .975))
    d <- data.frame(t = seq_len(ncol(level)), fit_low = q[1, ], fit = q[2, ], fit_high = q[3, ],
                    effect_low = 0, effect = 0, effect_high = 0)
  }
  sub <- if (x$evidence$available) paste0("BF10 = ", .fmt(x$evidence$bf10)) else "Bayes factor unavailable"
  if (identical(x$model_set, "endpoint"))
    sub <- paste(sub, paste(x$direction, "endpoint test"), sep = " | ")
  if (type == "fit") {
    d$y <- x$data$y
    ggplot2::ggplot(d, ggplot2::aes(x = .data$t)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$fit_low, ymax = .data$fit_high), fill = "steelblue", alpha = .3) +
      ggplot2::geom_line(ggplot2::aes(y = .data$fit), colour = "steelblue4") +
      ggplot2::geom_point(ggplot2::aes(y = .data$y), size = 1) +
      ggplot2::geom_vline(xintercept = n_pre + .5, linetype = 2) +
      ggplot2::labs(x = "Observation", y = "Value", title = paste("Fit under", model), subtitle = sub) +
      ggplot2::theme_bw()
  } else {
    # Include the intervention boundary, where the effect is exactly zero.
    d <- d[d$t >= n_pre, ]
    ggplot2::ggplot(d, ggplot2::aes(x = .data$t)) +
      ggplot2::geom_hline(yintercept = 0, colour = "grey50") +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$effect_low, ymax = .data$effect_high), fill = "steelblue", alpha = .3) +
      ggplot2::geom_line(ggplot2::aes(y = .data$effect), colour = "steelblue4") +
      ggplot2::geom_vline(xintercept = n_pre + .5, linetype = 2) +
      ggplot2::labs(x = "Observation", y = "Effect (units of the data)", title = paste("Effect under", model), subtitle = sub) +
      ggplot2::theme_bw()
  }
}
