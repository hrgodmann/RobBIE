# Resolve the public model family before forcing the legacy-only r argument.
.resolve_model_set <- function(model_set, r_supplied, model_set_supplied) {
  if (!model_set_supplied) return(if (r_supplied) "legacy" else "endpoint")
  model_set <- match.arg(model_set, c("endpoint", "legacy"))
  if (model_set == "endpoint" && r_supplied)
    stop("`r` belongs to model_set = \"legacy\". Use robbie_priors() to set the endpoint scale.", call. = FALSE)
  model_set
}

.check_pulse_probability <- function(pulse_probability, model_set, supplied) {
  if (!is.numeric(pulse_probability) || length(pulse_probability) != 1L ||
      !is.finite(pulse_probability) || pulse_probability < 0 || pulse_probability > 1)
    stop("`pulse_probability` must be a number between 0 and 1, inclusive.", call. = FALSE)
  # Older callers could explicitly pass 0.5 to the legacy comparison.
  if (model_set == "legacy" && supplied && pulse_probability != .5)
    stop("Custom pulse probabilities apply only to the endpoint model set.", call. = FALSE)
  unname(pulse_probability)
}

.component_priors <- function(p) c(flat = 1 - p, power = 1 - p, pulse = p, power_pulse = p)

.checked_logml <- function(f) {
  if (isTRUE(f$diagnostics$pass) && isTRUE(f$bridge$pass) && is.finite(f$bridge$logml))
    return(unname(f$bridge$logml))
  NA_real_
}

.endpoint_odds <- function(logml) {
  ok <- all(is.finite(logml))
  log_bf10 <- if (ok) unname(logml["H1"] - logml["H0"]) else NA_real_
  list(available = ok, log_bf10 = log_bf10, bf10 = exp(log_bf10), bf01 = exp(-log_bf10),
       p_H1 = stats::plogis(log_bf10), logml = logml)
}

# The group likelihood is the prior-weighted sum of the component likelihoods.
# The same terms, normalized within group, give the shape posterior.
.endpoint_evidence <- function(logml, pulse_probability) {
  weights <- .component_priors(pulse_probability)
  components <- data.frame(model = names(weights), group = c("H0", "H1", "H0", "H1"),
    prior_conditional = unname(weights), prior = unname(weights) / 2,
    logml = unname(logml[names(weights)]), posterior_conditional = NA_real_, posterior = NA_real_)
  excluded <- components$prior_conditional == 0
  components$posterior_conditional[excluded] <- 0
  components$posterior[excluded] <- 0
  group_logml <- c(H0 = NA_real_, H1 = NA_real_)
  for (group in names(group_logml)) {
    i <- which(components$group == group & !excluded)
    if (length(i) == 1L) components$posterior_conditional[i] <- 1
    ell <- components$logml[i]
    if (!all(is.finite(ell))) next
    offset <- max(ell)
    shifted <- (ell - offset) + log(components$prior_conditional[i])
    # Using a second offset also covers a tiny prior on the likeliest component.
    top <- max(shifted)
    relative <- exp(shifted - top)
    group_logml[group] <- offset + (top + log(sum(relative)))
    components$posterior_conditional[i] <- relative / sum(relative)
  }
  evidence <- .endpoint_odds(group_logml)
  if (evidence$available) {
    group_prob <- c(H1 = evidence$p_H1, H0 = stats::plogis(-evidence$log_bf10))
    components$posterior <- unname(group_prob[components$group]) * components$posterior_conditional
  }
  evidence$components <- components
  evidence
}

.component_draws <- function(fit, model, scale) {
  d <- .draws_h0(fit, scale)
  if (model == "flat") {
    d$u <- NA_real_
    d$A <- d$B <- d$delta <- d$beta <- 0
  } else {
    p <- as.data.frame(fit, pars = c("u", "A", "B", "delta", "beta"))
    d$u <- p$u
    d$A <- scale$scale * p$A
    d$B <- scale$scale * p$B
    d$delta <- p$delta
    d$beta <- p$beta
  }
  d$model <- model
  d
}

# Select evenly spaced rows across all chains of a component. The group has as
# many draws as its shortest component chain set, so no draw needs duplication.
.group_posterior <- function(group, components, fits, component_draws, scale) {
  comp <- components[components$group == group & components$prior_conditional > 0, ]
  models <- comp$model
  weights <- comp$posterior_conditional
  if (anyNA(weights) || !all(vapply(fits[models], function(f) f$diagnostics$pass, logical(1))))
    return(list(draws = NULL, curve = NULL))

  sizes <- vapply(component_draws[models], nrow, integer(1))
  n <- min(sizes)
  counts <- diff(c(0, round(n * cumsum(weights))))
  keep <- which(counts > 0)
  draws <- effects <- fitted <- vector("list", length(keep))
  for (k in seq_along(keep)) {
    j <- keep[k]
    name <- models[j]
    rows <- floor((seq_len(counts[j]) - .5) * sizes[j] / counts[j]) + 1L
    draws[[k]] <- component_draws[[name]][rows, , drop = FALSE]
    fit <- fits[[name]]$fit
    level <- as.matrix(fit, pars = "level")[rows, , drop = FALSE]
    effects[[k]] <- scale$scale * as.matrix(fit, pars = "effect")[rows, , drop = FALSE]
    fitted[[k]] <- scale$center + scale$scale * level + effects[[k]]
  }
  group_draws <- do.call(rbind, draws)
  rownames(group_draws) <- NULL
  list(draws = group_draws, curve = .summarise_curve(do.call(rbind, effects), do.call(rbind, fitted)))
}
