# Input checks and the transformation to the fitting scale.

.check_series <- function(y) {
  if (inherits(y, "ts")) {
    if (NCOL(y) != 1L) stop("`y` must be a single (univariate) series.", call. = FALSE)
    y <- as.numeric(y)
  }
  if (!is.numeric(y) || !is.null(dim(y))) stop("`y` must be a numeric vector.", call. = FALSE)
  if (anyNA(y)) stop("Missing values in `y` are not supported.", call. = FALSE)
  if (any(!is.finite(y))) stop("`y` must be finite.", call. = FALSE)
  as.numeric(y)
}

# `intervention` is the index of the last observation before the intervention.
.check_intervention <- function(intervention, T) {
  ok <- is.numeric(intervention) && length(intervention) == 1L && !is.na(intervention) &&
    intervention == round(intervention) && intervention >= 2 && intervention <= T - 1
  if (!ok)
    stop("`intervention` must be the index of the last pre-intervention observation: a whole number ",
         "with at least 2 observations before it (including itself) and 1 after it.", call. = FALSE)
  as.integer(intervention)
}

.check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
  x
}

.check_count <- function(x, name, min = 1) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x != round(x) || x < min)
    stop("`", name, "` must be a whole number of at least ", min, ".", call. = FALSE)
  as.integer(x)
}

.check_r <- function(r) {
  if (!is.numeric(r) || length(r) != 1L || !is.finite(r) || r <= 0)
    stop("`r` must be a single positive number.", call. = FALSE)
  r
}

# Pre-intervention mean and SD, or (0, 1) for data on a known scale.
.standardize <- function(y, n_pre, method) {
  if (method == "none") return(list(center = 0, scale = 1, method = method))
  pre <- y[seq_len(n_pre)]
  s <- stats::sd(pre)
  if (!is.finite(s) || s < .Machine$double.eps)
    stop("The pre-intervention observations do not vary, so they cannot set a scale. ",
         "Use standardize = \"none\" if your data are on a known scale.", call. = FALSE)
  list(center = mean(pre), scale = s, method = method)
}

.message_short_series <- function(n_pre, n_post) {
  if (n_pre < 25 || n_post < 25)
    message("Fewer than 25 observations before or after the intervention (", n_pre, " before, ", n_post,
            " after). The method has not been evaluated for such short series.")
}

# Relative post-intervention time: 0 before, s_t / H after (1 at the last observation).
.relative_time <- function(n_pre, n_post) c(rep(0, n_pre), seq_len(n_post) / n_post)
