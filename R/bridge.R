# Log marginal likelihoods by bridge sampling (normal proposal), two repetitions
# with agreement checks and one retry with five.

.bridge_once <- function(fit, seed) {
  set.seed(seed)
  b <- tryCatch(suppressWarnings(bridgesampling::bridge_sampler(fit, method = "normal", repetitions = 1, cores = 1, silent = TRUE, maxiter = 1000)),
                error = function(e) NULL)
  if (is.null(b) || !is.finite(b$logml)) return(c(logml = NA_real_, cv = NA_real_))
  cv <- tryCatch(suppressWarnings(bridgesampling::error_measures(b)$cv), error = function(e) NA_real_)
  c(logml = b$logml, cv = cv)
}

.bridge <- function(fit, seed, reps = 2L, retry_reps = 5L, cv_max = .10, range_max = .10) {
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv())
  on.exit(if (is.null(old)) suppressWarnings(rm(".Random.seed", envir = globalenv())) else assign(".Random.seed", old, envir = globalenv()), add = TRUE)
  run <- function(k, off) t(vapply(seq_len(k), function(i) .bridge_once(fit, seed + off + i), c(logml = 0, cv = 0)))
  assess <- function(m) {
    rng <- diff(range(m[, "logml"]))
    ok <- all(is.finite(m)) && all(m[, "cv"] <= cv_max) && rng <= range_max
    list(pass = isTRUE(ok), runs = m, range = rng, max_cv = suppressWarnings(max(m[, "cv"])))
  }
  a <- assess(run(reps, 0L)); retried <- FALSE
  if (!a$pass) { a <- assess(run(retry_reps, reps)); retried <- TRUE }
  l <- a$runs[, "logml"]; l <- l[is.finite(l)]
  a$logml <- if (length(l)) max(l) + log(mean(exp(l - max(l)))) else NA_real_
  a$retried <- retried
  a
}
