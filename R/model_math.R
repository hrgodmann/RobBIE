# Dense formulas, used by the prior predictive and the tests. They are written
# independently of the Stan code, so that comparing the two is informative.

# Fraction of the endpoint effect at relative post time x, half-effect time u.
power_fraction <- function(x, u) {
  if (u <= 0) return(as.numeric(x > 0))
  if (u >= 1) return(as.numeric(x >= 1))
  ifelse(x <= 0, 0, ifelse(x >= 1, 1, x^(log(.5) / log(u))))
}

# Residual covariance in units of S^2.
residual_covariance <- function(T, phi, R) R * phi^abs(outer(seq_len(T), seq_len(T), "-")) + (1 - R) * diag(T)

# Information about the endpoint effect with a free intercept.
endpoint_information <- function(f, C) {
  L <- t(chol(C))
  w1 <- forwardsolve(L, rep(1, length(f))); wf <- forwardsolve(L, f)
  sum(wf^2) - sum(w1 * wf)^2 / sum(w1^2)
}
