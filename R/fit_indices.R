# 適配指標：資訊準則（所有 ML 模式）與連續常態資料的 χ²、CFI、TLI、RMSEA（對照 Mplus 的 MODEL FIT INFORMATION）

#' Fit indices of an ML fit
#'
#' Information criteria for any ML fit, and, when `y` is given, the
#' chi-square test against the saturated model with CFI, TLI and RMSEA, as in
#' Mplus and lavaan for continuous outcomes.
#'
#' The saturated (H1) model is an unrestricted multivariate normal for the
#' columns of `y`; the baseline model has free means and variances and zero
#' covariances. With missing values (`NA` in `y`) the saturated model is
#' fitted by EM, so the chi-square is the FIML one. The test is meaningful
#' only when the jaba model describes the joint distribution of exactly these
#' columns, with no covariates (CFA, SEM and growth models of continuous
#' outcomes). Models that condition on covariates (`y ON x` in Mplus) need the
#' conditional saturated model, which is not implemented. SRMR is not
#' computed (jaba does not form the model-implied moments).
#'
#' @param fit A `jaba_fit` from a model built with `bayes = FALSE`.
#' @param n Number of independent units for BIC and RMSEA. Defaults to
#'   `nrow(y)` when `y` is given; otherwise it must be given for BIC.
#' @param y Optional numeric matrix (or data frame) of the continuous
#'   outcomes the model describes, one row per unit.
#' @return A named numeric vector: `logLik`, `npar`, `AIC`, `BIC`, `aBIC`
#'   (sample-size adjusted BIC, n* = (n + 2) / 24), and with `y` also
#'   `logLik_H1`, `chisq`, `df`, `pvalue`, `chisq_base`, `df_base`, `CFI`,
#'   `TLI`, `RMSEA`, `RMSEA_lower`, `RMSEA_upper` (90% interval).
#' @export
jaba_fit_indices <- function(fit, n = NULL, y = NULL) {
  ll <- as.numeric(logLik(fit))
  k <- length(fit$par)
  if (!is.null(y)) {
    y <- as.matrix(y)
    # 全部缺失的列不提供資訊（Mplus 也不算進 N）
    y <- y[rowSums(!is.na(y)) > 0, , drop = FALSE]
    if (is.null(n)) n <- nrow(y)
  }
  out <- c(logLik = ll, npar = k, AIC = -2 * ll + 2 * k)
  if (!is.null(n)) {
    out <- c(out, BIC = -2 * ll + log(n) * k, aBIC = -2 * ll + log((n + 2) / 24) * k)
  }
  if (is.null(y)) return(out)
  p <- ncol(y)
  ll_h1 <- mvn_saturated_loglik(y)
  ll_base <- sum(apply(y, 2, \(v) {
    v <- v[!is.na(v)]
    s2 <- mean((v - mean(v))^2)
    sum(stats::dnorm(v, mean(v), sqrt(s2), log = TRUE))
  }))
  n_moments <- p * (p + 3) / 2
  chisq <- 2 * (ll_h1 - ll)
  df <- n_moments - k
  chisq_b <- 2 * (ll_h1 - ll_base)
  df_b <- n_moments - 2 * p
  cfi <- 1 - max(chisq - df, 0) / max(chisq - df, chisq_b - df_b, 0)
  tli <- if (df > 0) ((chisq_b / df_b) - (chisq / df)) / ((chisq_b / df_b) - 1) else NA_real_
  rmsea <- if (df > 0) sqrt(max(chisq - df, 0) / (df * n)) else NA_real_
  ci <- if (df > 0) rmsea_interval(chisq, df, n) else c(NA_real_, NA_real_)
  c(out, logLik_H1 = ll_h1, chisq = chisq, df = df,
    pvalue = if (df > 0) stats::pchisq(chisq, df, lower.tail = FALSE) else NA_real_,
    chisq_base = chisq_b, df_base = df_b, CFI = cfi, TLI = min(tli, 1), RMSEA = rmsea,
    RMSEA_lower = ci[1], RMSEA_upper = ci[2])
}

# 90% 信賴區間：非中心參數 λ 使 P(χ²_df(λ) ≤ 觀察值) = 0.95 與 0.05，RMSEA = sqrt(λ / (df n))
rmsea_interval <- function(chisq, df, n) {
  solve_ncp <- function(prob) {
    f <- function(lam) stats::pchisq(chisq, df, ncp = lam) - prob
    if (f(0) < 0) return(0)
    hi <- max(10, chisq)
    while (f(hi) > 0) hi <- hi * 2
    stats::uniroot(f, c(0, hi), tol = 1e-10)$root
  }
  c(sqrt(solve_ncp(0.95) / (df * n)), sqrt(solve_ncp(0.05) / (df * n)))
}

# 飽和多變量常態的對數概似；有缺失時用 EM（FIML 的 H1）
mvn_saturated_loglik <- function(y, tol = 1e-10, max_iter = 5000) {
  n <- nrow(y)
  p <- ncol(y)
  obs <- !is.na(y)
  loglik_at <- function(mu, sigma) {
    sum(vapply(seq_len(n), \(i) {
      o <- obs[i, ]
      if (!any(o)) return(0)
      d <- y[i, o] - mu[o]
      s <- sigma[o, o, drop = FALSE]
      -0.5 * (sum(o) * log(2 * pi) + as.numeric(determinant(s)$modulus) + sum(d * solve(s, d)))
    }, numeric(1)))
  }
  mu <- colMeans(y, na.rm = TRUE)
  if (all(obs)) {
    sigma <- stats::cov(y) * (n - 1) / n
    return(loglik_at(mu, sigma))
  }
  sigma <- diag(apply(y, 2, \(v) stats::var(v, na.rm = TRUE)), p)
  ll_old <- -Inf
  for (it in seq_len(max_iter)) {
    sum_x <- numeric(p)
    sum_xx <- matrix(0, p, p)
    for (i in seq_len(n)) {
      o <- obs[i, ]
      x <- y[i, ]
      c_add <- matrix(0, p, p)
      if (!all(o)) {
        m <- !o
        if (any(o)) {
          b <- sigma[m, o, drop = FALSE] %*% solve(sigma[o, o, drop = FALSE])
          x[m] <- mu[m] + as.vector(b %*% (y[i, o] - mu[o]))
          c_add[m, m] <- sigma[m, m, drop = FALSE] - b %*% sigma[o, m, drop = FALSE]
        } else {
          x[m] <- mu[m]
          c_add[m, m] <- sigma[m, m, drop = FALSE]
        }
      }
      sum_x <- sum_x + x
      sum_xx <- sum_xx + tcrossprod(x) + c_add
    }
    mu <- sum_x / n
    sigma <- sum_xx / n - tcrossprod(mu)
    ll <- loglik_at(mu, sigma)
    if (abs(ll - ll_old) < tol * (1 + abs(ll))) break
    ll_old <- ll
  }
  ll
}
