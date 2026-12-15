# 適配指標：資訊準則（所有 ML 模式）與連續常態資料的 χ²、CFI、TLI、RMSEA（對照 Mplus 的 MODEL FIT INFORMATION）

#' Fit indices of an ML fit
#'
#' Information criteria for any ML fit, and, when `y` is given, the
#' chi-square test against the saturated model with CFI, TLI and RMSEA, as in
#' Mplus and lavaan for continuous outcomes.
#'
#' The saturated (H1) model is an unrestricted multivariate normal for the
#' columns of `y`. With covariates `x` (Mplus `y ON x`, lavaan
#' `fixed.x = TRUE`) it is the multivariate regression of `y` on `x` with an
#' unrestricted residual covariance, and the jaba model must condition on `x`
#' (the covariates are constants, not modeled). The baseline model has free
#' means (intercepts) and variances, zero covariances and zero slopes, as in
#' Mplus. With missing values (`NA` in `y`) the saturated model is fitted by
#' EM, so the chi-square is the FIML one; `x` must be complete. The test
#' assumes that the jaba model describes exactly these columns of `y`.
#' SRMR is not computed (jaba does not form the model-implied moments).
#'
#' @param fit A `jaba_fit` from a model built with `bayes = FALSE`.
#' @param n Number of independent units for BIC and RMSEA. Defaults to
#'   `nrow(y)` when `y` is given; otherwise it must be given for BIC.
#' @param y Optional numeric matrix (or data frame) of the continuous
#'   outcomes the model describes, one row per unit.
#' @param x Optional numeric matrix (or data frame) of covariates the model
#'   conditions on, one row per unit, without `NA`.
#' @param sigma_hat Optional `p x p` model-implied covariance matrix of `y` for
#'   computing Mplus/Bentler `SRMR`.
#' @param scaling Optional positive numeric Yuan-Bentler / MLR scaling factor
#'   (length 1, or length 2 `c(c_model, c_base)`) to compute scaled
#'   `chisq_MLR`, `pvalue_MLR`, `CFI_MLR`, `TLI_MLR`, `RMSEA_MLR` and its 90% CI.
#' @return A named numeric vector: `logLik`, `npar`, `AIC`, `BIC`, `aBIC`
#'   (sample-size adjusted BIC, n* = (n + 2) / 24), and with `y` also
#'   `logLik_H1`, `chisq`, `df`, `pvalue`, `chisq_base`, `df_base`, `CFI`,
#'   `TLI`, `RMSEA`, `RMSEA_lower`, `RMSEA_upper` (90% interval), plus `SRMR`
#'   when `sigma_hat` is given and `*_MLR` indices when `scaling` is given.
#' @export
jaba_fit_indices <- function(fit, n = NULL, y = NULL, x = NULL, sigma_hat = NULL, scaling = NULL) {
  ll <- as.numeric(logLik(fit))
  k <- length(fit$par)
  if (!is.null(y) && all_discrete_data(fit$model)) {
    stop(paste0("jaba_fit_indices: the chi-square, CFI, TLI and RMSEA compare with a saturated multivariate normal ",
      "model, so they need continuous (normal) outcomes; this model's data are discrete. Leave out `y` for AIC and BIC"),
      call. = FALSE)
  }
  if (!is.null(y)) {
    y <- as.matrix(y)
    x <- if (is.null(x)) matrix(0, nrow(y), 0) else as.matrix(x)
    if (nrow(x) != nrow(y)) stop("jaba_fit_indices: `x` and `y` need the same number of rows", call. = FALSE)
    if (anyNA(x)) stop("jaba_fit_indices: `x` has missing values", call. = FALSE)
    # 全部缺失的列不提供資訊（Mplus 也不算進 N）
    keep <- rowSums(!is.na(y)) > 0
    y <- y[keep, , drop = FALSE]
    x <- x[keep, , drop = FALSE]
    if (is.null(n)) n <- nrow(y)
  }
  if (is.null(n)) n <- tryCatch(nobs(fit), error = function(e) NULL)
  out <- c(logLik = ll, npar = k, AIC = -2 * ll + 2 * k)
  if (!is.null(n)) {
    out <- c(out, BIC = -2 * ll + log(n) * k, aBIC = -2 * ll + log((n + 2) / 24) * k)
  }
  if (is.null(y)) return(out)
  p <- ncol(y)
  q <- ncol(x)
  sat <- mvn_saturated_fit(y, x)
  ll_h1 <- sat$ll
  ll_base <- sum(apply(y, 2, \(v) {
    v <- v[!is.na(v)]
    s2 <- mean((v - mean(v))^2)
    sum(stats::dnorm(v, mean(v), sqrt(s2), log = TRUE))
  }))
  # 條件動差：殘差共變異 p(p + 1)/2，截距與斜率 p(q + 1)
  n_moments <- p * (p + 1) / 2 + p * (q + 1)
  chisq <- 2 * (ll_h1 - ll)
  df <- n_moments - k
  chisq_b <- 2 * (ll_h1 - ll_base)
  df_b <- n_moments - 2 * p
  den_cfi <- max(chisq - df, chisq_b - df_b, 0)
  cfi <- if (den_cfi == 0) 1 else 1 - max(chisq - df, 0) / den_cfi
  tli <- if (df > 0 && df_b > 0 && abs((chisq_b / df_b) - 1) > 1e-12) {
    ((chisq_b / df_b) - (chisq / df)) / ((chisq_b / df_b) - 1)
  } else {
    NA_real_
  }
  rmsea <- if (df > 0) sqrt(max(chisq - df, 0) / (df * n)) else NA_real_
  ci <- if (df > 0) rmsea_interval(chisq, df, n) else c(NA_real_, NA_real_)
  res <- c(out, logLik_H1 = ll_h1, chisq = chisq, df = df,
    pvalue = if (df > 0) stats::pchisq(chisq, df, lower.tail = FALSE) else NA_real_,
    chisq_base = chisq_b, df_base = df_b, CFI = cfi, TLI = min(tli, 1), RMSEA = rmsea,
    RMSEA_lower = ci[1], RMSEA_upper = ci[2])

  # Mplus / Bentler SRMR（當提供模型隱含共變異矩陣 sigma_hat 時）
  if (!is.null(sigma_hat)) {
    sh <- as.matrix(sigma_hat)
    if (!identical(dim(sh), c(p, p))) {
      stop(sprintf("jaba_fit_indices: `sigma_hat` must be a %d x %d matrix", p, p), call. = FALSE)
    }
    S <- sat$sigma
    sd_obs <- sqrt(pmax(diag(S), 1e-30))
    std_diff <- (S - sh) / outer(sd_obs, sd_obs)
    lt <- lower.tri(std_diff, diag = TRUE)
    res <- c(res, SRMR = sqrt(mean(std_diff[lt]^2)))
  }

  # Mplus MLR / Yuan-Bentler 縮放適配指標
  if (!is.null(scaling)) {
    sc <- as.numeric(scaling)
    if (!length(sc) %in% c(1L, 2L) || any(!is.finite(sc)) || any(sc <= 0)) {
      stop("jaba_fit_indices: `scaling` must be 1 or 2 positive finite numbers", call. = FALSE)
    }
    c_m <- sc[1L]
    c_b <- if (length(sc) == 2L) sc[2L] else sc[1L]
    chisq_mlr <- chisq / c_m
    chisq_b_mlr <- chisq_b / c_b
    den_cfi_mlr <- max(chisq_mlr - df, chisq_b_mlr - df_b, 0)
    cfi_mlr <- if (den_cfi_mlr == 0) 1 else 1 - max(chisq_mlr - df, 0) / den_cfi_mlr
    tli_mlr <- if (df > 0 && df_b > 0 && abs((chisq_b_mlr / df_b) - 1) > 1e-12) {
      ((chisq_b_mlr / df_b) - (chisq_mlr / df)) / ((chisq_b_mlr / df_b) - 1)
    } else {
      NA_real_
    }
    rmsea_mlr <- if (df > 0) sqrt(max(chisq_mlr - df, 0) / (df * n)) else NA_real_
    ci_mlr <- if (df > 0) rmsea_interval(chisq_mlr, df, n) else c(NA_real_, NA_real_)
    res <- c(res,
      scaling = c_m,
      chisq_MLR = chisq_mlr,
      pvalue_MLR = if (df > 0) stats::pchisq(chisq_mlr, df, lower.tail = FALSE) else NA_real_,
      CFI_MLR = cfi_mlr,
      TLI_MLR = min(tli_mlr, 1),
      RMSEA_MLR = rmsea_mlr,
      RMSEA_MLR_lower = ci_mlr[1],
      RMSEA_MLR_upper = ci_mlr[2])
  }
  res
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

# 飽和模式的對數概似與動差：y 對 [1, x] 的多變量迴歸，殘差共變異不設限（沒有 x 時就是多變量常態）。
# 有缺失時用 EM（FIML 的 H1）：x 完整，所以 M 步的 B 是對補值後 y 的最小平方解，一步就是精確的
mvn_saturated_fit <- function(y, x = matrix(0, nrow(y), 0), tol = 1e-10, max_iter = 5000) {
  n <- nrow(y)
  p <- ncol(y)
  xd <- cbind(1, x)
  xtx <- crossprod(xd)
  obs <- !is.na(y)
  loglik_at <- function(mu, sigma) {
    sum(vapply(seq_len(n), \(i) {
      o <- obs[i, ]
      if (!any(o)) return(0)
      d <- y[i, o] - mu[i, o]
      s <- sigma[o, o, drop = FALSE]
      -0.5 * (sum(o) * log(2 * pi) + as.numeric(determinant(s)$modulus) + sum(d * solve(s, d)))
    }, numeric(1)))
  }
  if (all(obs)) {
    b <- solve(xtx, crossprod(xd, y))
    mu <- xd %*% b
    res <- y - mu
    sigma <- crossprod(res) / n
    return(list(ll = loglik_at(mu, sigma), mu = mu, sigma = sigma))
  }
  y_fill <- apply(y, 2, \(v) ifelse(is.na(v), mean(v, na.rm = TRUE), v))
  b <- solve(xtx, crossprod(xd, y_fill))
  sigma <- diag(apply(y, 2, \(v) stats::var(v, na.rm = TRUE)), p)
  ll_old <- -Inf
  converged <- FALSE
  for (it in seq_len(max_iter)) {
    mu <- xd %*% b
    y_hat <- y
    c_sum <- matrix(0, p, p)
    for (i in seq_len(n)) {
      o <- obs[i, ]
      if (all(o)) next
      m <- !o
      if (any(o)) {
        w <- sigma[m, o, drop = FALSE] %*% solve(sigma[o, o, drop = FALSE])
        y_hat[i, m] <- mu[i, m] + as.vector(w %*% (y[i, o] - mu[i, o]))
        c_sum[m, m] <- c_sum[m, m] + sigma[m, m, drop = FALSE] - w %*% sigma[o, m, drop = FALSE]
      } else {
        y_hat[i, m] <- mu[i, m]
        c_sum[m, m] <- c_sum[m, m] + sigma[m, m, drop = FALSE]
      }
    }
    b <- solve(xtx, crossprod(xd, y_hat))
    res <- y_hat - xd %*% b
    sigma <- (crossprod(res) + c_sum) / n
    ll <- loglik_at(xd %*% b, sigma)
    if (abs(ll - ll_old) < tol * (1 + abs(ll))) {
      converged <- TRUE
      break
    }
    ll_old <- ll
  }
  if (!converged) {
    warning(sprintf("jaba_fit_indices: saturated EM did not converge within %d iterations", max_iter), call. = FALSE)
  }
  list(ll = ll, mu = xd %*% b, sigma = sigma)
}

mvn_saturated_loglik <- function(y, x = matrix(0, nrow(y), 0), tol = 1e-10, max_iter = 5000) {
  mvn_saturated_fit(y, x, tol = tol, max_iter = max_iter)$ll
}
