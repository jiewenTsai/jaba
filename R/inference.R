# 估計之後的推論：共變異矩陣、delta method、Wald 檢定

#' Covariance matrix of the outer estimates
#'
#' The inverse Hessian of the negative log-likelihood at the estimate, on the
#' scale of `model$obj$par` (the same matrix as `attr(summary(fit), "cov")`).
#' For a weighted fit (`jaba_ml(weights = )`) it is the sandwich covariance.
#' Rows and columns of parameters without a standard error (estimates at a
#' bound, or not identified; see [summary.jaba_fit()]) are `NA`.
#'
#' @param object A `jaba_fit`.
#' @param ... Unused.
#' @return A square matrix labelled like `coef(fit)`.
#' @export
vcov.jaba_fit <- function(object, ...) {
  fit_cov(object)$cov
}

#' Delta-method standard errors for functions of the estimates
#'
#' Evaluates `fun` at the estimates and gives first-order (delta-method)
#' standard errors, z values and Wald confidence intervals. The Jacobian of
#' `fun` with respect to the outer parameters is taken by central differences
#' with Richardson extrapolation; the covariance of the outer parameters is
#' `vcov(fit)`.
#'
#' @param fit A `jaba_fit` from [jaba_ml()].
#' @param fun A function of one argument, the named list of values that
#'   [jaba_values()] returns (original scale: `exp()` for `log_par`, matrices
#'   for `pd_par`), returning a numeric vector. Names of the vector label the
#'   rows. For models built with [jaba_rtmb()] the argument is the parameter
#'   list of the objective instead. For example
#'   `function(v) c(indirect = v$a * v$b)`.
#' @param level Confidence level of the intervals.
#' @return A data frame with columns `term`, `est`, `se`, `z`, `p` (two-sided,
#'   against 0), `lower` and `upper`. The covariance matrix of the values is
#'   attached as `attr(, "cov")` and the Jacobian as `attr(, "jacobian")`.
#' @seealso [jaba_wald()] for a joint test.
#' @export
jaba_delta <- function(fit, fun, level = 0.95) {
  if (!inherits(fit, "jaba_fit")) stop("jaba_delta: needs a jaba_fit from jaba_ml()", call. = FALSE)
  if (!is.function(fun)) stop("jaba_delta: `fun` must be a function of the list of estimates", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1 || !is.finite(level) || level <= 0 || level >= 1) {
    stop("jaba_delta: `level` must be one number between 0 and 1, such as 0.95", call. = FALSE)
  }
  values_at <- values_function(fit)
  g <- function(par) {
    out <- fun(values_at(par))
    if (!is.numeric(out)) stop("jaba_delta: `fun` must return a numeric vector", call. = FALSE)
    as.vector(out)
  }
  est <- fun(values_at(fit$par))
  if (is.null(est)) stop("jaba_delta: `fun` returned NULL (a misspelled name, such as v$bb1?)", call. = FALSE)
  if (!is.numeric(est)) stop("jaba_delta: `fun` must return a numeric vector", call. = FALSE)
  if (length(est) == 0) stop("jaba_delta: `fun` returned no values", call. = FALSE)
  if (any(!is.finite(est))) {
    stop("jaba_delta: `fun` is not finite at the estimates (", paste(format(est[!is.finite(est)]), collapse = ", "),
      ")", call. = FALSE)
  }
  terms <- names(est)
  if (is.null(terms)) terms <- if (length(est) == 1) "g" else paste0("g", seq_along(est))
  terms[terms == ""] <- paste0("g", which(terms == ""))
  est <- as.vector(est)
  labels <- outer_labels(fit$model)
  jac <- richardson_jacobian(g, as.numeric(fit$par), labels)
  dimnames(jac) <- list(terms, labels)
  v <- vcov(fit)
  # 用到的參數（導數不是 0）才需要有共變異；其他參數的 NA 不影響
  used <- which(colSums(abs(jac)) > 0)
  bad <- used[!vapply(used, \(k) all(is.finite(v[k, used])), logical(1))]
  if (length(bad) > 0) {
    stop(sprintf(paste0("jaba_delta: `fun` depends on %s, which %s no standard error (see the warnings of ",
      "summary(fit))"), paste(labels[bad], collapse = ", "), if (length(bad) == 1) "has" else "have"), call. = FALSE)
  }
  cov_g <- jac[, used, drop = FALSE] %*% v[used, used, drop = FALSE] %*% t(jac[, used, drop = FALSE])
  dimnames(cov_g) <- list(terms, terms)
  se <- sqrt(pmax(diag(cov_g), 0))
  crit <- stats::qnorm(1 - (1 - level) / 2)
  # se = 0（fun 不依賴任何估計值）時沒有檢定可做
  z <- ifelse(se > 0, est / se, NA_real_)
  out <- data.frame(term = terms, est = est, se = se, z = z, p = 2 * stats::pnorm(-abs(z)),
    lower = est - crit * se, upper = est + crit * se, row.names = NULL)
  attr(out, "cov") <- cov_g
  attr(out, "jacobian") <- jac
  out
}

#' Wald test of restrictions on the estimates
#'
#' Tests the joint null hypothesis `fun(values) = null` with the Wald
#' statistic `W = d' V^{-1} d`, where `d = fun(values) - null` and `V` its
#' delta-method covariance ([jaba_delta()]). Under the null `W` is
#' chi-square with as many degrees of freedom as `fun` returns values. For
#' example `jaba_wald(fit, function(v) v$b[2:3])` tests `b[2] = b[3] = 0`, and
#' `function(v) v$b[2] - v$b[3]` tests their equality.
#'
#' A restriction that puts a variance or a probability on the edge of its
#' range (for example a random-effect SD of 0) does not follow this reference
#' distribution.
#'
#' @inheritParams jaba_delta
#' @param null Values under the null hypothesis (recycled), default 0.
#' @return An object of class `htest`, with the delta-method table in
#'   `$delta`.
#' @export
jaba_wald <- function(fit, fun, null = 0) {
  d <- jaba_delta(fit, fun)
  if (!is.numeric(null) || !length(null) %in% c(1, nrow(d)) || any(!is.finite(null))) {
    stop(sprintf("jaba_wald: `null` must be one number or %d numbers (one per value of `fun`)", nrow(d)),
      call. = FALSE)
  }
  diff <- d$est - rep_len(null, nrow(d))
  cov_g <- attr(d, "cov")
  ev <- base::eigen(cov_g, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= 1e-10 * max(abs(ev), 1e-300)) {
    stop(paste0("jaba_wald: the covariance of the restrictions is singular (a restriction repeats others, or ",
      "does not depend on the estimates); drop the redundant ones"), call. = FALSE)
  }
  w <- as.numeric(crossprod(diff, solve(cov_g, diff)))
  df <- nrow(d)
  structure(list(statistic = c(W = w), parameter = c(df = df),
    p.value = stats::pchisq(w, df, lower.tail = FALSE), method = "Wald test (delta method)",
    data.name = paste(deparse(substitute(fun)), collapse = " "),
    estimate = stats::setNames(d$est, d$term), delta = d), class = "htest")
}

# par（obj$par 的尺度）→ fun 的參數：BUGS 模式用 jaba_values() 的原尺度清單，jaba_rtmb() 的模式用參數清單
values_function <- function(fit) {
  if (is.null(fit$model$nimble)) {
    return(function(par) fit$model$obj$env$parList(par))
  }
  function(par) {
    fit$par <- stats::setNames(par, names(fit$par))
    jaba_values(fit)
  }
}

# 中心差分加 Richardson 外插（步長 h 與 h/2），每個參數的步長跟著它自己的尺度。
# 差分跨出 fun 的定義域（例如 sqrt(b)、b 接近 0）時把步長縮小再試；一直不是有限值就停下
richardson_jacobian <- function(g, x, labels, h = 1e-4) {
  g0 <- g(x)
  jac <- matrix(0, length(g0), length(x))
  for (k in seq_along(x)) {
    diff_at <- function(s) {
      up <- x
      dn <- x
      up[k] <- x[k] + s
      dn[k] <- x[k] - s
      (g(up) - g(dn)) / (2 * s)
    }
    est_k <- function(step) {
      d1 <- diff_at(step)
      d2 <- diff_at(step / 2)
      (4 * d2 - d1) / 3
    }
    step <- h * max(1, abs(x[k]))
    val <- suppressWarnings(est_k(step))
    tries <- 0
    while (any(!is.finite(val)) && tries < 8) {
      step <- step / 10
      val <- suppressWarnings(est_k(step))
      tries <- tries + 1
    }
    if (any(!is.finite(val))) {
      stop(sprintf(paste0("jaba_delta: the derivative of `fun` with respect to %s is not finite (is `fun` defined ",
        "around the estimate?)"), labels[k]), call. = FALSE)
    }
    jac[, k] <- val
  }
  jac
}
