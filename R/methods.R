# 結果物件的標準方法：coef()、vcov()、logLik()、nobs()、confint()、summary()。
# cond_ecm() 的結果是 jaba_cond_ecm，cond_gibbs() 的結果是 jaba_cond_gibbs。
# 兩者仍然是 list，原本用 $values、$draws 取值的程式不受影響

# ---- cond_ecm() ------------------------------------------------------------------

# 估計的元素：名稱、值、自由參數個數（和 cond_se() 的算法相同）
ecm_elements <- function(fit) {
  setup <- fit$collapse$setup %||% fit$setup
  blocks <- fit$plan[setup$params]
  nm <- unlist(lapply(blocks, \(b) element_names(b$var, fit$values[[b$var]])), use.names = FALSE)
  est <- unlist(lapply(blocks, \(b) fit$values[[b$var]]), use.names = FALSE)
  u_hat <- ecm_pack(blocks, fit$values, ordered_free = TRUE)
  fixed_ok <- unlist(lapply(blocks, \(b) if (is.null(b$free)) rep(TRUE, block_n_free(b)) else b$free))
  list(names = nm, estimate = stats::setNames(est, nm), n_free = sum(is.finite(u_hat) & fixed_ok))
}

# 估計變數的先驗在目標函數裡的那一部分。prior = "ml" 時這些宣告本來就不在目標函數裡，回 0
ecm_prior_part <- function(fit) {
  if (!identical(fit$prior, "map")) return(0)
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  other <- setup$other_decls
  targets <- vapply(cm$ir$decls[other], `[[`, character(1), "target")
  on_par <- other[targets %in% cm$est_vars]
  sum(vapply(on_par, \(k) sum(decl_loglik(cm, k, fit$values)), numeric(1)))
}

#' Standard methods for fits and draws
#'
#' [cond_ecm()] returns a `jaba_cond_ecm` object and [cond_gibbs()] a
#' `jaba_cond_gibbs` object. Both are still lists (`fit$values`,
#' `fit$draws` and the other elements work as before). These methods give
#' the usual accessors.
#'
#' For an ECM fit:
#' * `coef()` gives the estimates as a named vector (`a[3]`), on the scale
#'   of the model.
#' * `vcov()` and `confint()` call [cond_se()] (observed information and the
#'   delta method), so they cost a numerical Hessian. Elements held by
#'   `fix()` or ending on a bound are `NA`.
#' * `logLik()` gives the marginal log-likelihood at the estimate, with the
#'   latent variables of `quadrature()` or `enumerate()` summed out. With
#'   `prior = "ml"` this is the objective, `df` is the number of free
#'   parameters, and `AIC()` and `BIC()` work. With `prior = "map"` the
#'   estimate is a posterior mode and does not maximize the likelihood: the
#'   value is the log-likelihood there (the objective without the priors of
#'   the estimated variables) and `df` is `NA`, so `AIC()` and `BIC()` give
#'   `NA`. Fit with `prior = "ml"` to compare models by them.
#' * `nobs()` gives the number of units of the integrated variable (persons),
#'   or the number of observed values when the model has none.
#' * `summary()` gives a data frame with the estimates, standard errors and
#'   Wald intervals.
#'
#' For Gibbs draws:
#' * `summary()` gives the posterior mean, standard deviation and quantiles
#'   of every monitored element, with the effective sample size `ess` and
#'   `rhat`. With one chain (the default of [cond_gibbs()]) `rhat` is the
#'   split R-hat of that chain (first half against second half; Gelman et
#'   al., 2013): it detects a chain that is still drifting, not a chain stuck
#'   in one of several modes. With `chains` above 1 every chain is split in
#'   two and `rhat` compares all the halves, so chains that sit in different
#'   places show up; give each chain its own starting values (`init`) for
#'   that. `ess` uses the initial monotone sequence estimator of Geyer (1992),
#'   capped at `n * log10(n)` per chain and summed over the chains. Neither is
#'   rank-normalized.
#' * `coef()` gives the posterior means, `vcov()` the posterior covariance
#'   matrix, and `as.matrix()` the draws.
#'
#' @param object,x A fit from [cond_ecm()] or draws from [cond_gibbs()].
#' @param method Passed to [cond_se()].
#' @param se `FALSE` skips the standard errors (no Hessian).
#' @param parm Names or positions of the elements; all by default.
#' @param level Confidence level.
#' @param probs Quantiles of the draws to report.
#' @param ... Not used.
#' @return See above.
#' @references
#' Gelman, A., Carlin, J. B., Stern, H. S., Dunson, D. B., Vehtari, A., and
#' Rubin, D. B. (2013). *Bayesian Data Analysis* (3rd ed.). CRC Press.
#'
#' Geyer, C. J. (1992). Practical Markov chain Monte Carlo. *Statistical
#' Science*, 7(4), 473-483. \doi{10.1214/ss/1177011137}
#' @examples
#' set.seed(1)
#' N <- 200
#' J <- 5
#' person <- rep(seq_len(N), times = J)
#' item <- rep(seq_len(J), each = N)
#' theta <- rnorm(N)
#' y <- rbinom(N * J, 1, plogis(theta[person] - c(-1, -0.5, 0, 0.5, 1)[item]))
#' model <- jaba.ir::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature()
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(model, list(y = y, person = person, item = item, N = N, J = J))
#' fit <- cond_ecm(cm, prior = "ml")
#' coef(fit)
#' logLik(fit)
#' AIC(fit)
#' summary(fit)
#' @name jaba-methods
NULL

#' @rdname jaba-methods
#' @export
coef.jaba_cond_ecm <- function(object, ...) ecm_elements(object)$estimate

#' @rdname jaba-methods
#' @export
vcov.jaba_cond_ecm <- function(object, method = c("hessian", "xpd"), ...) {
  cond_se(object, method = match.arg(method))$vcov
}

#' @rdname jaba-methods
#' @export
logLik.jaba_cond_ecm <- function(object, ...) {
  if (!isTRUE(object$converged)) {
    warning("jaba: the ECM fit did not converge, so logLik() is not at a maximum", call. = FALSE)
  }
  val <- utils::tail(object$objective, 1) - ecm_prior_part(object)
  df <- if (identical(object$prior, "ml")) ecm_elements(object)$n_free else NA_integer_
  structure(val, df = df, nobs = stats::nobs(object), class = "logLik")
}

#' @rdname jaba-methods
#' @export
nobs.jaba_cond_ecm <- function(object, ...) {
  if (!is.null(object$weights)) return(nrow(object$weights))
  cm <- object$cm
  obs <- which(vapply(cm$ir$decls, \(d) identical(d$type, "stoch") && d$target %in% names(cm$data), logical(1)))
  sum(vapply(obs, \(k) sum(!is.na(cm$data[[cm$ir$decls[[k]]$target]])), numeric(1)))
}

#' @rdname jaba-methods
#' @export
confint.jaba_cond_ecm <- function(object, parm, level = 0.95, ...) {
  se <- cond_se(object)
  z <- stats::qnorm(0.5 + level / 2)
  out <- cbind(se$estimate - z * se$se_vector, se$estimate + z * se$se_vector)
  dimnames(out) <- list(names(se$estimate), sprintf("%g %%", 100 * c(0.5 - level / 2, 0.5 + level / 2)))
  if (missing(parm)) out else out[parm, , drop = FALSE]
}

#' @rdname jaba-methods
#' @export
summary.jaba_cond_ecm <- function(object, se = TRUE, level = 0.95, ...) {
  est <- ecm_elements(object)$estimate
  out <- data.frame(par = names(est), estimate = unname(est), se = NA_real_, lower = NA_real_, upper = NA_real_)
  if (isTRUE(se)) {
    s <- cond_se(object)
    z <- stats::qnorm(0.5 + level / 2)
    out$se <- unname(s$se_vector)
    out$lower <- out$estimate - z * out$se
    out$upper <- out$estimate + z * out$se
  }
  attr(out, "prior") <- object$prior
  attr(out, "converged") <- object$converged
  out
}

# ---- cond_gibbs() ----------------------------------------------------------------

# 自共變異：FFT，O(n log n)
mcmc_autocov <- function(x) {
  n <- length(x)
  x <- x - mean(x)
  m <- stats::nextn(2L * n)
  f <- stats::fft(c(x, numeric(m - n)))
  Re(stats::fft(Mod(f)^2, inverse = TRUE))[seq_len(n)] / (m * n)
}

# 有效樣本數：Geyer (1992) 的 initial monotone sequence。相鄰兩個自相關的和，
# 取到第一個不是正數的為止，再壓成不遞增
mcmc_ess <- function(x) {
  n <- length(x)
  if (n < 4L || anyNA(x)) return(NA_real_)
  ac <- mcmc_autocov(x)
  if (!is.finite(ac[1L]) || ac[1L] <= 0) return(NA_real_)
  rho <- ac / ac[1L]
  m <- floor(n / 2)
  pair <- rho[2L * seq_len(m) - 1L] + rho[2L * seq_len(m)]
  stop_at <- which(pair <= 0)[1L]
  if (!is.na(stop_at)) pair <- pair[seq_len(stop_at - 1L)]
  tau <- -1 + 2 * sum(cummin(pair))
  min(n / max(tau, 1 / log10(n)), n * log10(n))
}

# 一條鏈切成前後兩半的 R-hat
mcmc_split_rhat <- function(x) {
  n <- floor(length(x) / 2)
  if (n < 2L || anyNA(x)) return(NA_real_)
  a <- x[seq_len(n)]
  b <- x[length(x) - n + seq_len(n)]
  w <- (stats::var(a) + stats::var(b)) / 2
  if (!is.finite(w) || w <= 0) return(NA_real_)
  between <- n * stats::var(c(mean(a), mean(b)))
  sqrt(((n - 1) / n * w + between / n) / w)
}

# 幾條鏈的 R-hat：每條鏈切成前後兩半，比各段的平均（Gelman et al., 2013 的 split R-hat）。
# 各段取相同長度（最短那條鏈的一半）。只有一條鏈時就是 mcmc_split_rhat()
mcmc_rhat <- function(x, chain = NULL) {
  if (is.null(chain) || length(unique(chain)) < 2L) return(mcmc_split_rhat(x))
  if (anyNA(x)) return(NA_real_)
  parts <- split(x, chain)
  n <- floor(min(lengths(parts)) / 2)
  if (n < 2L) return(NA_real_)
  halves <- unlist(lapply(parts, \(v) list(v[seq_len(n)], v[length(v) - n + seq_len(n)])), recursive = FALSE)
  w <- mean(vapply(halves, stats::var, numeric(1)))
  if (!is.finite(w) || w <= 0) return(NA_real_)
  between <- n * stats::var(vapply(halves, mean, numeric(1)))
  sqrt(((n - 1) / n * w + between / n) / w)
}

# 幾條鏈的有效樣本數：各鏈的相加
mcmc_ess_chains <- function(x, chain = NULL) {
  if (is.null(chain) || length(unique(chain)) < 2L) return(mcmc_ess(x))
  sum(vapply(split(x, chain), mcmc_ess, numeric(1)))
}

#' @rdname jaba-methods
#' @export
summary.jaba_cond_gibbs <- function(object, probs = c(0.025, 0.5, 0.975), ...) {
  d <- object$draws
  if (is.null(d) || ncol(d) == 0L) {
    return(data.frame(par = character(), mean = numeric(), sd = numeric(), ess = numeric(), rhat = numeric()))
  }
  q <- t(apply(d, 2L, stats::quantile, probs = probs, names = FALSE, na.rm = TRUE))
  if (length(probs) == 1L) q <- t(q)
  colnames(q) <- paste0("q", 100 * probs)
  out <- data.frame(par = colnames(d), mean = colMeans(d), sd = apply(d, 2L, stats::sd), q,
    ess = apply(d, 2L, mcmc_ess_chains, chain = object$chain), rhat = apply(d, 2L, mcmc_rhat, chain = object$chain),
    row.names = NULL, check.names = FALSE)
  attr(out, "n_draws") <- nrow(d)
  attr(out, "n_chains") <- object$n_chains %||% 1L
  out
}

#' @rdname jaba-methods
#' @export
coef.jaba_cond_gibbs <- function(object, ...) colMeans(object$draws)

#' @rdname jaba-methods
#' @export
vcov.jaba_cond_gibbs <- function(object, ...) stats::cov(object$draws)

#' @rdname jaba-methods
#' @export
as.matrix.jaba_cond_gibbs <- function(x, ...) x$draws

#' @rdname jaba-methods
#' @export
print.jaba_cond_gibbs <- function(x, ...) {
  d <- x$draws
  n_chains <- x$n_chains %||% 1L
  cat(sprintf("jaba Gibbs draws: %d kept draws of %d monitored elements, %d chain%s%s\n", nrow(d), ncol(d), n_chains,
    if (n_chains > 1L) "s" else "", if (!is.null(x$moves)) " (theta summed out)" else ""))
  acc <- x$accept
  acc <- acc[is.finite(acc)]
  if (length(acc) > 0L) {
    cat(sprintf("MH acceptance: %s\n", paste(sprintf("%s %.2f", names(acc) %||% "all", acc), collapse = ", ")))
  }
  if (ncol(d) > 0L && nrow(d) >= 4L) {
    s <- summary(x)
    print(utils::head(s, 20L), digits = 4L, row.names = FALSE)
    if (nrow(s) > 20L) cat(sprintf("... %d more elements; summary() gives all\n", nrow(s) - 20L))
    low <- sum(s$ess < 100, na.rm = TRUE)
    drift <- sum(s$rhat > 1.05, na.rm = TRUE)
    if (low > 0L) cat(sprintf("note: elements with fewer than 100 effective draws: %d; run more iterations\n", low))
    if (drift > 0L) {
      cat(sprintf("note: elements with split R-hat above 1.05 (%s): %d; run longer\n",
        if (n_chains > 1L) "the chains or their halves differ" else "the two halves of the chain differ", drift))
    }
  }
  invisible(x)
}
