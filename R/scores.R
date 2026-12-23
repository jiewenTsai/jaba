# 個人分數：題目參數固定在 ECM 的解，對每個人的積分變數（一維）求點估計
#
# - wle：Warm (1989) 的加權概似估計，解 S(θ) + J(θ) / (2 I(θ)) = 0
# - jeffreys：Jeffreys 先驗的 MAP，最大化 log L(θ) + ½ log I(θ)，即 S + I′ / (2 I) = 0。
#   兩者差 Σ_k p_k l′_k l″_k / (2I)。θ 是指數族的典型參數時（Rasch、PCM、GPCM、2PL logit、NRM）
#   這一項是 0（Firth 1993）。logit 累積模型（GRM）數值上也是 0（三個 θ 都在 1e-8 內），
#   probit 不是。kits 的「WLE」是這一種
# - map：先驗（模型裡的常態先驗）的後驗眾數
# - eap：ECM 已經算好的事後平均與標準差
#
# I(θ) = Σ_k p_k l′_k²，I′(θ) = Σ_k p_k l′_k (l′_k² + 2 l″_k)，J(θ) = Σ_k p_k l′_k (l″_k + l′_k²)，
# l_k 是類別 k 的對數機率。離散反應列舉每個類別；常態反應的 l″ 是常數，只貢獻 S 與 I。

#' Person scores after an ECM fit
#'
#' With the item parameters fixed at the ECM solution, each person's latent
#' value (one dimension, `|> quadrature()`) is estimated by Warm's weighted
#' likelihood (`"wle"`), the posterior mode under the Jeffreys prior
#' (`"jeffreys"`, the score `kits` calls WLE; it equals Warm's WLE when the
#' latent value is the canonical parameter of an exponential family, as in
#' Rasch, PCM, GPCM, 2PL logit and NRM; numerically also for the logistic graded
#' response model, but not for probit models), the
#' posterior mode under the model's prior (`"map"`), or the posterior mean
#' (`"eap"`).
#'
#' @param fit A fit from [cond_ecm()].
#' @param method `"wle"`, `"jeffreys"`, `"map"` or `"eap"`.
#' @param range Search interval for the estimate.
#' @param tol Stop when the interval is shorter than `tol`.
#' The standard error of wle and jeffreys is the classical `1 / sqrt(I)` at the
#' estimate (as in `TAM::tam.wle()`); `mirt::fscores()` reports a different one.
#'
#' @return A data frame with `theta` and `se` (`1 / sqrt(I)` for wle and
#'   jeffreys, `1 / sqrt(I + prior precision)` for map, the posterior sd for
#'   eap), one row per person.
#' @export
cond_scores <- function(fit, method = c("wle", "jeffreys", "map", "eap"), range = c(-7, 7), tol = 1e-9) {
  method <- match.arg(method)
  setup <- fit$setup
  if (is.null(setup$latent) || length(setup$latent) != 1 || isTRUE(setup$has_discrete) || isTRUE(setup$discrete) ||
    ncol(setup$nodes) != 1 || length(fit$values[[setup$latent]]) != (setup$n_units %||% length(fit$values[[setup$latent]]))) {
    stop("jaba.cond: cond_scores() needs one one-dimensional quadrature() variable", call. = FALSE)
  }
  if (method == "eap") return(data.frame(theta = fit$eap, se = fit$psd))
  cm <- fit$cm
  v <- setup$latent
  n <- length(fit$values[[v]])
  parts <- function(t) score_parts(cm, setup, fit$values, v, t, n)
  prior_prec <- NULL
  g <- function(t) {
    p <- parts(t)
    out <- switch(method,
      wle = p$S + ifelse(p$I > 0, p$J / (2 * p$I), 0),
      jeffreys = p$S + ifelse(p$I > 0, p$I1 / (2 * p$I), 0),
      map = p$S + latent_prior_slope(cm, fit$values, v, t))
    out
  }
  lo <- rep(range[1], n)
  hi <- rep(range[2], n)
  g_lo <- g(lo)
  g_hi <- g(hi)
  # 估計式在區間內不變號時（例如極端分數的 MLE），取 g 指向的端點
  bracket <- !is.na(g_lo) & !is.na(g_hi) & g_lo > 0 & g_hi < 0
  mid <- (lo + hi) / 2
  while (max(hi - lo) > tol) {
    mid <- (lo + hi) / 2
    gm <- g(mid)
    up <- !is.na(gm) & gm > 0
    lo[up] <- mid[up]
    hi[!up] <- mid[!up]
  }
  theta <- (lo + hi) / 2
  theta[!bracket & !is.na(g_lo) & g_lo <= 0] <- range[1]
  theta[!bracket & !is.na(g_hi) & g_hi >= 0] <- range[2]
  p <- parts(theta)
  info <- p$I
  if (method == "map") info <- info + latent_prior_precision(cm, fit$values, v, theta)
  theta[p$I == 0 & method != "map"] <- NA
  data.frame(theta = theta, se = 1 / sqrt(info))
}

# 每個人在 θ = t 的 S、I、I′、J（向量，長度 n）
score_parts <- function(cm, setup, values, v, t, n, h = 1e-4) {
  S <- I <- I1 <- J <- numeric(n)
  for (ch in setup$latent_children) {
    k <- ch$decl
    rows <- !is.na(ch$elem)
    e <- ch$elem[rows]
    at <- function(x) {
      values[[v]][] <- x
      category_logp(cm, k, values)
    }
    L0 <- at(t)
    Lp <- at(t + h)
    Lm <- at(t - h)
    if (is.null(L0$logp)) {
      # 常態反應：l″ 是常數，只貢獻 S 與 I
      d1 <- (Lp$obs - Lm$obs) / (2 * h)
      d2 <- (Lp$obs - 2 * L0$obs + Lm$obs) / h^2
      S <- S + sum_by(d1[rows], e, n)
      I <- I + sum_by(-d2[rows], e, n)
      next
    }
    d1 <- (Lp$logp - Lm$logp) / (2 * h)
    d2 <- (Lp$logp - 2 * L0$logp + Lm$logp) / h^2
    x <- L0$index
    d1_obs <- d1[cbind(which(rows), x[rows])]
    d1_obs[!is.finite(d1_obs)] <- 0
    S <- S + sum_by(d1_obs, e, n)
    p <- exp(L0$logp)
    d1[p == 0 | !is.finite(d1)] <- 0
    d2[p == 0 | !is.finite(d2)] <- 0
    I <- I + sum_by(rowSums(p * d1^2)[rows], e, n)
    I1 <- I1 + sum_by(rowSums(p * d1 * (d1^2 + 2 * d2))[rows], e, n)
    J <- J + sum_by(rowSums(p * d1 * (d2 + d1^2))[rows], e, n)
  }
  list(S = S, I = I, I1 = I1, J = J)
}

# 宣告 k 每一列所有類別的對數機率（n × K）與觀測到的類別位置。常態反應回傳觀測值的對數密度
category_logp <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  x <- decl_target(cm, k, values)
  if (is_ordinal_dist(d$dist)) {
    a <- ordinal_args(cm, k, values)
    return(list(logp = ordinal_logp(d$dist, a$eta, a$cut, a$disc), index = x))
  }
  if (is_cat_dist(d$dist)) return(list(logp = log(cat_prob_matrix(cm, k, values)), index = x))
  if (d$dist %in% c("dbern", "dbin")) {
    size <- if (d$dist == "dbern") rep(1, d$n_rows) else eval_decl(cm, k, jaba.ir::ir_dist_args(d)$size, values)
    K <- max(size) + 1
    logp <- matrix(-Inf, d$n_rows, K)
    tgt <- d$target
    for (j in seq_len(K)) {
      vj <- values
      vj[[tgt]][cm$elem_of_row[[k]]] <- j - 1
      ok <- j - 1 <= size
      logp[ok, j] <- decl_loglik(cm, k, vj)[ok]
    }
    return(list(logp = logp, index = x + 1))
  }
  if (cm$families[[k]]$type == "gauss") return(list(logp = NULL, obs = decl_loglik(cm, k, values)))
  stop(sprintf("jaba.cond: cond_scores() does not handle the %s responses of `%s`", d$dist, d$target), call. = FALSE)
}

latent_prior_slope <- function(cm, values, v, t, h = 1e-4) {
  k <- which(vapply(cm$ir$decls, \(d) d$target == v && d$type == "stoch", logical(1)))
  f <- function(x) {
    values[[v]][] <- x
    out <- numeric(length(x))
    out[cm$elem_of_row[[k]]] <- decl_loglik(cm, k, values)
    out
  }
  (f(t + h) - f(t - h)) / (2 * h)
}

latent_prior_precision <- function(cm, values, v, t, h = 1e-4) {
  -(latent_prior_slope(cm, values, v, t + h, h) - latent_prior_slope(cm, values, v, t - h, h)) / (2 * h)
}
