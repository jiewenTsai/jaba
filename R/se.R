# 標準誤（ECM 解之後的資訊矩陣） --------------------------------------------------------
#
# ECM 給的是點估計（ML 或 MAP）。標準誤用觀察資料目標函數（邊際對數概似，MAP 時加上先驗）
# 在解上的負 Hessian 的反矩陣，和 mirt 的 SE.type = "Oakes"、TAM、lavaan 的觀察資訊相同。
# Gibbs 不需要這個：事後標準差直接由抽樣得到。
#
# 作法：在 ECM 的無界尺度 u（正值取 log、Dirichlet 用 log 比、共變數矩陣用 log-Cholesky，
# 同 ecm_pack()）上以中央差分算 Hessian，再用 delta 法轉回原尺度：
#   Cov(x) = J (−H_u)^{-1} J'，J = dx/du。
# 停在範圍上（u 是 ±Inf）或固定（fix()）的元素不估，標準誤是 NA。
# "xpd" 是每個單位分數的外積（Mislevy 1984 的 cross-product），只要 2p 次目標函數，
# 大模型較快，但只適用 ML 且是近似。

#' Standard errors after ECM
#'
#' Observed information at the ECM solution: the negative Hessian of the
#' observed-data objective (marginal log-likelihood under `prior = "ml"`, log
#' posterior under `"map"`), by central differences on ECM's unconstrained
#' scale, carried to the natural scale by the delta method. Elements fixed by
#' `fix()` or ending on a bound get `NA`. Gibbs output needs none of this: its
#' posterior standard deviations come from the draws.
#'
#' @param fit Output of [cond_ecm()].
#' @param method `"hessian"` (observed information, the default) or `"xpd"`
#'   (cross-product of per-unit scores, ML only, needs 2p evaluations instead
#'   of about 2p^2).
#' @param h Step on the unconstrained scale.
#' @return A list with `se` (a list shaped like the estimated values),
#'   `vcov` (natural scale, rows and columns named like `a[3]`), `vcov_free`
#'   (unconstrained scale), `estimate`, `method`, and `n_eval`.
#' @export
cond_se <- function(fit, method = c("hessian", "xpd"), h = 1e-3) {
  method <- match.arg(method)
  if (!inherits(fit, "jaba_cond_ecm")) stop("jaba.cond: cond_se() needs a cond_ecm() fit", call. = FALSE)
  # 壓縮過的 fit 用組型算目標函數（值相同，快很多）
  cm <- fit$collapse$cm %||% fit$cm
  setup <- fit$collapse$setup %||% fit$setup
  # 依總分合併的類裡，每個人的分數向量不同（答對的題目不同），外積要逐人算
  if (method == "xpd" && isTRUE(setup$by_score)) {
    cm <- fit$cm
    setup <- fit$setup
  }
  blocks <- fit$plan[setup$params]
  if (method == "xpd" && fit$prior != "ml") stop("jaba.cond: method = \"xpd\" needs prior = \"ml\"", call. = FALSE)
  if (method == "xpd" && is.null(setup$latent) && !isTRUE(setup$joint)) {
    stop("jaba.cond: method = \"xpd\" needs a quadrature or enumerated variable (per-unit scores)", call. = FALSE)
  }
  if (method == "xpd" && length(setup$other_decls) > 0) {
    other_vars <- unique(unlist(lapply(cm$ir$decls[setup$other_decls], \(d) unlist(lapply(jaba.ir::ir_dist_args(d), all.vars)))))
    if (any(other_vars %in% setup$params)) {
      stop("jaba.cond: method = \"xpd\" needs every declaration with parameters to belong to units of the integrated variable; use method = \"hessian\"",
        call. = FALSE)
    }
  }
  u_hat <- ecm_pack(blocks, fit$values, ordered_free = TRUE)
  fixed_ok <- unlist(lapply(blocks, \(b) if (is.null(b$free)) rep(TRUE, block_n_free(b)) else b$free))
  free <- is.finite(u_hat) & fixed_ok
  p <- sum(free)
  nm <- unlist(lapply(blocks, \(b) element_names(b$var, fit$values[[b$var]])), use.names = FALSE)
  if (p == 0) {
    x0 <- unlist(lapply(blocks, \(b) fit$values[[b$var]]), use.names = FALSE)
    se <- stats::setNames(rep(NA_real_, length(nm)), nm)
    se_list <- lapply(blocks, \(b) {
      x <- fit$values[[b$var]]
      x[] <- NA_real_
      x
    })
    names(se_list) <- vapply(blocks, `[[`, "", "var")
    V <- matrix(NA_real_, length(nm), length(nm), dimnames = list(nm, nm))
    return(structure(list(se = se_list, se_vector = se, vcov = V, vcov_free = matrix(numeric(0), 0, 0),
      estimate = stats::setNames(x0, nm), method = method, n_eval = 0L, info_free = matrix(numeric(0), 0, 0)),
      class = "jaba_cond_se"))
  }
  full <- function(v) {
    u <- u_hat
    u[free] <- v
    u
  }
  n_eval <- 0
  values_at <- function(v) ecm_unpack(blocks, full(v), fit$values, ordered_free = TRUE)
  f <- function(v) {
    n_eval <<- n_eval + 1
    ecm_objective(cm, setup, values_at(v))$value
  }
  v0 <- u_hat[free]
  if (method == "hessian") {
    f0 <- f(v0)
    H <- matrix(0, p, p)
    fp <- fm <- numeric(p)
    for (i in seq_len(p)) {
      e <- replace(numeric(p), i, h)
      fp[i] <- f(v0 + e)
      fm[i] <- f(v0 - e)
      H[i, i] <- (fp[i] - 2 * f0 + fm[i]) / h^2
    }
    if (p >= 2) {
      for (i in seq_len(p - 1)) for (j in (i + 1):p) {
        ei <- replace(numeric(p), i, h)
        ej <- replace(numeric(p), j, h)
        H[i, j] <- H[j, i] <- (f(v0 + ei + ej) - f(v0 + ei - ej) - f(v0 - ei + ej) + f(v0 - ei - ej)) / (4 * h^2)
      }
    }
    info <- -H
  } else {
    g <- function(v) {
      n_eval <<- n_eval + 1
      unit_log_marginal(cm, setup, values_at(v))
    }
    S <- vapply(seq_len(p), \(i) {
      e <- replace(numeric(p), i, h)
      (g(v0 + e) - g(v0 - e)) / (2 * h)
    }, numeric(length(g(v0))))
    S <- matrix(S, ncol = p)
    # 壓縮過：每列是一個組型，外積乘上人數
    info <- if (is.null(setup$freq)) crossprod(S) else crossprod(S, S * setup$freq)
  }
  # 目標函數完全不依賴的元素（例如被 mk = 1 遮掉的負荷）：資訊為 0，不可識別，標準誤 NA
  if (any(!is.finite(info))) {
    warning("jaba.cond: the objective is not finite near the estimate; standard errors of those elements are NA", call. = FALSE)
  }
  flat <- apply(abs(info), 1, max, na.rm = TRUE) <= 1e-8 * max(abs(info), na.rm = TRUE) | apply(!is.finite(info), 1, any)
  vcov_free <- matrix(NA_real_, p, p)
  inv <- tryCatch(solve(info[!flat, !flat, drop = FALSE]), error = function(e) NULL)
  if (is.null(inv)) {
    warning("jaba.cond: the information matrix is singular; standard errors are NA", call. = FALSE)
  } else {
    sub_info <- info[!flat, !flat, drop = FALSE]
    if (nrow(sub_info) > 0 && any(eigen((sub_info + t(sub_info)) / 2, symmetric = TRUE, only.values = TRUE)$values <= 0)) {
      warning("jaba.cond: the information matrix is not positive definite (the fit may not be at a mode); non-positive variances get NA",
        call. = FALSE)
    }
    vcov_free[!flat, !flat] <- inv
  }
  # delta 法：原尺度的 Jacobian（只動 unpack，不算目標函數）
  x_of <- function(v) unlist(lapply(blocks, \(b) values_at(v)[[b$var]]), use.names = FALSE)
  x0 <- x_of(v0)
  Jm <- vapply(seq_len(p), \(i) {
    e <- replace(numeric(p), i, 1e-6)
    (x_of(v0 + e) - x_of(v0 - e)) / 2e-6
  }, numeric(length(x0)))
  Jm <- matrix(Jm, ncol = p)
  Jm[, flat] <- 0
  V <- Jm[, !flat, drop = FALSE] %*% vcov_free[!flat, !flat, drop = FALSE] %*% t(Jm[, !flat, drop = FALSE])
  dimnames(V) <- list(nm, nm)
  se <- sqrt(ifelse(diag(V) < 0, NA_real_, diag(V)))
  # 沒有估的元素（固定、在範圍上）在原尺度的 Jacobian 也是 0，標準誤設成 NA
  touched <- rowSums(abs(Jm)) > 0
  se[!touched] <- NA
  # lasso 的元素剛好在 mu（軟門檻設成 0）：目標在那裡不可微，差分會跨過尖點，標準誤沒有意義
  for (b in Filter(\(b) b$update == "lasso", blocks)) {
    if (!fit$setup$use_prior) next
    at_mu <- fit$values[[b$var]] == laplace_args(cm, b, fit$values)$mu
    se[match(element_names(b$var, fit$values[[b$var]])[at_mu], nm)] <- NA
  }
  se_list <- list()
  pos <- 0
  for (b in blocks) {
    n <- length(fit$values[[b$var]])
    s <- se[pos + seq_len(n)]
    x <- fit$values[[b$var]]
    x[] <- s
    se_list[[b$var]] <- x
    pos <- pos + n
  }
  names(se) <- nm
  structure(list(se = se_list, se_vector = se, vcov = V, vcov_free = vcov_free, estimate = stats::setNames(x0, nm),
    method = method, n_eval = n_eval, info_free = info), class = "jaba_cond_se")
}

element_names <- function(var, x) {
  if (length(x) == 1) var else sprintf("%s[%d]", var, seq_along(x))
}

# 每個單位的對數邊際概似（積分變數的每個單位一個值），給 xpd 用
unit_log_marginal <- function(cm, setup, values) {
  joint <- node_loglik(cm, setup, values)
  # bifactor：同一個人的各組在 g 上不獨立，分數要以人為單位
  if (!is.null(setup$bifactor)) return(bifactor_reduce(setup, joint, 0, person_only = TRUE))
  if (isTRUE(setup$prior_varies)) joint <- joint + latent_log_prior(cm, setup, values)
  if (is.matrix(setup$log_prior_nodes)) {
    joint <- joint + setup$log_prior_nodes
  } else if (!is.null(setup$log_prior_nodes)) {
    joint <- sweep(joint, 2, setup$log_prior_nodes, "+")
  }
  row_logsumexp(joint)
}

#' @export
print.jaba_cond_se <- function(x, ...) {
  cat(sprintf("jaba.cond standard errors (%s, %d objective evaluations)\n", x$method, x$n_eval))
  out <- data.frame(estimate = x$estimate, se = x$se_vector)
  print(utils::head(out, 30), digits = 5)
  if (nrow(out) > 30) cat(sprintf("... %d more\n", nrow(out) - 30))
  invisible(x)
}
