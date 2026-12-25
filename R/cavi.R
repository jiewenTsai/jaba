# CAVI / CVB：全貝氏座標上升變分推論（不消去 = CAVI，消去 quadrature/enumerate 潛在層 = CVB）
#
# 與 cond_gibbs()、cond_ecm() 共用同一套 cond_plan() 共軛區塊拆解：
#   - normal：q(x) = N(mu, v)，logit 用 Jaakkola–Jordan / Pólya–Gamma 變分下界（c = sqrt(E[eta^2])），
#     probit 用 Albert–Chib 截斷常態下界（log Phi((2y-1) mu_eta) - Var(eta)/2），gauss 用精確期望。
#   - gamma / invgamma：q(tau) = Gamma(a, r) / q(s2) = InvGamma(a, r)，殘差平方含 E[(y - eta)^2] = (E[y]-E[eta])^2 + Var(y) + Var(eta)。
#   - beta：q(p) = Beta(a, b)，dirichlet：q(pi) = Dir(alpha)。
#   - discrete（未消去時）：q(z_i = c) 精確類別分布。
#   - collapse = TRUE（CVB）：當模式標註 |> quadrature() 或 |> enumerate() 時，以格點做精確變分 E 步
#     q*(theta_i)（logsumexp 下界），再對剩餘全部參數塊做座標上升變分 M 步，ELBO 嚴格緊於純平均場 CAVI。
#   - lr_se = TRUE：以 Giordano–Broderick–Jordan (2018) 線性回應變分共變數 V_LR = (I - J)^{-1} V_MF 修正平均場低估的標準差。

#' Coordinate Ascent Variational Inference (CAVI) and Collapsed Variational Bayes (CVB)
#'
#' Full-Bayes variational inference using the conjugate block plan from
#' [cond_plan()]. Every parameter block receives a variational distribution
#' (Gaussian, Gamma, Inverse-Gamma, Beta, Dirichlet, or Categorical), maximizing
#' the Evidence Lower Bound (ELBO) by coordinate ascent.
#'
#' When the model marks a latent variable with `|> quadrature()` or
#' `|> enumerate()` and `collapse = TRUE` (the default when present), that
#' variable is collapsed out on its quadrature/enumeration grid (Collapsed
#' Variational Bayes, CVB), yielding a strictly tighter ELBO than mean-field
#' CAVI while still giving full-Bayes variational posteriors for all other
#' blocks.
#'
#' @param cm A `jaba_cond` object from [cond_model()].
#' @param plan A plan from [cond_plan()].
#' @param collapse Logical or `NULL` (default): `TRUE` collapses the
#'   `quadrature()` / `enumerate()` variable (CVB); `FALSE` gives every block
#'   its own mean-field variational distribution (CAVI); `NULL` defaults to
#'   `TRUE` when a `quadrature()` or `enumerate()` variable is declared.
#' @param n_nodes Number of Gauss–Hermite nodes per dimension when `collapse = TRUE`.
#' @param max_iter Maximum number of CAVI/CVB sweeps (default 500).
#' @param tol Stop when the ELBO change is smaller than `tol` (default `1e-6`).
#' @param init Starting values (a named list like `cm$values`).
#' @param lr_se Logical: compute Linear-Response Variational Bayes covariance
#'   (Giordano, Broderick and Jordan, 2018) on normal blocks when total normal
#'   dimension is `<= lr_max_dim` (default `FALSE` for speed; `vcov(fit, method = "lr")`
#'   can also compute it on demand).
#' @param lr_max_dim Maximum normal-block dimension for automatic `lr_se` (default 150).
#' @param x,object A `jaba_cond_cavi` fit returned by `cond_cavi()`.
#' @param digits Significant digits printed by `print()`.
#' @param method Covariance / standard error method for `vcov()`, `confint()`,
#'   and `summary()`: `"mf"` (mean-field diagonal variational variance, fast) or
#'   `"lr"` (Giordano–Broderick–Jordan Linear-Response Variational Bayes
#'   covariance, capturing posterior correlation across normal blocks).
#' @param parm Optional character or integer subset of parameter names for `confint()`.
#' @param level Credible interval level (default `0.95`).
#' @param ... Unused.
#' @return A `jaba_cond_cavi` object with `means`, `sds`, `q` (per-block
#'   variational parameters), `elbo` (trace), `value` (final ELBO), `converged`,
#'   `iterations`, `collapsed` (`TRUE` for CVB, `FALSE` for CAVI),
#'   `eap`/`psd`/`weights` (when collapsed), and optional `vcov_lr`.
#' @references
#' Giordano, R., Broderick, T., and Jordan, M. I. (2018). Covariances,
#' robustness, and variational Bayes. *Journal of Machine Learning Research*,
#' 19(51), 1–49.
#'
#' Teh, Y. W., Newman, D., and Welling, M. (2006). A collapsed variational
#' Bayesian inference algorithm for latent Dirichlet allocation. *Advances in
#' Neural Information Processing Systems*, 19.
#' @examples
#' set.seed(1)
#' N <- 60
#' J <- 5
#' person <- rep(seq_len(N), each = J)
#' item <- rep(seq_len(J), times = N)
#' y <- rbinom(N * J, 1, plogis(rnorm(N)[person] - seq(-1, 1, length.out = J)[item]))
#' m <- jaba.ir::jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N) |> quadrature(points = 11)
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' cm <- cond_model(m, list(y = y, person = person, item = item, N = N, J = J))
#' fit_cvb <- cond_cavi(cm, collapse = TRUE, lr_se = TRUE)
#' fit_cvb
#' summary(fit_cvb, method = "lr")
#' @export
cond_cavi <- function(cm, plan = cond_plan(cm), collapse = NULL, n_nodes = NULL,
                      max_iter = 500L, tol = 1e-6, init = cm$values,
                      lr_se = FALSE, lr_max_dim = 150L) {
  if (!inherits(cm, "jaba_cond")) stop("jaba: `cm` must come from cond_model()", call. = FALSE)
  if (!inherits(plan, "jaba_cond_plan")) stop("jaba: `plan` must come from cond_plan()", call. = FALSE)
  if (!is.null(cm$cml)) stop("jaba: cond_cavi() does not support conditional ML (cml) models", call. = FALSE)

  lat_vars <- c(cm$latent$quadrature %||% character(), cm$latent$sum %||% character())
  if (is.null(collapse)) collapse <- length(lat_vars) > 0L
  collapse <- isTRUE(collapse)
  if (collapse && length(lat_vars) == 0L) {
    stop("jaba: collapse = TRUE in cond_cavi() requires a quadrature() or enumerate() variable", call. = FALSE)
  }

  # 建立消去層設定（複用 ecm_setup，prior 一律為 "map" 因為 CAVI/CVB 為全貝氏）
  setup <- if (collapse) {
    ecm_setup(cm, plan, prior = "map", n_nodes = n_nodes)
  } else {
    list(latent = NULL, weighted_decls = integer(), other_decls = which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1))),
      use_prior = TRUE, params = names(plan), discrete = FALSE, joint = FALSE)
  }
  active_vars <- setup$params

  # 檢查所有非消去區塊皆為 CAVI 支援的共軛族
  supported <- c("normal", "gamma", "invgamma", "beta", "dirichlet", "discrete")
  for (v in active_vars) {
    b <- plan[[v]]
    if (!b$update %in% supported) {
      stop(sprintf("jaba: cond_cavi() currently supports conjugate blocks (%s); `%s` is `%s`",
        paste(supported, collapse = ", "), v, b$update), call. = FALSE)
    }
    if (b$update == "normal" && any(is.finite(b$support))) {
      stop(sprintf("jaba: cond_cavi() does not yet support truncated normal block `%s`", v), call. = FALSE)
    }
    if (b$update == "normal" && length(b$mvn_children %||% list()) > 0L) {
      stop(sprintf("jaba: cond_cavi() does not yet support multi_normal() children of `%s`", v), call. = FALSE)
    }
    if (b$update == "normal") {
      bad_ch <- Filter(\(ch) !ch$type %in% c("gauss", "logit", "probit"), b$children)
      if (length(bad_ch) > 0L) {
        stop(sprintf("jaba: cond_cavi() supports gauss/logit/probit children for normal block `%s` (got `%s`)",
          v, bad_ch[[1L]]$type), call. = FALSE)
      }
    }
  }

  # 起始值
  values <- cm$values
  for (nm in intersect(names(init), names(values))) {
    values[[nm]][] <- init[[nm]]
  }
  values <- enforce_fixed(cm, values)

  # 初始化每個區塊的變分分布 q
  q <- cavi_init_q(cm, plan, active_vars, values)
  # 預先解析每個宣告中出現的常態區塊與雙線性交互係數 gamma_{pq}（精確計算 E_q[eta^2] 與 E_q[c1^2]）
  meta <- cavi_build_meta(cm, plan, active_vars, setup, values)

  weights <- if (collapse) {
    n_u <- if (isTRUE(setup$joint)) setup$n_units else length(values[[setup$latent]])
    matrix(1 / nrow(setup$nodes), n_u, nrow(setup$nodes))
  } else {
    NULL
  }

  elbo_trace <- numeric(0)
  converged <- FALSE
  # 離散區塊先做一次 E 步 / 權重初始化
  if (collapse) {
    es <- cavi_e_step(cm, plan, setup, q, meta, values)
    weights <- es$weights
  }

  for (it in seq_len(max_iter)) {
    # 1. 依區塊順序做座標上升更新
    for (v in active_vars) {
      b <- plan[[v]]
      q <- switch(b$update,
        normal = cavi_update_normal(cm, plan, setup, b, q, meta, values, weights),
        gamma = cavi_update_gamma(cm, plan, setup, b, q, meta, values, weights),
        invgamma = cavi_update_gamma(cm, plan, setup, b, q, meta, values, weights),
        beta = cavi_update_beta(cm, plan, setup, b, q, meta, values, weights),
        dirichlet = cavi_update_dirichlet(cm, plan, setup, b, q, meta, values, weights),
        discrete = cavi_update_discrete(cm, plan, setup, b, q, meta, values, weights)
      )
    }
    # 2. 若 collapse = TRUE，更新消去層的精確變分權重 q*(theta_i)
    e_ll <- NULL
    if (collapse) {
      es <- cavi_e_step(cm, plan, setup, q, meta, values)
      weights <- es$weights
      e_ll <- es$elbo_units
    }
    # 3. 計算完整 ELBO（嚴格單調不減）
    el <- cavi_elbo(cm, plan, setup, active_vars, q, meta, values, weights, e_ll = e_ll)
    elbo_trace <- c(elbo_trace, el)
    if (it > 1L && is.finite(el) && abs(el - elbo_trace[it - 1L]) < tol) {
      converged <- TRUE
      break
    }
  }

  # 整理回傳均值、標準差與最後 values
  res_vals <- cavi_values_mean(cm, plan, active_vars, q, values)
  means <- list()
  sds <- list()
  for (v in active_vars) {
    st <- cavi_block_summary(plan[[v]], q[[v]])
    means[[v]] <- st$mean
    sds[[v]] <- st$sd
  }
  eap <- psd <- NULL
  if (collapse && !is.null(weights)) {
    nd <- setup$nodes
    if (ncol(nd) == 1L) {
      eap <- as.vector(weights %*% nd[, 1L])
      psd <- sqrt(pmax(as.vector(weights %*% (nd[, 1L]^2)) - eap^2, 0))
    } else {
      eap <- weights %*% nd
      psd <- sqrt(pmax(weights %*% (nd^2) - eap^2, 0))
    }
    if (!isTRUE(setup$joint) && !is.null(setup$latent)) {
      res_vals[[setup$latent]][] <- eap
    }
  }

  out <- structure(list(
    cm = cm,
    plan = plan,
    setup = setup,
    active_vars = active_vars,
    collapsed = collapse,
    method = if (collapse) "cvb" else "cavi",
    q = q,
    means = means,
    sds = sds,
    values = res_vals,
    elbo = elbo_trace,
    value = utils::tail(elbo_trace, 1L),
    iterations = length(elbo_trace),
    converged = converged,
    weights = weights,
    eap = eap,
    psd = psd,
    meta = meta,
    vcov_lr = NULL
  ), class = "jaba_cond_cavi")

  if (isTRUE(lr_se)) {
    n_norm <- sum(vapply(active_vars, \(v) if (plan[[v]]$update == "normal") sum(cavi_free_mask(plan[[v]])) else 0L, integer(1)))
    if (n_norm > 0L && n_norm <= lr_max_dim) {
      out$vcov_lr <- cavi_lr_vcov(out)
    }
  }
  out
}

# ---- 內部狀態與工具函數 ------------------------------------------------------------

cavi_free_mask <- function(b) {
  if (is.null(b$free)) rep(TRUE, b$n_elem) else as.logical(b$free)
}

cavi_init_q <- function(cm, plan, active_vars, values) {
  q <- list()
  for (v in active_vars) {
    b <- plan[[v]]
    fm <- cavi_free_mask(b)
    if (b$update == "normal") {
      mu <- as.numeric(values[[v]])
      va <- ifelse(fm, 0.25, 0)
      q[[v]] <- list(kind = "normal", mean = mu, var = va, prec = ifelse(fm, 4, Inf))
    } else if (b$update %in% c("gamma", "invgamma")) {
      pr <- prior_gamma_part(cm, b, values)
      x0 <- pmax(as.numeric(values[[v]]), 1e-3)
      a <- pmax(pr$shape, 1.5)
      # gamma: E[tau] = a / r = x0 -> r = a / x0; invgamma: E[1/s2] = a / r = 1 / x0 -> r = a * x0
      r <- if (b$update == "gamma") a / x0 else a * x0
      q[[v]] <- list(kind = b$update, shape = a, rate = pmax(r, 1e-6))
    } else if (b$update == "beta") {
      pr <- prior_beta_part(cm, b, values)
      q[[v]] <- list(kind = "beta", a = pmax(pr$a, 0.5), b = pmax(pr$b, 0.5))
    } else if (b$update == "dirichlet") {
      al <- ddirch_alpha(cm, b$prior_decl, values)
      q[[v]] <- list(kind = "dirichlet", alpha = pmax(al, 0.5))
    } else if (b$update == "discrete") {
      K <- length(b$levels)
      q[[v]] <- list(kind = "discrete", prob = matrix(1 / K, b$n_elem, K), levels = b$levels)
    }
  }
  q
}

cavi_block_summary <- function(b, qb) {
  if (qb$kind == "normal") {
    return(list(mean = qb$mean, sd = sqrt(pmax(qb$var, 0))))
  }
  if (qb$kind == "gamma") {
    m <- qb$shape / qb$rate
    s <- sqrt(qb$shape) / qb$rate
    return(list(mean = m, sd = s))
  }
  if (qb$kind == "invgamma") {
    m <- ifelse(qb$shape > 1, qb$rate / (qb$shape - 1), qb$rate / qb$shape)
    s <- ifelse(qb$shape > 2, qb$rate / ((qb$shape - 1) * sqrt(qb$shape - 2)), NA_real_)
    return(list(mean = m, sd = s))
  }
  if (qb$kind == "beta") {
    ab <- qb$a + qb$b
    m <- qb$a / ab
    s <- sqrt(qb$a * qb$b / (ab^2 * (ab + 1)))
    return(list(mean = m, sd = s))
  }
  if (qb$kind == "dirichlet") {
    s0 <- sum(qb$alpha)
    m <- qb$alpha / s0
    s <- sqrt(m * (1 - m) / (s0 + 1))
    return(list(mean = m, sd = s))
  }
  if (qb$kind == "discrete") {
    m <- as.vector(qb$prob %*% qb$levels)
    s <- sqrt(pmax(as.vector(qb$prob %*% (qb$levels^2)) - m^2, 0))
    return(list(mean = m, sd = s))
  }
  list(mean = numeric(), sd = numeric())
}

# 把目前變分均值寫入 values（用於線性預測子求值）；gamma 放 E[tau]=a/r，invgamma 放 r/a 使 1/sd^2 = E[1/s2]
cavi_values_eval <- function(cm, plan, active_vars, q, values) {
  out <- values
  for (v in active_vars) {
    qb <- q[[v]]
    if (qb$kind == "normal") {
      out[[v]][] <- qb$mean
    } else if (qb$kind == "gamma") {
      out[[v]][] <- qb$shape / qb$rate
    } else if (qb$kind == "invgamma") {
      out[[v]][] <- qb$rate / qb$shape
    } else if (qb$kind == "beta") {
      out[[v]][] <- qb$a / (qb$a + qb$b)
    } else if (qb$kind == "dirichlet") {
      out[[v]][] <- qb$alpha / sum(qb$alpha)
    } else if (qb$kind == "discrete") {
      out[[v]][] <- qb$levels[max.col(qb$prob, ties.method = "first")]
    }
  }
  enforce_fixed(cm, out)
}

# 給使用者回傳的後驗均值 values（invgamma 回報 E[s2] = rate/(shape-1) 而非 1/E[1/s2]）
cavi_values_mean <- function(cm, plan, active_vars, q, values) {
  out <- cavi_values_eval(cm, plan, active_vars, q, values)
  for (v in active_vars) {
    if (q[[v]]$kind == "invgamma") {
      out[[v]][] <- cavi_block_summary(plan[[v]], q[[v]])$mean
    }
  }
  enforce_fixed(cm, out)
}

# ---- 預先解析各宣告的常態變數與雙線性交互係數（一次計算，零重複） --------------------

cavi_build_meta <- function(cm, plan, active_vars, setup, values) {
  norm_vars <- active_vars[vapply(active_vars, \(v) plan[[v]]$update == "normal", logical(1))]
  scale_vars <- active_vars[vapply(active_vars, \(v) plan[[v]]$update %in% c("gamma", "invgamma"), logical(1))]
  stoch_ks <- which(vapply(cm$ir$decls, \(d) d$type == "stoch", logical(1)))

  # 為每個常態區塊記住它在每個子宣告的 child 對應
  child_of <- list()
  for (v in active_vars) {
    for (ch in plan[[v]]$children) {
      key <- paste0(ch$decl, ":", v)
      child_of[[key]] <- ch
    }
  }

  decl_meta <- list()
  vj <- keep_seed({
    set.seed(20261225L)
    jitter_values(cm, values)
  })
  for (k in stoch_ks) {
    fam <- cm$families[[k]]
    if (!fam$type %in% c("gauss", "logit", "probit")) next
    n_rows <- cm$ir$decls[[k]]$n_rows
    # 找出出現在此宣告線性預測子 fam$eta 的常態區塊
    eta_vars <- intersect(norm_vars, all.vars(fam$eta))
    # 驗證每個變數的每列元素對應
    elem_map <- list()
    for (v in eta_vars) {
      ch <- child_of[[paste0(k, ":", v)]]
      if (!is.null(ch) && !isTRUE(ch$dynamic) && !is.null(ch$elem)) {
        elem_map[[v]] <- ch$elem
      }
    }
    eta_vars <- names(elem_map)
    # 偵測兩兩雙線性交叉項 gamma_{p,q} = eta(1,1) - eta(1,0) - eta(0,1) + eta(0,0)（例如 2PL 的 a * theta 或 a * (theta - b)）
    pairs <- list()
    if (length(eta_vars) >= 2L) {
      for (i in seq_len(length(eta_vars) - 1L)) {
        for (j in seq.int(i + 1L, length(eta_vars))) {
          v1 <- eta_vars[i]; v2 <- eta_vars[j]
          eval_pair <- function(a1, a2) {
            vv <- vj
            vv[[v1]][] <- a1
            vv[[v2]][] <- a2
            rep_len(eval_decl(cm, k, fam$eta, vv), n_rows)
          }
          g12 <- eval_pair(1, 1) - eval_pair(1, 0) - eval_pair(0, 1) + eval_pair(0, 0)
          if (max(abs(g12)) > 1e-10) {
            pairs[[length(pairs) + 1L]] <- list(v1 = v1, v2 = v2, gamma = g12,
              e1 = elem_map[[v1]], e2 = elem_map[[v2]])
          }
        }
      }
    }
    # 找出進入 fam$scale 的 gamma/invgamma 精確度／變異數區塊（算 E[log(1/sd^2)] 用）
    sc_var <- NULL
    sc_child <- NULL
    if (fam$type == "gauss" && !is.null(fam$scale)) {
      hit_sc <- intersect(scale_vars, all.vars(fam$scale))
      if (length(hit_sc) == 1L) {
        sc_var <- hit_sc[1L]
        sc_child <- child_of[[paste0(k, ":", sc_var)]]
      }
    }
    decl_meta[[as.character(k)]] <- list(
      k = k, type = fam$type, n_rows = n_rows,
      eta_vars = eta_vars, elem_map = elem_map, pairs = pairs,
      scale_var = sc_var, scale_child = sc_child
    )
  }
  list(decls = decl_meta, child_of = child_of, norm_vars = norm_vars, scale_vars = scale_vars)
}

# 取得變數 v 的變異數向量對映到宣告 k 的每列（缺值補 0）
cavi_row_var <- function(q, v, elem, n_rows) {
  out <- numeric(n_rows)
  ok <- !is.na(elem)
  if (any(ok)) out[ok] <- q[[v]]$var[elem[ok]]
  out
}

# 精確計算宣告 k 線性預測子 eta 的 E_q[eta] 與 Var_q(eta)（對所有仿射與雙線性模型完全精確）
cavi_eta_moments <- function(cm, k, q, meta, vals_eval) {
  fam <- cm$families[[k]]
  dm <- meta$decls[[as.character(k)]]
  n_rows <- cm$ir$decls[[k]]$n_rows
  mu <- rep_len(eval_decl(cm, k, fam$eta, vals_eval), n_rows)
  var_eta <- numeric(n_rows)
  if (!is.null(dm) && length(dm$eta_vars) > 0L) {
    for (v in dm$eta_vars) {
      vr <- cavi_row_var(q, v, dm$elem_map[[v]], n_rows)
      if (!any(vr > 0)) next
      v0 <- vals_eval; v0[[v]][] <- 0
      v1 <- vals_eval; v1[[v]][] <- 1
      c1 <- rep_len(eval_decl(cm, k, fam$eta, v1), n_rows) - rep_len(eval_decl(cm, k, fam$eta, v0), n_rows)
      var_eta <- var_eta + (c1^2) * vr
    }
    for (pr in dm$pairs) {
      vr1 <- cavi_row_var(q, pr$v1, pr$e1, n_rows)
      vr2 <- cavi_row_var(q, pr$v2, pr$e2, n_rows)
      var_eta <- var_eta + (pr$gamma^2) * vr1 * vr2
    }
  }
  list(mean = mu, var = var_eta, e2 = mu^2 + var_eta)
}

# 計算更新常態區塊 b 時，子宣告 k 的精確 E_{q_{-b}}[c1^2] 與 E_{q_{-b}}[c0 * c1]
cavi_normal_child_moments <- function(cm, b, child, q, meta, vals_eval) {
  k <- child$decl
  fam <- cm$families[[k]]
  n_rows <- cm$ir$decls[[k]]$n_rows
  v0 <- vals_eval; v0[[b$var]][] <- 0
  v1 <- vals_eval; v1[[b$var]][] <- 1
  c0 <- rep_len(eval_decl(cm, k, fam$eta, v0), n_rows)
  c1 <- rep_len(eval_decl(cm, k, fam$eta, v1), n_rows) - c0
  e_c1_sq <- c1^2
  e_c0_c1 <- c0 * c1
  dm <- meta$decls[[as.character(k)]]
  if (!is.null(dm) && length(dm$pairs) > 0L) {
    for (pr in dm$pairs) {
      if (identical(pr$v1, b$var) || identical(pr$v2, b$var)) {
        other <- if (identical(pr$v1, b$var)) pr$v2 else pr$v1
        e_other <- if (identical(pr$v1, b$var)) pr$e2 else pr$e1
        vr_o <- cavi_row_var(q, other, e_other, n_rows)
        if (!any(vr_o > 0)) next
        e_c1_sq <- e_c1_sq + (pr$gamma^2) * vr_o
        # 交叉項 Cov(c0, c1) = gamma * (dc0 / d_other) * var(other)
        u0 <- v0; u0[[other]][] <- 0
        u1 <- v0; u1[[other]][] <- 1
        dc0 <- rep_len(eval_decl(cm, k, fam$eta, u1), n_rows) - rep_len(eval_decl(cm, k, fam$eta, u0), n_rows)
        e_c0_c1 <- e_c0_c1 + pr$gamma * dc0 * vr_o
      }
    }
  }
  list(c0 = c0, c1 = c1, e_c1_sq = e_c1_sq, e_c0_c1 = e_c0_c1)
}

# 穩定計算 -log(1 + exp(xi)) + xi/2 = -xi/2 - log1p(exp(-xi))（xi >= 0）
cavi_jj_const <- function(xi) {
  xi <- pmax(abs(xi), 0)
  -0.5 * xi - log1p(exp(-xi))
}

# 宣告 k 的變分期望對數密度（每個列回傳一個數；用於 E 步與 ELBO）
cavi_decl_expected_ll <- function(cm, k, q, meta, vals_eval) {
  d <- cm$ir$decls[[k]]
  fam <- cm$families[[k]]
  n_rows <- d$n_rows
  y <- decl_target(cm, k, vals_eval)
  if (fam$type == "logit") {
    em <- cavi_eta_moments(cm, k, q, meta, vals_eval)
    size <- rep_len(eval_decl(cm, k, fam$size, vals_eval), n_rows)
    xi <- sqrt(pmax(em$e2, 0))
    return((y - 0.5 * size) * em$mean + size * cavi_jj_const(xi))
  }
  if (fam$type == "probit") {
    em <- cavi_eta_moments(cm, k, q, meta, vals_eval)
    sgn <- ifelse(y > 0.5, 1, -1)
    return(stats::pnorm(sgn * em$mean, log.p = TRUE) - 0.5 * em$var)
  }
  if (fam$type == "gauss") {
    em <- cavi_eta_moments(cm, k, q, meta, vals_eval)
    resp <- if (fam$log_response) log(y) else y
    var_y <- if (!is.null(q[[d$target]]) && identical(q[[d$target]]$kind, "normal")) {
      q[[d$target]]$var[cm$elem_of_row[[k]]]
    } else {
      0
    }
    e_r2 <- (resp - em$mean)^2 + var_y + em$var
    sd_eval <- rep_len(eval_decl(cm, k, fam$scale, vals_eval), n_rows)
    e_prec <- 1 / (sd_eval^2)
    dm <- meta$decls[[as.character(k)]]
    if (!is.null(dm) && !is.null(dm$scale_var) && !is.null(dm$scale_child)) {
      sv <- dm$scale_var
      qs <- q[[sv]]
      c1 <- precision_coef(cm, sv, dm$scale_child, vals_eval)
      el <- dm$scale_child$elem
      e_log_prec <- log(pmax(c1, 1e-300)) + digamma(qs$shape[el]) - log(pmax(qs$rate[el], 1e-300))
    } else {
      e_log_prec <- log(pmax(e_prec, 1e-300))
    }
    ll <- 0.5 * e_log_prec - 0.5 * log(2 * pi) - 0.5 * e_prec * e_r2
    if (fam$log_response) ll <- ll - resp
    return(ll)
  }
  if (fam$type == "prob") {
    # Beta 區塊子宣告：prob 直接對應某個 beta 區塊元素
    size <- rep_len(eval_decl(cm, k, fam$size, vals_eval), n_rows)
    pvars <- intersect(names(q), all.vars(fam$prob))
    bv <- Filter(\(v) identical(q[[v]]$kind, "beta"), pvars)
    if (length(bv) == 1L) {
      v <- bv[1L]
      ch <- meta$child_of[[paste0(k, ":", v)]]
      if (!is.null(ch)) {
        ch_now <- child_at(cm, ch, vals_eval)
        el <- ch_now$elem
        qb <- q[[v]]
        elogp <- digamma(qb$a[el]) - digamma(qb$a[el] + qb$b[el])
        elog1mp <- digamma(qb$b[el]) - digamma(qb$a[el] + qb$b[el])
        lc <- if (d$dist == "dbin") lchoose(size, y) else 0
        return(lc + y * elogp + (size - y) * elog1mp)
      }
    }
  }
  if (d$dist == "dcat") {
    # Dirichlet 區塊子宣告：z ~ dcat(prob = pi)
    pvars <- intersect(names(q), all.vars(jaba.ir::ir_dist_args(d)$prob))
    dv <- Filter(\(v) identical(q[[v]]$kind, "dirichlet"), pvars)
    if (length(dv) == 1L) {
      al <- q[[dv[1L]]]$alpha
      elogpi <- digamma(al) - digamma(sum(al))
      return(elogpi[as.integer(y)])
    }
  }
  decl_loglik(cm, k, vals_eval)
}

# ---- 各區塊的座標上升更新 ----------------------------------------------------------

cavi_update_normal <- function(cm, plan, setup, b, q, meta, values, weights) {
  vals_eval <- cavi_values_eval(cm, plan, setup$params, q, values)
  # 1. 先驗部分（支援常數先驗、常態階層先驗、以及 gamma/invgamma 尺度先驗）
  part <- if (b$prior_decl %in% setup$weighted_decls) {
    expected_prior_normal_part(cm, setup, b, vals_eval, weights)
  } else {
    prior_normal_part(cm, b, vals_eval)
  }
  # 2. 每個子宣告的期望二次貢獻
  for (child in b$children) {
    k <- child$decl
    on_latent <- k %in% setup$weighted_decls
    n_q <- if (on_latent) nrow(setup$nodes) else 1L
    fam <- cm$families[[k]]
    n_rows <- cm$ir$decls[[k]]$n_rows
    for (qi in seq_len(n_q)) {
      vq <- if (on_latent) set_node(setup, vals_eval, qi) else vals_eval
      w <- if (on_latent) node_weight(setup, weights, k, qi) else rep(1, n_rows)
      ch <- child_at(cm, child, vq)
      rows <- which(!is.na(ch$elem))
      if (length(rows) == 0L) next
      e <- ch$elem[rows]
      wr <- rep_len(w, n_rows)[rows]
      y <- decl_target(cm, k, vq)[rows]
      mom <- cavi_normal_child_moments(cm, b, ch, q, meta, vq)
      c1 <- mom$c1[rows]
      e_c1_sq <- mom$e_c1_sq[rows]
      e_c0_c1 <- mom$e_c0_c1[rows]
      if (fam$type == "logit") {
        em <- cavi_eta_moments(cm, k, q, meta, vq)
        size <- rep_len(eval_decl(cm, k, fam$size, vq), n_rows)[rows]
        xi <- sqrt(pmax(em$e2[rows], 0))
        om <- pg_mean(size, xi)
        part$prec <- part$prec + sum_by(wr * om * e_c1_sq, e, b$n_elem)
        part$num <- part$num + sum_by(wr * ((y - 0.5 * size) * c1 - om * e_c0_c1), e, b$n_elem)
      } else if (fam$type == "probit") {
        em <- cavi_eta_moments(cm, k, q, meta, vq)
        z_bar <- probit_latent_mean(y, em$mean[rows])
        part$prec <- part$prec + sum_by(wr * e_c1_sq, e, b$n_elem)
        part$num <- part$num + sum_by(wr * (z_bar * c1 - e_c0_c1), e, b$n_elem)
      } else if (fam$type == "gauss") {
        resp <- if (fam$log_response) log(y) else y
        sd_v <- rep_len(eval_decl(cm, k, fam$scale, vq), n_rows)[rows]
        pr_r <- 1 / (sd_v^2)
        part$prec <- part$prec + sum_by(wr * pr_r * e_c1_sq, e, b$n_elem)
        part$num <- part$num + sum_by(wr * pr_r * (resp * c1 - e_c0_c1), e, b$n_elem)
      }
    }
  }
  fm <- cavi_free_mask(b)
  prec <- pmax(part$prec, 1e-12)
  mu_new <- ifelse(fm & is.finite(part$num / prec), part$num / prec, q[[b$var]]$mean)
  var_new <- ifelse(fm, 1 / prec, 0)
  q[[b$var]]$mean <- mu_new
  q[[b$var]]$var <- var_new
  q[[b$var]]$prec <- ifelse(fm, prec, Inf)
  q
}

cavi_update_gamma <- function(cm, plan, setup, b, q, meta, values, weights) {
  vals_eval <- cavi_values_eval(cm, plan, setup$params, q, values)
  part <- prior_gamma_part(cm, b, vals_eval)
  for (child in b$children) {
    k <- child$decl
    on_latent <- k %in% setup$weighted_decls
    n_q <- if (on_latent) nrow(setup$nodes) else 1L
    fam <- cm$families[[k]]
    d <- cm$ir$decls[[k]]
    n_rows <- d$n_rows
    for (qi in seq_len(n_q)) {
      vq <- if (on_latent) set_node(setup, vals_eval, qi) else vals_eval
      w <- if (on_latent) node_weight(setup, weights, k, qi) else rep(1, n_rows)
      ch <- child_at(cm, child, vq)
      rows <- which(!is.na(ch$elem))
      if (length(rows) == 0L) next
      e <- ch$elem[rows]
      wr <- rep_len(w, n_rows)[rows]
      resp <- decl_target(cm, k, vq)[rows]
      if (fam$log_response) resp <- log(resp)
      em <- cavi_eta_moments(cm, k, q, meta, vq)
      var_y <- if (!is.null(q[[d$target]]) && identical(q[[d$target]]$kind, "normal")) {
        q[[d$target]]$var[cm$elem_of_row[[k]][rows]]
      } else {
        0
      }
      e_r2 <- (resp - em$mean[rows])^2 + var_y + em$var[rows]
      c1 <- precision_coef(cm, b$var, ch, vq)
      part$shape <- part$shape + sum_by(0.5 * wr, e, b$n_elem)
      part$rate <- part$rate + sum_by(0.5 * wr * c1 * e_r2, e, b$n_elem)
    }
  }
  fm <- cavi_free_mask(b)
  q[[b$var]]$shape <- ifelse(fm, pmax(part$shape, 1e-6), q[[b$var]]$shape)
  q[[b$var]]$rate <- ifelse(fm, pmax(part$rate, 1e-12), q[[b$var]]$rate)
  q
}

cavi_update_beta <- function(cm, plan, setup, b, q, meta, values, weights) {
  vals_eval <- cavi_values_eval(cm, plan, setup$params, q, values)
  part <- prior_beta_part(cm, b, vals_eval)
  for (child in b$children) {
    k <- child$decl
    on_latent <- k %in% setup$weighted_decls
    n_q <- if (on_latent) nrow(setup$nodes) else 1L
    for (qi in seq_len(n_q)) {
      vq <- if (on_latent) set_node(setup, vals_eval, qi) else vals_eval
      w <- if (on_latent) node_weight(setup, weights, k, qi) else 1
      p <- child_beta_part(cm, b, child, vq, weight = w)
      part$a <- part$a + p$a
      part$b <- part$b + p$b
    }
  }
  fm <- cavi_free_mask(b)
  q[[b$var]]$a <- ifelse(fm, pmax(part$a, 1e-6), q[[b$var]]$a)
  q[[b$var]]$b <- ifelse(fm, pmax(part$b, 1e-6), q[[b$var]]$b)
  q
}

cavi_update_dirichlet <- function(cm, plan, setup, b, q, meta, values, weights) {
  vals_eval <- cavi_values_eval(cm, plan, setup$params, q, values)
  al <- ddirch_alpha(cm, b$prior_decl, vals_eval)
  for (child in b$children) {
    k <- child$decl
    on_latent <- k %in% setup$weighted_decls
    if (on_latent) {
      for (qi in seq_len(nrow(setup$nodes))) {
        vq <- set_node(setup, vals_eval, qi)
        w <- node_weight(setup, weights, k, qi)
        al <- al + child_dirichlet_part(cm, b, child, vq, weight = w)
      }
    } else if (!is.null(q[[child$target]]) && identical(q[[child$target]]$kind, "discrete")) {
      al <- al + colSums(q[[child$target]]$prob)
    } else {
      al <- al + child_dirichlet_part(cm, b, child, vals_eval, weight = 1)
    }
  }
  q[[b$var]]$alpha <- pmax(al, 1e-6)
  q
}

cavi_update_discrete <- function(cm, plan, setup, b, q, meta, values, weights) {
  vals_eval <- cavi_values_eval(cm, plan, setup$params, q, values)
  K <- length(b$levels)
  lw <- matrix(0, b$n_elem, K)
  e_pr <- cm$elem_of_row[[b$prior_decl]]
  for (ci in seq_len(K)) {
    vc <- vals_eval
    vc[[b$var]][] <- b$levels[ci]
    lp <- sum_by(cavi_decl_expected_ll(cm, b$prior_decl, q, meta, vc), e_pr, b$n_elem)
    for (ch in b$children) {
      ll <- cavi_decl_expected_ll(cm, ch$decl, q, meta, vc)
      ch_c <- child_at(cm, ch, vc)
      rows <- which(!is.na(ch_c$elem))
      if (length(rows) > 0L) lp <- lp + sum_by(ll[rows], ch_c$elem[rows], b$n_elem)
    }
    lw[, ci] <- lp
  }
  top <- apply(lw, 1L, max)
  p <- exp(lw - top)
  q[[b$var]]$prob <- p / rowSums(p)
  q
}

# ---- 消去層的變分 E 步（CVB：精確格點 q*(theta_i) / q*(z_i)） -----------------------

cavi_e_step <- function(cm, plan, setup, q, meta, values) {
  vals_eval <- cavi_values_eval(cm, plan, setup$params, q, values)
  Q <- nrow(setup$nodes)
  n_u <- if (isTRUE(setup$joint)) setup$n_units else length(values[[setup$latent]])
  lw <- matrix(0, n_u, Q)
  if (!is.null(setup$log_prior_nodes)) {
    lw <- lw + matrix(setup$log_prior_nodes, n_u, Q, byrow = TRUE)
  }
  for (qi in seq_len(Q)) {
    vq <- set_node(setup, vals_eval, qi)
    col_lp <- numeric(n_u)
    if (isTRUE(setup$prior_varies) && !is.null(setup$latent_prior)) {
      ll_p <- cavi_decl_expected_ll(cm, setup$latent_prior, q, meta, vq)
      col_lp <- col_lp + sum_by(ll_p, setup$latent_prior_elem, n_u)
    }
    for (k in setup$latent_decls) {
      ll <- cavi_decl_expected_ll(cm, k, q, meta, vq)
      el <- latent_elem(setup, k)
      rows <- which(!is.na(el))
      if (length(rows) > 0L) col_lp <- col_lp + sum_by(ll[rows], el[rows], n_u)
    }
    lw[, qi] <- lw[, qi] + col_lp
  }
  top <- apply(lw, 1L, max)
  lse <- top + log(rowSums(exp(lw - top)))
  W <- exp(lw - lse)
  list(weights = W, elbo_units = sum(lse))
}

# ---- 完整 ELBO 計算（精確下界：期望對數聯合密度 + 熵） -------------------------------

cavi_elbo <- function(cm, plan, setup, active_vars, q, meta, values, weights, e_ll = NULL) {
  vals_eval <- cavi_values_eval(cm, plan, active_vars, q, values)
  elbo <- 0

  # 1. 觀測與中間隨機宣告的期望對數概似（排除活躍參數區塊自身的先驗宣告，先驗併入 -KL）
  prior_decls <- vapply(active_vars, \(v) plan[[v]]$prior_decl, integer(1))
  if (!is.null(setup$latent)) {
    # 消去層的所有子宣告與先驗已經精確包進 e_ll = sum_i logsumexp_q(lw_iq)
    if (is.null(e_ll)) e_ll <- cavi_e_step(cm, plan, setup, q, meta, values)$elbo_units
    elbo <- elbo + e_ll
    rem_obs <- setdiff(setup$other_decls, prior_decls)
    for (k in rem_obs) {
      elbo <- elbo + sum(cavi_decl_expected_ll(cm, k, q, meta, vals_eval))
    }
  } else {
    obs_decls <- setdiff(setup$other_decls, prior_decls)
    for (k in obs_decls) {
      elbo <- elbo + sum(cavi_decl_expected_ll(cm, k, q, meta, vals_eval))
    }
  }

  # 2. 每個活躍參數區塊的 E_q[log p(x_b)] + H(q_b) = -KL(q_b || p_b)
  for (v in active_vars) {
    b <- plan[[v]]
    qb <- q[[v]]
    fm <- cavi_free_mask(b)
    if (!any(fm)) next
    if (qb$kind == "normal") {
      # 支援階層先驗：用 cavi_decl_expected_ll 算 E_q[log p(x_b)]，再加上常態熵
      e_logp <- sum(cavi_decl_expected_ll(cm, b$prior_decl, q, meta, vals_eval)[fm])
      ent <- sum(0.5 * log(2 * pi * exp(1) * pmax(qb$var[fm], 1e-300)))
      elbo <- elbo + e_logp + ent
    } else if (qb$kind %in% c("gamma", "invgamma")) {
      pr <- prior_gamma_part(cm, b, vals_eval)
      a0 <- pr$shape[fm]; r0 <- pr$rate[fm]
      a <- qb$shape[fm]; r <- qb$rate[fm]
      neg_kl <- (a0 - a) * digamma(a) - lgamma(a0) + lgamma(a) +
        a0 * log(r0) - a * log(r) + a - r0 * (a / r)
      elbo <- elbo + sum(neg_kl)
    } else if (qb$kind == "beta") {
      pr <- prior_beta_part(cm, b, vals_eval)
      a0 <- pr$a[fm]; b0 <- pr$b[fm]
      a <- qb$a[fm]; bb <- qb$b[fm]
      neg_kl <- lbeta(a, bb) - lbeta(a0, b0) + (a0 - a) * digamma(a) +
        (b0 - bb) * digamma(bb) + (a + bb - a0 - b0) * digamma(a + bb)
      elbo <- elbo + sum(neg_kl)
    } else if (qb$kind == "dirichlet") {
      a0 <- ddirch_alpha(cm, b$prior_decl, vals_eval)
      a <- qb$alpha
      neg_kl <- sum(lgamma(a)) - lgamma(sum(a)) - sum(lgamma(a0)) + lgamma(sum(a0)) +
        sum((a0 - a) * (digamma(a) - digamma(sum(a))))
      elbo <- elbo + neg_kl
    } else if (qb$kind == "discrete") {
      # E_q[log p(z)] + H(q(z))
      P_m <- qb$prob
      ent <- -sum(ifelse(P_m > 0, P_m * log(P_m), 0))
      # 先驗期望對數機率
      e_logp <- 0
      for (ci in seq_along(qb$levels)) {
        vc <- vals_eval; vc[[v]][] <- qb$levels[ci]
        e_logp <- e_logp + sum(P_m[, ci] * cavi_decl_expected_ll(cm, b$prior_decl, q, meta, vc))
      }
      elbo <- elbo + e_logp + ent
    }
  }
  elbo
}

# ---- Giordano–Broderick–Jordan (2018) 線性回應變分共變數 V_LR = (I - J)^{-1} V_MF -----

cavi_lr_vcov <- function(fit, eps = 1e-4) {
  cm <- fit$cm; plan <- fit$plan; setup <- fit$setup; meta <- fit$meta
  active <- fit$active_vars
  norm_v <- active[vapply(active, \(v) plan[[v]]$update == "normal" && any(cavi_free_mask(plan[[v]])), logical(1))]
  if (length(norm_v) == 0L) return(matrix(numeric(0), 0L, 0L))

  idx_list <- lapply(norm_v, \(v) which(cavi_free_mask(plan[[v]])))
  names(idx_list) <- norm_v
  lens <- lengths(idx_list)
  P <- sum(lens)
  nm <- unlist(lapply(norm_v, \(v) {
    all_nm <- element_names(v, fit$values[[v]])
    all_nm[idx_list[[v]]]
  }), use.names = FALSE)

  pack_mu <- function(q_obj) unlist(lapply(norm_v, \(v) q_obj[[v]]$mean[idx_list[[v]]]), use.names = FALSE)
  unpack_mu <- function(vec, q_base) {
    q2 <- q_base
    off <- 0L
    for (v in norm_v) {
      k <- lens[[v]]
      q2[[v]]$mean[idx_list[[v]]] <- vec[off + seq_len(k)]
      off <- off + k
    }
    q2
  }
  v_mf <- unlist(lapply(norm_v, \(v) fit$q[[v]]$var[idx_list[[v]]]), use.names = FALSE)

  # 一次平行（Jacobi）固定點平均數映射 M(mu)：對每個常態區塊在給定其他區塊 mu 下重算新均值
  jacobi_map <- function(mu_vec) {
    q_in <- unpack_mu(mu_vec, fit$q)
    w_now <- if (isTRUE(fit$collapsed)) cavi_e_step(cm, plan, setup, q_in, meta, fit$values)$weights else NULL
    q_out <- q_in
    for (v in norm_v) {
      q_tmp <- cavi_update_normal(cm, plan, setup, plan[[v]], q_in, meta, fit$values, w_now)
      q_out[[v]]$mean <- q_tmp[[v]]$mean
    }
    pack_mu(q_out)
  }

  mu0 <- pack_mu(fit$q)
  m0 <- jacobi_map(mu0)
  J <- matrix(0, P, P)
  for (j in seq_len(P)) {
    h <- eps * max(1, abs(mu0[j]))
    mp <- mu0; mp[j] <- mp[j] + h
    J[, j] <- (jacobi_map(mp) - m0) / h
  }
  V_lr <- tryCatch(solve(diag(P) - J, diag(v_mf, P)), error = \(e) diag(v_mf, P))
  V_lr <- 0.5 * (V_lr + t(V_lr))
  dimnames(V_lr) <- list(nm, nm)
  V_lr
}

# ---- 標準 S3 方法：print / coef / vcov / confint / summary --------------------------

cavi_flat_summary <- function(object, method = c("mf", "lr")) {
  method <- match.arg(method)
  nm <- unlist(lapply(object$active_vars, \(v) element_names(v, object$values[[v]])), use.names = FALSE)
  est <- unlist(lapply(object$active_vars, \(v) object$means[[v]]), use.names = FALSE)
  sd_mf <- unlist(lapply(object$active_vars, \(v) object$sds[[v]]), use.names = FALSE)
  sd_out <- sd_mf
  if (method == "lr") {
    V_lr <- object$vcov_lr %||% cavi_lr_vcov(object)
    if (nrow(V_lr) > 0L) {
      hit <- match(rownames(V_lr), nm)
      ok <- !is.na(hit)
      sd_out[hit[ok]] <- sqrt(pmax(diag(V_lr)[ok], 0))
    }
  }
  data.frame(parameter = nm, mean = est, sd = sd_out, stringsAsFactors = FALSE)
}

#' @rdname cond_cavi
#' @export
print.jaba_cond_cavi <- function(x, digits = 4L, ...) {
  cat(sprintf("jaba %s fit (%s): ELBO = %.4f, %d iterations, converged = %s\n",
    toupper(x$method),
    if (isTRUE(x$collapsed)) sprintf("collapsed `%s`", paste(x$setup$latent, collapse = ", ")) else "mean-field",
    x$value, x$iterations, if (isTRUE(x$converged)) "TRUE" else "FALSE"))
  tab <- summary(x)
  print(utils::head(tab, 20L), digits = digits, row.names = FALSE)
  if (nrow(tab) > 20L) cat(sprintf("... (%d more elements; use summary())\n", nrow(tab) - 20L))
  invisible(x)
}

#' @rdname cond_cavi
#' @export
coef.jaba_cond_cavi <- function(object, ...) {
  tab <- cavi_flat_summary(object, method = "mf")
  stats::setNames(tab$mean, tab$parameter)
}

#' @rdname cond_cavi
#' @export
vcov.jaba_cond_cavi <- function(object, method = c("mf", "lr"), ...) {
  method <- match.arg(method)
  if (method == "lr") return(object$vcov_lr %||% cavi_lr_vcov(object))
  tab <- cavi_flat_summary(object, method = "mf")
  V <- diag(tab$sd^2, nrow(tab))
  dimnames(V) <- list(tab$parameter, tab$parameter)
  V
}

#' @rdname cond_cavi
#' @export
confint.jaba_cond_cavi <- function(object, parm, level = 0.95, method = c("mf", "lr"), ...) {
  method <- match.arg(method)
  tab <- cavi_flat_summary(object, method = method)
  z <- stats::qnorm(0.5 + level / 2)
  ci <- cbind(tab$mean - z * tab$sd, tab$mean + z * tab$sd)
  rownames(ci) <- tab$parameter
  colnames(ci) <- sprintf("%.1f %%", 100 * c((1 - level) / 2, 1 - (1 - level) / 2))
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' @rdname cond_cavi
#' @export
summary.jaba_cond_cavi <- function(object, level = 0.95, method = c("mf", "lr"), ...) {
  method <- match.arg(method)
  tab <- cavi_flat_summary(object, method = method)
  z <- stats::qnorm(0.5 + level / 2)
  tab$lower <- tab$mean - z * tab$sd
  tab$upper <- tab$mean + z * tab$sd
  tab
}
