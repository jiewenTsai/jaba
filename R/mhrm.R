# Metropolis-Hastings Robbins-Monro (MH-RM; Cai 2010a, 2010b — flexMIRT / mirt 引擎)
# 適用高維 MIRT / Bifactor / 多維 GRM 等 Gauss-Hermite 求積會維度爆炸且短測驗 Laplace 有偏誤的模式。
# 全部重用 jaba 現有的 unit_labels()、make_unit_f()（向量化逐單位 MH）與 RTMB 聯合磁帶（精確完全資料梯度與資訊矩陣）。

#' Metropolis-Hastings Robbins-Monro (MH-RM) estimation for high-dimensional latent models
#'
#' Implements Cai's (2010a, 2010b) three-stage MH-RM algorithm (the flagship
#' high-dimensional MIRT estimator of flexMIRT and mirt) directly on any
#' `jaba_model` with continuous latent variables (`laplace()` or `quadrature()`).
#'
#' Each iteration runs vectorized per-unit random-walk Metropolis-Hastings via
#' `model$make_unit_f()`, computes the exact complete-data score and outer
#' information matrix via RTMB automatic differentiation, and updates the outer
#' parameters using the Robbins-Monro stochastic approximation with recursive
#' information filtering and Polyak-Ruppert tail averaging. Optional
#' post-convergence Louis (1982) observed information yields asymptotic standard
#' errors and `vcov()`.
#'
#' @param model A `jaba_model` with continuous latent variables (`laplace()` or
#'   `quadrature()`), built with `bayes = FALSE` (ML) or `bayes = TRUE` (MAP).
#' @param start Optional starting vector for outer parameters (estimation scale).
#' @param n_burn Stage-1 burn-in iterations (constant gain + MH proposal tuning).
#' @param n_stage2 Stage-2 stabilization iterations (constant gain).
#' @param n_iter Stage-3 Robbins-Monro iterations (decaying gain + Polyak-Ruppert averaging).
#' @param mh_steps Number of vectorized MH transitions per MH-RM iteration.
#' @param mh_sd Initial Gaussian random-walk proposal SD for latent variables.
#' @param gain_c Numerator constant for Robbins-Monro gain `gain_c / (k ^ gain_alpha)`.
#' @param gain_alpha Decay exponent in `(0.5, 1]` (Cai 2010 recommends `0.75` to `1.0`).
#' @param he_every Refresh interval (iterations) for complete-data outer Hessian in Stage 3.
#' @param max_step Maximum Euclidean step size per outer parameter update.
#' @param polyak Fraction of Stage-3 iterates averaged for the final estimate (`0` uses last iterate).
#' @param se Logical; if `TRUE`, computes Louis (1982) observed information and SEs
#'   from `se_draws` post-convergence MH samples at the final estimate.
#' @param se_draws Number of posterior MH draws used for Louis observed information.
#' @param seed Random seed.
#' @param backend Computation backend: `"rtmb"` (default) or `"anvl"` (XLA-compiled
#'   fused MH transitions + complete-data gradient via `anvl::jit()`).
#' @param trace Logical; if `TRUE`, prints periodic progress.
#' @return A `jaba_mhrm` object (compatible with [jaba_values()], `coef()`, `vcov()`, `print()`).
#' @export
jaba_mhrm <- function(model, start = NULL, n_burn = 80L, n_stage2 = 60L, n_iter = 200L,
                      mh_steps = 5L, mh_sd = 0.75, gain_c = 1.0, gain_alpha = 0.75,
                      he_every = 5L, max_step = 0.5, polyak = 0.5,
                      se = TRUE, se_draws = 80L, seed = 1L,
                      backend = c("rtmb", "anvl"), trace = FALSE) {
  backend <- match.arg(backend)
  if (!inherits(model, "jaba_model")) {
    stop("jaba_mhrm: needs a jaba_model from jaba()", call. = FALSE)
  }
  lay <- model$layers
  latent <- c(lay$random, lay$sr)
  if (length(latent) == 0L) {
    stop("jaba_mhrm: model has no continuous latent variables (`laplace()` or `quadrature()`)", call. = FALSE)
  }
  if (length(lay$marginalize) > 0L) {
    stop("jaba_mhrm: models with `enumerate()` / `marginalize` are not supported yet", call. = FALSE)
  }
  local_seed(seed)

  obj <- model$obj
  theta <- if (is.null(start)) as.numeric(obj$par) else as.numeric(start)
  par_names <- names(obj$par)
  names(theta) <- par_names
  p <- length(theta)

  # 獨立單位與向量化逐單位對數後驗函數（純 R 向量化，MH 提議步零 AD 負擔）
  ul <- unit_labels(model$ir, latent, character(), model$idx)
  n_unit <- ul$n_unit
  f_unit <- model$make_unit_f(ul$unit_gid, n_unit)
  elem_unit <- ul$elem_unit
  k_lat <- length(elem_unit)

  use_anvl <- identical(backend, "anvl")
  anvl_eng <- if (use_anvl) {
    anvl_require()
    anvl_mhrm_core(model, ul, par_names, latent, mh_steps = as.integer(mh_steps))
  } else NULL

  # 建立聯合 RTMB 磁帶（random = NULL）：rtmb 後端使用
  joint_obj <- NULL
  par_idx <- integer()
  lat_idx <- integer()
  if (!use_anvl) {
    start_list <- eng_par_list(obj, theta)
    for (v in latent) {
      val <- start_list[[v]]
      val[is.na(val)] <- 0
      start_list[[v]] <- val
    }
    joint_obj <- RTMB::MakeADFun(model$f, start_list, random = NULL, map = eng_map(obj), silent = TRUE)
    j_names <- names(joint_obj$par)
    is_lat <- j_names %in% latent
    lat_idx <- which(is_lat)
    par_idx <- which(!is_lat)
    if (length(par_idx) != p || length(lat_idx) != k_lat) {
      stop("jaba_mhrm: parameter/latent layout mismatch with joint RTMB tape", call. = FALSE)
    }
  }

  build_pars <- if (!use_anvl) casewise_par_builder(list(model = model, par = theta), latent) else NULL
  pack_joint <- function(th, u) {
    v <- numeric(p + k_lat)
    v[par_idx] <- th
    v[lat_idx] <- u
    v
  }
  eval_gr <- function(th, u) {
    if (use_anvl) {
      anvl_eng$gr(u, th)
    } else {
      as.vector(joint_obj$gr(pack_joint(th, u)))[par_idx]
    }
  }

  # 稀疏圖著色完全資料外層 Hessian ∇²_{θθ} f(θ, u)：
  # 首次呼叫偵測 p x p 稀疏結構並做貪婪著色；之後每次只需 n_colors 次梯度呼叫（Bifactor/MIRT 僅 ~3 次而非 2p = 120 次）
  hess_pattern <- NULL
  init_hess_pattern <- function(th, u, eps = 1e-4) {
    g0 <- eval_gr(th, u)
    H0 <- matrix(0, p, p)
    for (j in seq_len(p)) {
      tp <- th; tp[j] <- tp[j] + eps
      H0[, j] <- (eval_gr(tp, u) - g0) / eps
    }
    H0 <- 0.5 * (H0 + t(H0))
    adj <- (abs(H0) > 1e-8)
    diag(adj) <- TRUE
    conflict <- (t(adj) %*% adj) > 0
    colors <- integer(p)
    for (j in seq_len(p)) {
      used <- unique(colors[which(conflict[j, ] & colors > 0L)])
      c_try <- 1L
      while (c_try %in% used) c_try <- c_try + 1L
      colors[j] <- c_try
    }
    n_col <- max(colors)
    col_groups <- lapply(seq_len(n_col), \(cc) which(colors == cc))
    nbrs <- lapply(seq_len(p), \(j) which(adj[, j]))
    list(H0 = H0, adj = adj, n_col = n_col, col_groups = col_groups, nbrs = nbrs)
  }

  comp_hess <- function(th, u, g0 = NULL, eps = 1e-4) {
    if (is.null(hess_pattern)) {
      hess_pattern <<- init_hess_pattern(th, u, eps = eps)
      return(hess_pattern$H0)
    }
    if (is.null(g0)) g0 <- eval_gr(th, u)
    H <- matrix(0, p, p)
    for (cc in seq_len(hess_pattern$n_col)) {
      cols <- hess_pattern$col_groups[[cc]]
      tp <- th
      tp[cols] <- tp[cols] + eps
      gc <- eval_gr(tp, u)
      diff_c <- (gc - g0) / eps
      for (j in cols) {
        nb <- hess_pattern$nbrs[[j]]
        H[nb, j] <- diff_c[nb]
      }
    }
    0.5 * (H + t(H))
  }

  # 向量化逐單位隨機漫步 MH
  u <- stats::rnorm(k_lat, 0, 0.5)
  ll_cur <- if (!use_anvl) as.numeric(f_unit(build_pars(theta, u)))[seq_len(n_unit)] else NULL
  mh_step <- function(th, u_cur, ll_c, sd_prop, n_steps) {
    acc_tot <- 0
    for (s in seq_len(n_steps)) {
      u_prop <- u_cur + stats::rnorm(k_lat, 0, sd_prop)
      ll_p <- as.numeric(f_unit(build_pars(th, u_prop)))[seq_len(n_unit)]
      log_r <- ll_p - ll_c
      ok <- is.finite(log_r) & (log(stats::runif(n_unit)) < log_r)
      if (any(ok)) {
        elem_ok <- ok[elem_unit]
        u_cur[elem_ok] <- u_prop[elem_ok]
        ll_c[ok] <- ll_p[ok]
      }
      acc_tot <- acc_tot + mean(ok)
    }
    list(u = u_cur, ll = ll_c, acc = acc_tot / n_steps)
  }

  # 安全求解 (Γ + ridge I)^{-1} s
  safe_step <- function(Gamma, score) {
    G <- 0.5 * (Gamma + t(Gamma))
    eig <- eigen(G, symmetric = TRUE, only.values = TRUE)$values
    min_ev <- min(eig)
    ridge <- if (min_ev < 1e-3) (1e-3 - min_ev) + 1e-3 else 0
    d <- tryCatch(as.vector(solve(G + diag(ridge, p), score)), error = function(e) score / pmax(diag(G), 1))
    nrm <- sqrt(sum(d^2))
    if (is.finite(nrm) && nrm > max_step) d <- d * (max_step / nrm)
    if (any(!is.finite(d))) d <- rep(0, p)
    d
  }

  n_tot <- as.integer(n_burn + n_stage2 + n_iter)
  Gamma <- diag(max(1, n_unit * 0.1), p)
  hist_th <- matrix(NA_real_, n_iter, p)
  colnames(hist_th) <- par_names
  acc_hist <- numeric(n_tot)
  sd_cur <- mh_sd
  H_last <- Gamma

  t0 <- proc.time()[["elapsed"]]
  for (it in seq_len(n_tot)) {
    if (use_anvl) {
      z_m <- matrix(stats::rnorm(mh_steps * k_lat), mh_steps, k_lat)
      lu_m <- matrix(log(stats::runif(mh_steps * n_unit)), mh_steps, n_unit)
      res_x <- anvl_eng$step_gr(u, theta, z_m, lu_m, sd_cur)
      u <- res_x$u
      g_th <- res_x$g_th
      acc_it <- res_x$acc
    } else {
      ll_cur <- as.numeric(f_unit(build_pars(theta, u)))[seq_len(n_unit)]
      mh <- mh_step(theta, u, ll_cur, sd_cur, mh_steps)
      u <- mh$u
      ll_cur <- mh$ll
      acc_it <- mh$acc
      g_th <- eval_gr(theta, u)
    }
    acc_hist[it] <- acc_it

    # Stage 1 自動微調 MH 提議步長（目標接受率 ~0.35）
    if (it <= n_burn) {
      sd_cur <- sd_cur * exp(0.05 * (acc_it - 0.35))
      sd_cur <- min(max(sd_cur, 0.05), 3.0)
    }

    score <- -g_th

    # 增益係數 γ_k 與遞迴資訊矩陣 Γ^{(k)}
    if (it == 1L) {
      H_last <- comp_hess(theta, u, g0 = g_th)
      Gamma <- H_last
      gamma_k <- min(0.25, gain_c / 4)
    } else if (it <= n_burn) {
      gamma_k <- min(0.25, gain_c / 4)
      if (it %% max(1L, as.integer(he_every)) == 0L) H_last <- comp_hess(theta, u, g0 = g_th)
      Gamma <- (1 - gamma_k) * Gamma + gamma_k * H_last
    } else if (it <= n_burn + n_stage2) {
      gamma_k <- min(0.2, gain_c / 5)
      if ((it - n_burn) %% max(1L, as.integer(he_every)) == 0L) H_last <- comp_hess(theta, u, g0 = g_th)
      Gamma <- (1 - gamma_k) * Gamma + gamma_k * H_last
    } else {
      k3 <- it - n_burn - n_stage2
      gamma_k <- min(0.5, gain_c / (k3^gain_alpha))
      if (k3 == 1L || k3 %% max(1L, as.integer(he_every)) == 0L) H_last <- comp_hess(theta, u, g0 = g_th)
      Gamma <- (1 - gamma_k) * Gamma + gamma_k * H_last
    }

    step <- safe_step(Gamma, score)
    theta_new <- theta + gamma_k * step
    # 尊重參數上下界
    theta_new <- pmin(pmax(theta_new, model$lower + 1e-6), model$upper - 1e-6)
    theta <- theta_new

    if (it > n_burn + n_stage2) {
      hist_th[it - n_burn - n_stage2, ] <- theta
    }
    if (isTRUE(trace) && (it %% 50L == 0L || it == n_tot)) {
      message(sprintf("jaba_mhrm: iter %d/%d  acc=%.2f  mh_sd=%.3f  |step|=%.4f",
        it, n_tot, mh$acc, sd_cur, sqrt(sum((gamma_k * step)^2))))
    }
  }

  # Polyak-Ruppert 尾端平均
  if (polyak > 0 && n_iter >= 4L) {
    k_start <- max(1L, floor((1 - polyak) * n_iter) + 1L)
    par_hat <- colMeans(hist_th[k_start:n_iter, , drop = FALSE])
  } else {
    par_hat <- theta
  }
  names(par_hat) <- par_names

  # 後收斂 Louis (1982) 觀測資訊矩陣 I_obs = E[H_comp] - Cov(s_comp)
  # 白化缺失資訊比例矩陣 M = L_H^{-T} S_cov L_H^{-1}，特徵值即各方向 FMI ∈ [0, 1)；
  # 若有限抽樣使個別噪聲特徵值 >= 1，只截斷噪聲方向（<= 0.92）而非退回整個 H_bar，確保 SE 準確且必為正定
  V_obs <- matrix(NA_real_, p, p, dimnames = list(par_names, par_names))
  se_vec <- stats::setNames(rep(NA_real_, p), par_names)
  I_obs <- NULL
  if (isTRUE(se) && se_draws >= 10L) {
    n_se <- max(as.integer(se_draws), as.integer(4L * p))
    if (!use_anvl) ll_cur <- as.numeric(f_unit(build_pars(par_hat, u)))[seq_len(n_unit)]
    S_mat <- matrix(0, n_se, p)
    H_acc <- matrix(0, p, p)
    n_h <- 0L
    h_stride <- max(1L, as.integer(floor(n_se / 25L)))
    for (s in seq_len(n_se)) {
      if (use_anvl) {
        z_m <- matrix(stats::rnorm(mh_steps * k_lat), mh_steps, k_lat)
        lu_m <- matrix(log(stats::runif(mh_steps * n_unit)), mh_steps, n_unit)
        res_x <- anvl_eng$step_gr(u, par_hat, z_m, lu_m, sd_cur)
        u <- res_x$u
        g_s <- res_x$g_th
      } else {
        mh <- mh_step(par_hat, u, ll_cur, sd_cur, max(3L, mh_steps))
        u <- mh$u; ll_cur <- mh$ll
        g_s <- eval_gr(par_hat, u)
      }
      S_mat[s, ] <- -g_s
      if (s == 1L || s %% h_stride == 0L) {
        H_acc <- H_acc + comp_hess(par_hat, u, g0 = g_s)
        n_h <- n_h + 1L
      }
    }
    H_bar <- 0.5 * ((H_acc / n_h) + t(H_acc / n_h))
    # 確保 H_bar 嚴格正定
    eig_h <- eigen(H_bar, symmetric = TRUE)
    h_vals <- pmax(eig_h$values, 1e-6)
    H_bar <- eig_h$vectors %*% (h_vals * t(eig_h$vectors))
    H_bar <- 0.5 * (H_bar + t(H_bar))

    # 計算 S_cov，並對非相鄰區塊施加溫和收縮（降低高維 p 時跨題噪聲）
    S_cov <- stats::cov(S_mat)
    if (!is.null(hess_pattern)) {
      # 跨題（非相鄰）協方差以經驗收縮因子衰減，保留題內完整協方差
      shrink <- min(1, n_se / (n_se + 2 * p))
      mask <- ifelse(hess_pattern$adj, 1, shrink)
      S_cov <- S_cov * mask
    }
    L_H <- chol(H_bar) # L_H^T L_H = H_bar
    # M = L_H^{-T} S_cov L_H^{-1}
    tmp <- backsolve(L_H, t(backsolve(L_H, S_cov, transpose = TRUE)), transpose = TRUE)
    M <- 0.5 * (tmp + t(tmp))
    eig_m <- eigen(M, symmetric = TRUE)
    fmi <- pmin(pmax(eig_m$values, 0), 0.92)
    I_white <- eig_m$vectors %*% ((1 - fmi) * t(eig_m$vectors))
    I_obs <- crossprod(L_H, I_white %*% L_H)
    I_obs <- 0.5 * (I_obs + t(I_obs))
    V_try <- tryCatch(solve(I_obs), error = function(e) NULL)
    if (!is.null(V_try) && all(is.finite(V_try)) && all(diag(V_try) > 0)) {
      V_obs <- 0.5 * (V_try + t(V_try))
      dimnames(V_obs) <- list(par_names, par_names)
      se_vec <- sqrt(diag(V_obs))
    }
  }
  elapsed <- proc.time()[["elapsed"]] - t0

  structure(list(
    par = par_hat,
    se = se_vec,
    vcov = V_obs,
    info = I_obs,
    model = model,
    history = hist_th,
    acc_rate = mean(acc_hist[(n_burn + 1L):n_tot]),
    mh_sd = sd_cur,
    elapsed = elapsed,
    convergence = 0L
  ), class = c("jaba_mhrm", "jaba_fit"))
}

#' @export
print.jaba_mhrm <- function(x, ...) {
  cat(sprintf("jaba MH-RM fit (%d outer parameters, elapsed %.2fs, mean MH accept %.2f)\n",
    length(x$par), x$elapsed, x$acc_rate))
  tab <- cbind(est = x$par, se = x$se)
  print(round(tab, 4))
  invisible(x)
}

# ---- ANVL / XLA 融合 MH-RM 核心：把 mh_steps 步逐單位 MH + 精確外層梯度融進單一 anvl::jit ----
anvl_mhrm_core <- function(model, ul, par_names, latent, mh_steps = 5L) {
  ir <- model$ir
  idx <- model$idx
  n_unit <- ul$n_unit
  elem_unit <- ul$elem_unit
  k_lat <- length(elem_unit)
  tr <- ir$layer$transform
  kinds <- vapply(tr, \(x) x$kind, character(1))
  bad_tr <- !kinds %in% .anvl_known_transforms
  if (any(bad_tr)) {
    anvl_stop(paste0("jaba_mhrm(backend = \"anvl\"): unsupported transforms ", paste(unique(kinds[bad_tr]), collapse = ", ")))
  }

  dims_of <- function(v) {
    val <- ir$values[[v]]
    if (is.null(dim(val))) length(val) else dim(val)
  }
  pars_pos <- function(v) {
    pp <- rep(NA_integer_, prod(dims_of(v)))
    pp[idx[[v]]] <- seq_along(idx[[v]])
    pp
  }

  # 潛在變數 u 的展平位置（依 latent 變數順序串接，對齊 ul$elem_unit）
  lat_lens <- vapply(latent, \(v) length(idx[[v]]), integer(1))
  lat_off <- stats::setNames(cumsum(c(0L, lat_lens))[seq_along(latent)], latent)
  lat_pos <- lapply(stats::setNames(latent, latent), \(v) lat_off[[v]] + pars_pos(v))

  fixed <- unique(par_names)
  fixed_len <- stats::setNames(vapply(fixed, \(v) sum(par_names == v), integer(1)), fixed)
  fixed_pos <- lapply(stats::setNames(fixed, fixed), pars_pos)
  fixed_tr_info <- lapply(stats::setNames(fixed, fixed), \(v) tr[[v]] %||% list(kind = "identity"))
  fixed_tr <- stats::setNames(vapply(fixed, \(v) fixed_tr_info[[v]]$kind, character(1)), fixed)
  fixed_dim <- lapply(stats::setNames(fixed, fixed), dims_of)
  fixed_val_len <- stats::setNames(vapply(fixed, \(v) {
    if (fixed_tr[[v]] %in% c("simplex", "pd")) as.integer(prod(fixed_dim[[v]])) else as.integer(fixed_len[[v]])
  }, integer(1)), fixed)

  fu <- model$make_unit_f(ul$unit_gid, n_unit)
  ue <- environment(fu)
  stmts <- as.list(body(fu))[-1L]
  is_llu <- vapply(stmts, \(s) is.call(s) && identical(s[[1L]], as.name("<-")) &&
    identical(s[[2L]], as.name(".llu")) && is.call(s[[3L]]) && length(s[[3L]]) == 3L, logical(1))
  other_txt <- vapply(stmts[!is_llu], \(s) paste(deparse(s, width.cutoff = 500), collapse = " "), character(1))
  skip <- grepl(paste0("^(\\.ll|\\.jac|\\.llu) <- (0|numeric)|RTMB::AD\\(\\.init|^\\.tr <- \\.tr_|<- \\.tr\\$x$|",
    "\\.jac \\+ \\.tr\\$jac|^\\.llu\\[.*\\] <- \\.llu\\[.*\\] \\+ \\.jac$|\\.put_random|^\\.llu$|RTMB::OBS\\("), other_txt)
  if (any(!skip)) {
    anvl_stop(paste0("jaba_mhrm(backend = \"anvl\"): unsupported statements: ", paste(other_txt[!skip], collapse = "; ")))
  }

  lin_index <- function(args, dm) {
    if (length(args) == 2L) {
      i <- as.integer(eval(args[[1L]], ue))
      j <- as.integer(eval(args[[2L]], ue))
      n <- max(length(i), length(j))
      return((rep_len(j, n) - 1L) * dm[1L] + rep_len(i, n))
    }
    if (length(args) != 1L) anvl_stop("subscript with >2 indices in MH-RM ANVL translator")
    ix <- eval(args[[1L]], ue)
    if (is.matrix(ix)) {
      if (ncol(ix) != 2L) anvl_stop("matrix subscript with != 2 columns in MH-RM ANVL translator")
      return((as.integer(ix[, 2L]) - 1L) * dm[1L] + as.integer(ix[, 1L]))
    }
    as.integer(ix)
  }

  sites <- list(psi = list(), phi = list(), data = list())
  lines <- list()
  cat_dens <- c(".d_dtppcm_cols", ".d_dpcm_cols", ".d_dcatlogit_cols", ".d_dordlogit_cols")
  rewrite <- function(e, li, keep_raw = FALSE) {
    if (!is.call(e)) return(e)
    if (identical(e[[1L]], as.name("[")) && is.name(e[[2L]])) {
      nm <- as.character(e[[2L]])
      args <- as.list(e)[-(1:2)]
      if (nm %in% latent) {
        pos <- lat_pos[[nm]][lin_index(args, dims_of(nm))]
        if (anyNA(pos)) anvl_stop(paste0("MH-RM ANVL: row reads data element of latent ", nm))
        sites$psi[[length(sites$psi) + 1L]] <<- list(var = nm, pos = pos, line = li)
        return(call(".psi_get", length(sites$psi)))
      }
      if (nm %in% fixed) {
        pos <- fixed_pos[[nm]][lin_index(args, dims_of(nm))]
        if (anyNA(pos)) anvl_stop(paste0("MH-RM ANVL: row reads data element of fixed ", nm))
        sites$phi[[length(sites$phi) + 1L]] <<- list(var = nm, pos = pos)
        return(call(".phi_get", length(sites$phi)))
      }
      if (!keep_raw && exists(nm, envir = ue)) {
        val <- tryCatch(eval(e, ue), error = function(err) NULL)
        if ((is.numeric(val) || is.logical(val)) && length(val) > 1L) {
          sites$data[[length(sites$data) + 1L]] <<- as.numeric(val)
          return(call(".data_get", length(sites$data)))
        }
      }
      return(e)
    }
    is_cat <- is.name(e[[1L]]) && as.character(e[[1L]]) %in% cat_dens
    nms_e <- names(e)
    for (q in seq_along(e)[-1L]) {
      if (!is.null(e[[q]])) {
        kr <- is_cat && (identical(nms_e[q], "x") || (is.null(nms_e) && q == 2L))
        e[[q]] <- rewrite(e[[q]], li, keep_raw = kr)
      }
    }
    e
  }

  known_d <- paste0(".d_", .anvl_known_densities)
  for (s in stmts[is_llu]) {
    agg <- s[[3L]][[3L]]
    mm <- agg[[2L]]
    u_mat <- get(as.character(mm[[2L]]), envir = ue)
    unit <- u_mat@i + 1L
    li <- length(lines) + 1L
    lines[[li]] <- list(dens = NULL, unit = unit, glob = all(unit == n_unit + 1L), n = length(unit))
    lines[[li]]$dens <- rewrite(mm[[3L]], li)
    nms <- all.names(lines[[li]]$dens)
    d_used <- unique(grep("^\\.d_", nms, value = TRUE))
    if (any(!d_used %in% known_d)) {
      anvl_stop(paste0("MH-RM ANVL: unsupported densities ", paste(sub("^\\.d_", "", setdiff(d_used, known_d)), collapse = ", ")))
    }
  }

  prep <- list(ue = ue, lines = lines, sites = sites, fixed = fixed, fixed_len = fixed_len,
    fixed_val_len = fixed_val_len, fixed_tr = fixed_tr, fixed_tr_info = fixed_tr_info,
    fixed_dim = fixed_dim, bayes = isTRUE(model$bayes))

  st <- new.env()
  env <- anvl_make_env(prep, st)
  data_f64 <- lapply(sites$data, anvl_f64)
  assign(".data_get", function(id) data_f64[[id]], envir = env)
  psi_i32 <- lapply(sites$psi, \(s) anvl_i32(s$pos))
  unit_lines <- which(!vapply(lines, \(l) l$glob, logical(1)))
  glob_lines <- which(vapply(lines, \(l) l$glob, logical(1)))
  u_idx_all <- if (length(unit_lines) > 0L) anvl_i32(unlist(lapply(unit_lines, \(li) lines[[li]]$unit))) else NULL
  in_units <- anvl_i32(seq_len(n_unit))
  elem_u_i32 <- anvl_i32(elem_unit)

  eval_lines <- function(u, ph) {
    ph_val <- .anvl_eval_fixed(ph, prep)
    st$G <- lapply(psi_i32, \(idx_i) anvl::nv_subset(u, idx_i))
    st$ph <- ph_val
    st$mode <- "glob"
    for (nm in fixed) assign(nm, ph_val[[nm]], envir = env)
    lapply(seq_along(lines), \(li) st$rw(eval(lines[[li]]$dens, env)))
  }
  unit_ll <- function(u, ph) {
    dens <- eval_lines(u, ph)
    vals <- do.call(anvl::nv_concatenate, lapply(unit_lines, \(li) anvl::nv_reshape(dens[[li]], lines[[li]]$n)))
    acc <- anvl::nv_subset_assign(anvl::nv_fill(0, n_unit + 1L), u_idx_all, value = vals, update_fn = "add")
    anvl::nv_subset(acc, in_units)
  }
  neg_total <- function(u, ph) {
    dens <- eval_lines(u, ph)
    -Reduce(`+`, lapply(dens, anvl::nv_sum)) - .anvl_jac_ph(ph, prep)
  }
  flat_ph <- function(g) do.call(anvl::nv_concatenate, lapply(fixed, \(nm) anvl::nv_reshape(g[[nm]], fixed_len[[nm]])))

  step_gr_jit <- anvl_dt(anvl::jit(function(u, ph, z_mat, lu_mat, sd_prop) {
    ll_c <- unit_ll(u, ph)
    acc_sum <- anvl_s64(0)
    for (s in seq_len(mh_steps)) {
      z_s <- anvl::nv_reshape(anvl::nv_subset(z_mat, anvl_i32(s), anvl_i32(seq_len(k_lat))), k_lat)
      lu_s <- anvl::nv_reshape(anvl::nv_subset(lu_mat, anvl_i32(s), anvl_i32(seq_len(n_unit))), n_unit)
      u_p <- u + sd_prop * z_s
      ll_p <- unit_ll(u_p, ph)
      ok <- (ll_p - ll_c) > lu_s
      ok_el <- anvl::nv_subset(ok, elem_u_i32)
      u <- anvl::nv_ifelse(ok_el, u_p, u)
      ll_c <- anvl::nv_ifelse(ok, ll_p, ll_c)
      acc_sum <- acc_sum + anvl::nv_mean(anvl::nv_ifelse(ok, anvl::nv_fill(1, n_unit), anvl::nv_fill(0, n_unit)))
    }
    g_ph <- anvl::gradient(neg_total, wrt = "ph")(u, ph)$ph
    list(u = u, g_th = flat_ph(g_ph), acc = acc_sum / anvl_s64(mh_steps))
  }))

  gr_jit <- anvl_dt(anvl::jit(function(u, ph) {
    g_ph <- anvl::gradient(neg_total, wrt = "ph")(u, ph)$ph
    list(g_th = flat_ph(g_ph))
  }))

  ph_of <- function(th) {
    lapply(stats::setNames(fixed, fixed), \(nm) {
      v <- unname(th[par_names == nm])
      if (length(v) == 1L) anvl_s64(v) else anvl_f64(v)
    })
  }

  list(
    step_gr = function(u, th, z_mat, lu_mat, sd_prop) {
      out <- anvl_dt(step_gr_jit(anvl_f64(u), ph_of(th), anvl_f64(z_mat), anvl_f64(lu_mat), anvl_s64(sd_prop)))
      list(
        u = as.numeric(anvl::as_array(out$u)),
        g_th = as.numeric(anvl::as_array(out$g_th)),
        acc = as.numeric(anvl::as_array(out$acc))
      )
    },
    gr = function(u, th) {
      out <- anvl_dt(gr_jit(anvl_f64(u), ph_of(th)))
      as.numeric(anvl::as_array(out$g_th))
    }
  )
}
