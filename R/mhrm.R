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
#' @param trace Logical; if `TRUE`, prints periodic progress.
#' @return A `jaba_mhrm` object (compatible with [jaba_values()], `coef()`, `vcov()`, `print()`).
#' @export
jaba_mhrm <- function(model, start = NULL, n_burn = 80L, n_stage2 = 60L, n_iter = 200L,
                      mh_steps = 5L, mh_sd = 0.75, gain_c = 1.0, gain_alpha = 0.75,
                      he_every = 5L, max_step = 0.5, polyak = 0.5,
                      se = TRUE, se_draws = 80L, seed = 1L, trace = FALSE) {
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

  # 建立聯合 RTMB 磁帶（random = NULL）：同時含外層參數 theta 與潛在變數 u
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

  build_pars <- casewise_par_builder(list(model = model, par = theta), latent)
  pack_joint <- function(th, u) {
    v <- numeric(p + k_lat)
    v[par_idx] <- th
    v[lat_idx] <- u
    v
  }

  # 精確外層完全資料 Hessian ∇²_{θθ} f(θ, u)（對快速 C++ gr 做 p 次中心差分，免組 (p+M)×(p+M) 大矩陣）
  comp_hess <- function(th, u, eps = 1e-4) {
    H <- matrix(0, p, p)
    all_p <- pack_joint(th, u)
    for (j in seq_len(p)) {
      ap <- all_p; ap[par_idx[j]] <- ap[par_idx[j]] + eps
      am <- all_p; am[par_idx[j]] <- am[par_idx[j]] - eps
      gp <- as.vector(joint_obj$gr(ap))[par_idx]
      gm <- as.vector(joint_obj$gr(am))[par_idx]
      H[, j] <- (gp - gm) / (2 * eps)
    }
    0.5 * (H + t(H))
  }

  # 向量化逐單位隨機漫步 MH
  u <- stats::rnorm(k_lat, 0, 0.5)
  ll_cur <- as.numeric(f_unit(build_pars(theta, u)))[seq_len(n_unit)]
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
    # 重新計算當前 theta 下的 ll_cur（theta 上一步剛更新）
    ll_cur <- as.numeric(f_unit(build_pars(theta, u)))[seq_len(n_unit)]
    mh <- mh_step(theta, u, ll_cur, sd_cur, mh_steps)
    u <- mh$u
    ll_cur <- mh$ll
    acc_hist[it] <- mh$acc

    # Stage 1 自動微調 MH 提議步長（目標接受率 ~0.35）
    if (it <= n_burn) {
      sd_cur <- sd_cur * exp(0.05 * (mh$acc - 0.35))
      sd_cur <- min(max(sd_cur, 0.05), 3.0)
    }

    # 精確完全資料分數 s = -∇_θ f(θ, u)
    all_p <- pack_joint(theta, u)
    g_th <- as.vector(joint_obj$gr(all_p))[par_idx]
    score <- -g_th

    # 增益係數 γ_k 與遞迴資訊矩陣 Γ^{(k)}
    if (it == 1L) {
      H_last <- comp_hess(theta, u)
      Gamma <- H_last
      gamma_k <- min(0.25, gain_c / 4)
    } else if (it <= n_burn) {
      gamma_k <- min(0.25, gain_c / 4)
      if (it %% max(1L, as.integer(he_every)) == 0L) H_last <- comp_hess(theta, u)
      Gamma <- (1 - gamma_k) * Gamma + gamma_k * H_last
    } else if (it <= n_burn + n_stage2) {
      gamma_k <- min(0.2, gain_c / 5)
      if ((it - n_burn) %% max(1L, as.integer(he_every)) == 0L) H_last <- comp_hess(theta, u)
      Gamma <- (1 - gamma_k) * Gamma + gamma_k * H_last
    } else {
      k3 <- it - n_burn - n_stage2
      gamma_k <- min(0.5, gain_c / (k3^gain_alpha))
      if (k3 == 1L || k3 %% max(1L, as.integer(he_every)) == 0L) H_last <- comp_hess(theta, u)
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
  V_obs <- matrix(NA_real_, p, p, dimnames = list(par_names, par_names))
  se_vec <- stats::setNames(rep(NA_real_, p), par_names)
  I_obs <- NULL
  if (isTRUE(se) && se_draws >= 10L) {
    n_se <- max(as.integer(se_draws), as.integer(3L * p))
    ll_cur <- as.numeric(f_unit(build_pars(par_hat, u)))[seq_len(n_unit)]
    S_mat <- matrix(0, n_se, p)
    H_acc <- matrix(0, p, p)
    n_h <- 0L
    h_stride <- max(1L, as.integer(floor(n_se / 30L)))
    for (s in seq_len(n_se)) {
      mh <- mh_step(par_hat, u, ll_cur, sd_cur, max(3L, mh_steps))
      u <- mh$u; ll_cur <- mh$ll
      S_mat[s, ] <- -as.vector(joint_obj$gr(pack_joint(par_hat, u)))[par_idx]
      if (s == 1L || s %% h_stride == 0L) {
        H_acc <- H_acc + comp_hess(par_hat, u)
        n_h <- n_h + 1L
      }
    }
    H_bar <- H_acc / n_h
    S_cov <- stats::cov(S_mat)
    I_obs <- 0.5 * ((H_bar - S_cov) + t(H_bar - S_cov))
    eig_i <- eigen(I_obs, symmetric = TRUE, only.values = TRUE)$values
    V_try <- if (all(is.finite(eig_i)) && min(eig_i) > 1e-6) tryCatch(solve(I_obs), error = function(e) NULL) else NULL
    if (!is.null(V_try) && all(is.finite(V_try)) && all(diag(V_try) > 0)) {
      V_obs <- 0.5 * (V_try + t(V_try))
      dimnames(V_obs) <- list(par_names, par_names)
      se_vec <- sqrt(diag(V_obs))
    } else {
      # 若 Louis 資訊因抽樣數偏少出現負特徵值，退回完全資料資訊並提示
      V_fb <- tryCatch(solve(H_bar), error = function(e) NULL)
      if (!is.null(V_fb) && all(is.finite(V_fb))) {
        V_obs <- 0.5 * (V_fb + t(V_fb))
        dimnames(V_obs) <- list(par_names, par_names)
        se_vec <- sqrt(pmax(diag(V_obs), 0))
      }
      warning("jaba_mhrm: Louis observed information was not positive definite; increase `se_draws` for more stable SEs",
        call. = FALSE)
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
