# 貝氏外層的內層求積：每個外層值各自重新放點。
#
# jaba_ml() 的適應性求積每一輪把各單位的格點固定在目前估計值下的條件眾數與曲率（中心與尺度是磁帶裡的常數）。
# ML 收斂時中心就在估計值，所以沒有問題；但貝氏外層（ELGM 的節點、MH 的每一步、SIR 的提案）會走到離眾數
# 很遠的外層值，固定在眾數的格點在那裡可能嚴重失準（HPV 例子：θ₂ 從 24 走到 34，log 後驗錯 130）。
#
# 這裡錄一個磁帶，把中心與尺度（L 的非零元素）也當成輸入。每次在外層值 x 求值時：
#   1. 用 Laplace 磁帶在 x 找各單位的條件眾數與 Hessian（TMB 的內層 Newton）；
#   2. 由此算中心與 L，連同 x 一起餵進這個磁帶。
# 第 1 步不必每次從頭解：在眾數 x0 先用差分算一次條件眾數對外層參數的導數 J = dû/dx，
# 之後每個 x 用 û(x0) + J (x − x0) 當起點。inner = "newton1"（預設）從起點只走一步 Newton，
# 用那裡的 Hessian 定尺度；inner = "exact" 從起點跑完整的內層 Newton（和舊做法相同，只是起點較近）。
# 一步 Newton 給的中心不是精確的條件眾數，但適應性求積對中心的小偏差不敏感（見 tests 的比對）。
# 函數值是在 x 重新放點的適應性 Gauss–Hermite。不提供梯度：磁帶只給對 x 的偏導數（中心與尺度固定），
# 而中心跟著 x 移動，偏導數離全導數可以很遠；需要導數的地方（眾數、Hessian）用固定格點的 AD（見 outer_ff()）。
# 只用在展開的磁帶（不是 atomic）；做不到時回傳 NULL，呼叫者沿用固定在眾數的格點。
recentred_ff <- function(model, par, q, inner = c("newton1", "exact")) {
  inner <- match.arg(inner)
  if (identical(model$quad_tape, "atomic")) return(NULL)
  lap <- model$obj
  lay <- model$layers
  sr <- lay$sr
  if (length(sr) == 0) return(NULL)
  lap$fn(par)
  lp <- lap$env$last.par
  rnd <- lap$env$random
  hess <- lap$env$spHess(lp, random = TRUE)
  start <- lap$env$parList(par)
  k_sr <- sum(lengths(start[sr]))
  rnd_names <- names(lp)[rnd]
  pos <- unlist(lapply(sr, \(v) which(rnd_names == v)))
  # 每個單位的元素順序（資料多的在前，和 adaptive_obj() 相同）與 L 的非零位置：只看資料，和外層值無關
  info <- sr_unit_info(model)
  units <- info$units
  one_dim <- info$one_dim
  trip <- if (one_dim) {
    e <- unlist(units, use.names = FALSE)
    data.frame(i = e, j = e, d = TRUE)
  } else {
    m <- do.call(rbind, lapply(units, \(e) {
      nz <- which(lower.tri(diag(length(e)), diag = TRUE), arr.ind = TRUE)
      cbind(e[nz[, 1]], e[nz[, 2]], nz[, 1] == nz[, 2])
    }))
    data.frame(i = m[, 1], j = m[, 2], d = m[, 3] == 1)
  }
  n_trip <- nrow(trip)
  # 給定 sr 的 Hessian 區塊，算 L 的非零元素（順序同 trip）
  scale_vals <- function(h_sr) {
    if (one_dim) {
      hd <- as.vector(Matrix::diag(h_sr))[trip$i]
      return(1 / sqrt(abs(hd)))
    }
    unlist(lapply(units, \(e) {
      l_b <- unit_chol(as.matrix(h_sr[e, e]))$l
      nz <- which(lower.tri(l_b, diag = TRUE), arr.ind = TRUE)
      l_b[nz]
    }), use.names = FALSE)
  }
  centre_scale <- function() {
    lp_now <- lap$env$last.par
    h_now <- lap$env$spHess(lp_now, random = TRUE)
    list(centre = as.vector(lp_now[rnd][pos]), scale = scale_vals(h_now[pos, pos, drop = FALSE]))
  }
  cs0 <- centre_scale()
  agg <- Matrix::sparseMatrix(i = trip$i, j = seq_len(n_trip), x = 1, dims = c(k_sr, n_trip))
  diag_idx <- which(trip$d)
  sr_len <- lengths(start[sr])
  sr_off <- cumsum(c(0, sr_len))
  f <- model$f
  f_rc <- function(pars) {
    centre <- pars$jaba_rc_centre
    scl <- pars$jaba_rc_scale
    pars$jaba_rc_centre <- NULL
    pars$jaba_rc_scale <- NULL
    x_all <- do.call(c, unname(pars[sr]))
    u <- centre + as.vector(agg %*% (scl * x_all[trip$j]))
    for (j in seq_along(sr)) pars[[sr[j]]] <- u[sr_off[j] + seq_len(sr_len[j])]
    f(pars) - sum(log(scl[diag_idx]))
  }
  gh <- gh_rule(q)
  srq <- structure(list(x = gh$nodes, w = gh$weights / stats::dnorm(gh$nodes), method = "marginal_sr"),
    class = "SR")
  start0 <- start
  for (v in sr) start0[[v]][] <- 0
  start0$jaba_rc_centre <- cs0$centre
  start0$jaba_rc_scale <- cs0$scale
  rc <- tryCatch(RTMB::MakeADFun(f_rc, start0, random = c(lay$random, sr),
    integrate = stats::setNames(rep(list(srq), length(sr)), sr), map = lap$env$map, silent = TRUE),
    error = function(e) NULL)
  if (is.null(rc)) return(NULL)
  n_x <- length(par)
  if (length(rc$par) != n_x + k_sr + n_trip) return(NULL)
  # 條件眾數對外層參數的導數（中央差分，在眾數算一次；2d 次內層求解）
  u0 <- as.vector(lp[rnd])
  n_x0 <- length(par)
  jac <- matrix(0, length(rnd), n_x0)
  for (j in seq_len(n_x0)) {
    h <- 1e-4 * max(1, abs(par[j]))
    xp <- par
    xm <- par
    xp[j] <- xp[j] + h
    xm[j] <- xm[j] - h
    up <- tryCatch({
      lap$fn(xp)
      lap$env$last.par[rnd]
    }, error = function(e) NULL)
    um <- tryCatch({
      lap$fn(xm)
      lap$env$last.par[rnd]
    }, error = function(e) NULL)
    if (!is.null(up) && !is.null(um) && all(is.finite(up)) && all(is.finite(um))) jac[, j] <- (up - um) / (2 * h)
  }
  lap$fn(par)
  lp0 <- lap$env$last.par
  predict_u <- function(x) u0 + as.vector(jac %*% (x - par))
  # 一步 Newton：從外推點 u_pred，u1 = u_pred − H⁻¹ g；H 不正定或結果不是有限值時回傳 NULL
  newton_one <- function(x) {
    p_full <- lp0
    p_full[-rnd] <- x
    p_full[rnd] <- predict_u(x)
    g <- lap$env$f(p_full, order = 1)[rnd]
    # spHess() 回傳的稀疏矩陣帶著 TMB 快取的因式分解（@factors，屬於別的值）：Matrix::solve() 會直接拿來用，
    # 解出的步長是錯的（實測約 1e-10，正確的是 0.9）。先清掉快取再解
    h_u <- Matrix::forceSymmetric(lap$env$spHess(p_full, random = TRUE))
    h_u@factors <- list()
    step <- tryCatch(as.vector(Matrix::solve(h_u, g)), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) return(NULL)
    f_pred <- lap$env$f(p_full, order = 0)
    p_full[rnd] <- p_full[rnd] - step
    # 這一步要讓內層的負對數密度下降（H 不正定時可能往上走）；否則改跑完整的內層 Newton
    f_new <- lap$env$f(p_full, order = 0)
    if (!is.finite(f_new) || f_new > f_pred + 1e-8 * max(1, abs(f_pred))) return(NULL)
    h1 <- lap$env$spHess(p_full, random = TRUE)
    list(centre = as.vector(p_full[rnd][pos]), scale = scale_vals(h1[pos, pos, drop = FALSE]))
  }
  # 完整的內層 Newton，起點用外推點（random.start 在 TMB 的 env 裡求值；用完還原）
  exact_cs <- function(x) {
    old_start <- lap$env$random.start
    on.exit(lap$env$random.start <- old_start, add = TRUE)
    lap$env$jaba_u_start <- predict_u(x)
    lap$env$random.start <- quote(jaba_u_start)
    v_lap <- tryCatch(lap$fn(x), error = function(e) NaN)
    if (!is.finite(v_lap)) return(NULL)
    centre_scale()
  }
  last <- new.env(parent = emptyenv())
  inputs <- function(x) {
    if (!is.null(last$x) && identical(last$x, x)) return(last$v)
    cs <- if (inner == "newton1") tryCatch(newton_one(x), error = function(e) NULL) else NULL
    ok <- function(cs) !is.null(cs) && all(is.finite(cs$centre)) && all(is.finite(cs$scale))
    if (!ok(cs)) cs <- exact_cs(x)
    if (!ok(cs)) return(NULL)
    last$x <- x
    last$v <- c(x, cs$centre, cs$scale)
    last$v
  }
  fn <- function(x) {
    v <- inputs(x)
    if (is.null(v)) return(NaN)
    as.numeric(rc$fn(v))
  }
  list(fn = fn, q = q, inner = inner)
}
