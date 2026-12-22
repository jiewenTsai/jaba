# 邊際抽樣：能力用和 ECM 相同的數值積分消去，後驗相同的人合併 ------------------------------
#
# 目標是參數的邊際後驗：先驗乘上 exp(ECM 的邊際目標)，也就是 cond_ecm(prior = "map") 求眾數的那個分配。
# 這是 collapsed Gibbs 的兩段：
#   1. 參數 | 資料（能力已積掉）：沒有現成的條件分配，用 MH
#   2. 能力 | 參數、資料：在格點上是精確的離散分配。這裡不抽，直接把它的平均與變異數對抽樣平均
#      （Rao-Blackwell），得到每個人的 eap 與 psd
# 第 1 段的提議分配來自眾數的常態近似 N(m, S)，S 是自由尺度上負 Hessian 的反矩陣：
#   u' = m + rho (u - m) + sqrt(1 - rho^2) L z，L L' = S
# 這個提議對 N(m, S) 可逆，接受率是 w(u') / w(u)，w 是目標除以 N(m, S)。rho = 0 就是獨立提議。
# 預燒時依接受率調 rho。每次提議只算一次邊際目標，成本看類數，不看人數。
# 梯度用 EM 的恆等式：邊際目標的梯度等於期望完整資料對數概似（事後權重固定）的梯度，
# 所以直接差分 ECM 的 expected_*_target()，一個區塊只要幾次。Hessian 再差分梯度。
# 格點在一開始的 ECM 解上定好（適應式格點也在那裡定），抽樣時不再移動。

grid_updates <- c("mh", "normal", "lasso", "gamma", "invgamma", "beta")

gibbs_grid <- function(cm, plan, n_iter, n_burn, monitor = NULL, verbose = FALSE) {
  if (!is.null(cm$cml)) stop("jaba.cond: collapse = TRUE is not for conditional likelihood models (they do not depend on the number of persons)", call. = FALSE)
  t0 <- proc.time()[[3]]
  start <- ecm_fit(cm, plan, "map", NULL, 1000, 1e-6, NULL, TRUE, NULL, 6, NULL, FALSE, 1, TRUE)
  ccm <- start$collapse$cm %||% start$cm
  cplan <- start$collapse$plan %||% start$plan
  setup <- start$collapse$setup %||% start$setup
  blocks <- cplan[setup$params]
  bad <- Filter(\(b) !b$update %in% grid_updates || length(b$mvn_children) > 0, blocks)
  if (is.null(setup$latent) || isTRUE(setup$discrete) || NCOL(setup$nodes) != 1 || !is.null(setup$bifactor) || length(bad) > 0) {
    stop("jaba.cond: collapse = TRUE needs one quadrature() variable and parameter blocks with independent elements",
      if (length(bad) > 0) sprintf(" (`%s` is a %s block)", bad[[1]]$var, bad[[1]]$update), call. = FALSE)
  }
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- start$values
  monitor <- monitor %||% setup$params
  if (!all(monitor %in% setup$params)) {
    stop("jaba.cond: with collapse = TRUE only the parameters can be monitored; the quadrature variable is summarized in `eap` and `psd`", call. = FALSE)
  }
  m <- marginal_frame(ccm, setup, blocks, start$values)
  t1 <- proc.time()[[3]]
  lap <- marginal_laplace(m)
  t2 <- proc.time()[[3]]
  if (verbose) message(sprintf("jaba.cond: %d free parameters; ECM %.1f s, curvature %.1f s", m$p, t1 - t0, t2 - t1))
  u <- lap$mode
  cur <- m$lp(u)
  w_of <- function(u, lp) lp + 0.5 * sum(backsolve(lap$R, u - lap$mode, transpose = TRUE)^2)
  cur_w <- w_of(u, cur$value)
  values <- m$values_at(u)
  col_names <- unlist(lapply(monitor, \(v) elem_names(v, length(values[[v]]))))
  draws <- matrix(NA_real_, n_iter, length(col_names), dimnames = list(NULL, col_names))
  size <- setup$freq %||% rep(1, nrow(cur$weights))
  eta <- node_values(setup, nrow(cur$weights))[, , 1]
  moments <- function(W) {
    p <- W / size
    mean_i <- rowSums(p * eta)
    list(m1 = mean_i, m2 = rowSums(p * eta^2))
  }
  stale <- grid_stale(setup, cur$weights)
  mom <- moments(cur$weights)
  m1 <- m2 <- 0
  step <- 1
  accepted <- batch <- 0
  for (it in seq_len(n_burn + n_iter)) {
    rho <- sqrt(1 - step^2)
    new_u <- lap$mode + rho * (u - lap$mode) + step * as.numeric(crossprod(lap$R, stats::rnorm(m$p)))
    new <- m$lp(new_u)
    new_w <- if (is.finite(new$value)) w_of(new_u, new$value) else -Inf
    if (is.finite(new_w) && log(stats::runif(1)) < new_w - cur_w) {
      u <- new_u
      cur <- new
      cur_w <- new_w
      values <- m$values_at(u)
      mom <- moments(cur$weights)
      batch <- batch + 1
      if (it > n_burn) accepted <- accepted + 1
    }
    if (it <= n_burn && it %% 25 == 0) {
      step <- min(1, step * exp(batch / 25 - 0.3))
      batch <- 0
    }
    if (it > n_burn) {
      draws[it - n_burn, ] <- unlist(values[monitor], use.names = FALSE)
      m1 <- m1 + mom$m1
      m2 <- m2 + mom$m2
    }
  }
  if (stale(cur)) {
    warning("jaba.cond: the posterior of the quadrature variable has moved away from the grid set at the start; the draws may be inaccurate", call. = FALSE)
  }
  eap <- m1 / max(n_iter, 1)
  psd <- sqrt(pmax(m2 / max(n_iter, 1) - eap^2, 0))
  pattern <- setup$pattern %||% seq_along(eap)
  list(draws = draws, accept = accepted / max(n_iter, 1), step = step, values = values, plan = plan,
    eap = eap[pattern], psd = psd[pattern], n_patterns = if (!is.null(start$collapse)) setup$n_units,
    n_nodes = ncol(cur$weights), n_free = m$p, start = start, seconds = c(ecm = t1 - t0, curvature = t2 - t1,
      sampling = proc.time()[[3]] - t2))
}

# 自由尺度上的邊際後驗與它的梯度。u 是所有參數區塊接起來的自由向量，固定的元素不動
marginal_frame <- function(cm, setup, blocks, values) {
  u_hat <- ecm_pack(blocks, values)
  n <- vapply(blocks, block_n_free, numeric(1))
  offset <- cumsum(c(0, n))[seq_along(n)]
  fixed_ok <- unlist(lapply(blocks, \(b) rep_len(b$free %||% TRUE, b$n_elem)))
  free <- is.finite(u_hat) & fixed_ok
  support <- lapply(blocks, \(b) b$support)
  full <- function(v) {
    u <- u_hat
    u[free] <- v
    u
  }
  values_at <- function(v) ecm_unpack(blocks, full(v), values)
  jac <- function(u) sum(vapply(seq_along(blocks), \(k) {
    e <- offset[k] + seq_len(n[k])
    sum(log_jacobian(u[e], support[[k]])[free[e]])
  }, numeric(1)))
  lp <- function(v) {
    o <- ecm_objective(cm, setup, values_at(v))
    o$value <- o$value + jac(full(v))
    o
  }
  # 可以一起擾動的元素：同一個區塊、在各自單位裡的同一個位置
  groups <- list()
  for (k in seq_along(blocks)) {
    b <- blocks[[k]]
    pos <- b$pos %||% rep(1L, b$n_elem)
    unit <- b$unit %||% seq_len(b$n_elem)
    for (h in sort(unique(pos))) {
      e <- which(pos == h & free[offset[k] + seq_len(n[k])])
      if (length(e) > 0) groups[[length(groups) + 1]] <- list(block = k, index = offset[k] + e, unit = unit[e])
    }
  }
  target <- function(b, vals, weights) {
    if (!is.null(b$unit)) expected_unit_target(cm, setup, b, vals, weights) else expected_block_target(cm, setup, b, vals, weights)
  }
  to_v <- cumsum(free)
  grad <- function(v, h = 1e-4) {
    u <- full(v)
    weights <- ecm_objective(cm, setup, ecm_unpack(blocks, u, values))$weights
    g <- numeric(length(u))
    for (gr in groups) {
      b <- blocks[[gr$block]]
      up <- um <- u
      up[gr$index] <- u[gr$index] + h
      um[gr$index] <- u[gr$index] - h
      tp <- target(b, ecm_unpack(blocks, up, values), weights)
      tm <- target(b, ecm_unpack(blocks, um, values), weights)
      sp <- support[[gr$block]]
      g[gr$index] <- (tp[gr$unit] - tm[gr$unit]) / (2 * h) +
        (log_jacobian(up[gr$index], sp) - log_jacobian(um[gr$index], sp)) / (2 * h)
    }
    g[free]
  }
  list(p = sum(free), u0 = u_hat[free], lp = lp, grad = grad, values_at = values_at)
}

# 眾數與曲率：Hessian 用梯度的中央差分，再走幾步牛頓把眾數移到自由尺度（含 Jacobian）的眾數
marginal_laplace <- function(m, h = 1e-3, n_newton = 3) {
  u <- m$u0
  hessian <- function(u) {
    H <- vapply(seq_len(m$p), \(j) {
      e <- replace(numeric(m$p), j, h)
      (m$grad(u + e) - m$grad(u - e)) / (2 * h)
    }, numeric(m$p))
    (H + t(H)) / 2
  }
  info <- -hessian(u)
  ev <- eigen(info, symmetric = TRUE)
  floor <- max(ev$values) * 1e-8
  if (any(ev$values < floor)) info <- ev$vectors %*% (pmax(ev$values, floor) * t(ev$vectors))
  S <- solve(info)
  S <- (S + t(S)) / 2
  for (i in seq_len(n_newton)) {
    step <- as.numeric(S %*% m$grad(u))
    u <- u + step
    if (max(abs(step) / sqrt(diag(S))) < 0.01) break
  }
  list(mode = u, cov = S, R = chol(S))
}
