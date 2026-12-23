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
# 預燒時依接受率調 rho。之後再走一步隨機漫步 u' = u + rw L z（見迴圈前的說明）。
# 一輪算兩次邊際目標，成本看類數，不看人數。
# 梯度用 EM 的恆等式：邊際目標的梯度等於期望完整資料對數概似（事後權重固定）的梯度，
# 所以直接差分 ECM 的 expected_*_target()，一個區塊只要幾次。Hessian 再差分梯度。
# 格點在一開始的 ECM 解上定好（適應式格點也在那裡定），抽樣時不再移動。

# 自由尺度的 log |dx / du|，給不是逐元素轉換的區塊
block_log_jacobian <- function(b, u) {
  if (b$update == "dirichlet") {
    x <- block_from_free(b, u)
    return(sum(log(x)))
  }
  if (b$update %in% c("invwishart", "wishart")) {
    # x = L L'，u 是 L 的下三角、對角取 log：|dx / dL| = 2^p prod L_ii^(p - i + 1)，|dL / du| = prod L_ii
    p <- b$dim
    L <- matrix(0, p, p)
    L[lower.tri(L, diag = TRUE)] <- u
    return(p * log(2) + sum((p - seq_len(p) + 2) * diag(L)))
  }
  sum(log_jacobian(u, b$support)[rep_len(b$free %||% TRUE, length(u))])
}

grid_updates <- c("mh", "normal", "lasso", "gamma", "invgamma", "beta")

gibbs_grid <- function(cm, plan, n_iter, n_burn, monitor = NULL, n_nodes = NULL, verbose = FALSE, n_weights = 200) {
  if (!is.null(cm$cml)) stop("jaba.cond: collapse = TRUE is not for conditional likelihood models (they do not depend on the number of persons)", call. = FALSE)
  t0 <- proc.time()[[3]]
  start <- ecm_fit(cm, plan, "map", n_nodes, 1000, 1e-6, NULL, TRUE, NULL, 6, NULL, FALSE, 1, TRUE)
  ccm <- start$collapse$cm %||% start$cm
  cplan <- start$collapse$plan %||% start$plan
  setup <- start$collapse$setup %||% start$setup
  blocks <- cplan[setup$params]
  if (is.null(setup$latent) || isTRUE(setup$discrete)) {
    stop("jaba.cond: collapse = TRUE needs quadrature() variables (enumerate() variables are not supported)", call. = FALSE)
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
  # 獨立提議（rho = 0）用自由度 4 的 t 分配 t(m, S)，不用常態：尾巴比後驗厚，目標除以提議就有上界，
  # 鏈走到尾巴不會卡住。rho > 0 的提議只對常態可逆，照舊
  t_df <- 4
  wt_of <- function(u, lp) lp + 0.5 * (t_df + m$p) * log1p(sum(backsolve(lap$R, u - lap$mode, transpose = TRUE)^2) / t_df)
  cur_w <- w_of(u, cur$value)
  values <- m$values_at(u)
  col_names <- unlist(lapply(monitor, \(v) elem_names(v, length(values[[v]]))))
  draws <- matrix(NA_real_, n_iter, length(col_names), dimnames = list(NULL, col_names))
  size <- setup$freq %||% rep(1, nrow(cur$weights))
  # bifactor 的權重是「單位 × 節點平方」，不是一個人一列，這裡不整理能力
  eta <- if (is.null(setup$bifactor)) node_values(setup, nrow(cur$weights))
  moments <- function(W) {
    if (is.null(eta)) return(list(m1 = 0, m2 = 0))
    p <- W / size
    list(m1 = apply(eta, 3, \(x) rowSums(p * x)), m2 = apply(eta, 3, \(x) rowSums(p * x^2)))
  }
  stale <- grid_stale(setup, cur$weights)
  mom <- moments(cur$weights)
  m1 <- m2 <- 0
  step <- 1
  accepted <- batch <- 0
  # 第二個提議：隨機漫步 u' = u + rw L z。常態近似的尾巴比後驗薄時，獨立提議很少走到尾巴、走到了又很難離開
  # （w 沒有上界），抽樣的散布會偏小而且每次不同。隨機漫步在尾巴照樣能動，兩個提議輪流用
  rw <- 2.38 / sqrt(m$p)
  accepted_rw <- batch_rw <- 0
  # 留一部分自由尺度的抽樣值與它們的邊際後驗，給 cond_check_grid() 在較細的格點上重新加權
  keep <- unique(round(seq(1, max(n_iter, 1), length.out = min(n_iter, 200))))
  free_u <- matrix(NA_real_, length(keep), m$p)
  free_lp <- numeric(length(keep))
  for (it in seq_len(n_burn + n_iter)) {
    rho <- sqrt(1 - step^2)
    indep <- step >= 1
    new_u <- if (indep) {
      lap$mode + as.numeric(crossprod(lap$R, stats::rnorm(m$p))) / sqrt(stats::rchisq(1, t_df) / t_df)
    } else {
      lap$mode + rho * (u - lap$mode) + step * as.numeric(crossprod(lap$R, stats::rnorm(m$p)))
    }
    new <- m$lp(new_u)
    ratio_w <- if (indep) wt_of else w_of
    new_w <- if (is.finite(new$value)) ratio_w(new_u, new$value) else -Inf
    cur_w <- ratio_w(u, cur$value)
    if (is.finite(new_w) && log(stats::runif(1)) < new_w - cur_w) {
      u <- new_u
      cur <- new
      cur_w <- new_w
      values <- m$values_at(u)
      mom <- moments(cur$weights)
      batch <- batch + 1
      if (it > n_burn) accepted <- accepted + 1
    }
    new_u <- u + rw * as.numeric(crossprod(lap$R, stats::rnorm(m$p)))
    new <- m$lp(new_u)
    if (is.finite(new$value) && log(stats::runif(1)) < new$value - cur$value) {
      u <- new_u
      cur <- new
      values <- m$values_at(u)
      mom <- moments(cur$weights)
      batch_rw <- batch_rw + 1
      if (it > n_burn) accepted_rw <- accepted_rw + 1
    }
    if (it <= n_burn && it %% 25 == 0) {
      step <- min(1, step * exp(batch / 25 - 0.3))
      rw <- rw * exp(batch_rw / 25 - 0.25)
      batch <- batch_rw <- 0
    }
    if (it > n_burn) {
      draws[it - n_burn, ] <- unlist(values[monitor], use.names = FALSE)
      m1 <- m1 + mom$m1
      m2 <- m2 + mom$m2
      at <- match(it - n_burn, keep)
      if (!is.na(at)) {
        free_u[at, ] <- u
        free_lp[at] <- cur$value
      }
    }
  }
  proposal <- if (n_weights > 0) proposal_weights(m, lap, n_weights)
  if (stale(cur)) {
    warning("jaba.cond: the posterior of the quadrature variable has moved away from the grid set at the start; the draws may be inaccurate", call. = FALSE)
  }
  eap <- m1 / max(n_iter, 1)
  psd <- sqrt(pmax(m2 / max(n_iter, 1) - eap^2, 0))
  if (is.null(eta)) {
    eap <- psd <- NULL
  } else {
    pattern <- setup$pattern %||% seq_len(nrow(eap))
    eap <- drop(eap[pattern, , drop = FALSE])
    psd <- drop(psd[pattern, , drop = FALSE])
  }
  list(draws = draws, accept = accepted / max(n_iter, 1), step = step, accept_rw = accepted_rw / max(n_iter, 1), step_rw = rw,
    values = values, plan = plan,
    eap = eap, psd = psd, n_patterns = if (!is.null(start$collapse)) setup$n_units,
    n_nodes = ncol(cur$weights), n_free = m$p, curvature = lap$method, start = start, seconds = c(ecm = t1 - t0, curvature = t2 - t1,
      sampling = proc.time()[[3]] - t2), proposal = proposal,
    grid = list(n_nodes = n_nodes, dims = ncol(setup$nodes), cm = cm, plan = plan, u = free_u, lp = free_lp, index = keep,
      params = setup$params))
}

# 提議分配 N(m, S) 的品質與邊際概似。從 N(m, S) 獨立抽 n 個點，w = 目標 / 提議：
#   有效樣本比例 = (sum w)^2 / (n sum w^2)，1 表示後驗就是這個常態
#   log 邊際概似 = log mean(w)，目標含先驗與轉換的 Jacobian，所以是自由尺度上的積分
# 抽樣結束後才抽，前面的抽樣值不受影響
proposal_weights <- function(m, lap, n) {
  lw <- vapply(seq_len(n), \(i) {
    z <- stats::rnorm(m$p)
    v <- m$lp(lap$mode + as.numeric(crossprod(lap$R, z)))$value
    if (is.finite(v)) v + 0.5 * sum(z^2) else -Inf
  }, numeric(1))
  top <- max(lw)
  w <- exp(lw - top)
  log_norm <- 0.5 * m$p * log(2 * pi) + sum(log(diag(lap$R)))
  list(n = n, ess = sum(w)^2 / (n * sum(w^2)), log_evidence = top + log(mean(w)) + log_norm,
    mcse = stats::sd(w) / (mean(w) * sqrt(n)))
}

#' Check the quadrature grid of a marginal sampler
#'
#' Evaluates the marginal posterior again on a finer grid at some of the draws
#' of `cond_gibbs(collapse = TRUE)` and reweights them. If the grid was fine
#' enough, the weights are nearly equal and the posterior means do not move.
#'
#' @param fit The result of `cond_gibbs(collapse = TRUE)`.
#' @param n_nodes Number of nodes per dimension of the finer grid. The default
#'   is two times the number the fit used, plus one.
#' @return A list with `n_nodes` (coarse and fine), `n_draws`, `ess` (the
#'   effective share of the reweighted draws; 1 means the two grids agree),
#'   `sd_log_weight`, and `shift`: for every monitored element, the
#'   reweighted mean minus the mean of the same draws, in posterior standard
#'   deviations. `max_shift` is its largest absolute value.
#' @export
cond_check_grid <- function(fit, n_nodes = NULL) {
  g <- fit$grid
  if (is.null(g) || is.null(fit$start)) stop("jaba.cond: cond_check_grid() needs the result of cond_gibbs(collapse = TRUE)", call. = FALSE)
  coarse <- if (is.numeric(g$n_nodes)) g$n_nodes else round(fit$n_nodes^(1 / g$dims))
  if (is.null(n_nodes)) {
    if (!is.numeric(coarse) || abs(coarse^g$dims - fit$n_nodes) > 0.5) {
      stop("jaba.cond: the grid of this fit is not a regular one; give `n_nodes` for the finer grid", call. = FALSE)
    }
    n_nodes <- 2 * coarse + 1
  }
  fine <- suppressWarnings(ecm_fit(g$cm, g$plan, "map", n_nodes, 1, 1e-6, fit$start$values, FALSE, fit$start$adaptive, 1, NULL,
    FALSE, 1, TRUE))
  ccm <- fine$collapse$cm %||% fine$cm
  cplan <- fine$collapse$plan %||% fine$plan
  setup <- fine$collapse$setup %||% fine$setup
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$start$values
  m <- marginal_frame(ccm, setup, cplan[g$params], fit$start$values)
  if (m$p != ncol(g$u)) stop("jaba.cond: the finer grid changed the free parameters; cannot compare", call. = FALSE)
  lp_fine <- vapply(seq_len(nrow(g$u)), \(i) m$lp(g$u[i, ])$value, numeric(1))
  r <- lp_fine - g$lp
  ok <- is.finite(r)
  w <- numeric(length(r))
  w[ok] <- exp(r[ok] - max(r[ok]))
  x <- fit$draws[g$index, , drop = FALSE]
  shift <- (colSums(w * x) / sum(w) - colMeans(x)) / pmax(apply(fit$draws, 2, stats::sd), 1e-12)
  list(n_nodes = c(coarse = coarse, fine = n_nodes), n_draws = length(r), ess = sum(w)^2 / (length(w) * sum(w^2)),
    sd_log_weight = stats::sd(r[ok]), shift = shift, max_shift = max(abs(shift)))
}

# 自由尺度上的邊際後驗與它的梯度。u 是所有參數區塊接起來的自由向量，固定的元素不動
marginal_frame <- function(cm, setup, blocks, values) {
  u_hat <- ecm_pack(blocks, values)
  n <- vapply(blocks, block_n_free, numeric(1))
  offset <- cumsum(c(0, n))[seq_along(n)]
  fixed_ok <- unlist(lapply(blocks, \(b) if (block_n_free(b) == b$n_elem) rep_len(b$free %||% TRUE, b$n_elem) else rep(TRUE, block_n_free(b))))
  free <- is.finite(u_hat) & fixed_ok
  support <- lapply(blocks, \(b) b$support)
  full <- function(v) {
    u <- u_hat
    u[free] <- v
    u
  }
  values_at <- function(v) ecm_unpack(blocks, full(v), values)
  # 元素彼此獨立、有期望目標的區塊用 EM 恆等式算梯度；其他區塊（共變異數矩陣、機率向量、
  # 聯合抽的常態區塊）直接差分邊際後驗
  easy <- vapply(blocks, \(b) b$update %in% grid_updates && length(b$mvn_children) == 0, logical(1))
  jac <- function(u) sum(vapply(seq_along(blocks), \(k) {
    e <- offset[k] + seq_len(n[k])
    if (!easy[k]) return(block_log_jacobian(blocks[[k]], u[e]))
    sum(log_jacobian(u[e], support[[k]])[free[e]])
  }, numeric(1)))
  lp <- function(v) {
    o <- ecm_objective(cm, setup, values_at(v))
    o$value <- o$value + jac(full(v))
    o
  }
  # 可以一起擾動的元素：同一個區塊、在各自單位裡的同一個位置
  groups <- list()
  for (k in which(easy)) {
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
  grad <- function(v, h = 1e-4, weights = NULL) {
    u <- full(v)
    if (is.null(weights)) weights <- ecm_objective(cm, setup, ecm_unpack(blocks, u, values))$weights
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
    hard <- which(free & rep(!easy, n))
    for (j in hard) {
      e <- replace(numeric(length(u)), j, h)
      g[j] <- (lp((u + e)[free])$value - lp((u - e)[free])$value) / (2 * h)
    }
    g[free]
  }
  list(p = sum(free), u0 = u_hat[free], lp = lp, grad = grad, values_at = values_at,
    pattern = if (all(easy)) tryCatch(marginal_pattern(cm, blocks, offset, n, free), error = function(e) NULL),
    freq = setup$freq, plain = is.null(setup$bifactor))
}

# 期望完整資料對數概似（權重固定）的 Hessian 哪些位置可能不是 0：兩個元素出現在同一個宣告的同一列。
# 單位區塊的一列算碰到整個單位。回傳自由參數之間的鄰接矩陣；索引會隨參數值改變的子宣告回傳 NULL
marginal_pattern <- function(cm, blocks, offset, n, free) {
  to_v <- cumsum(free)
  by_decl <- list()
  add <- function(k, b, key, decl) {
    cur <- by_decl[[as.character(decl)]] %||% list()
    cur[[length(cur) + 1]] <- list(block = k, key = key)
    by_decl[[as.character(decl)]] <<- cur
  }
  for (k in seq_along(blocks)) {
    b <- blocks[[k]]
    unit <- b$unit
    e <- cm$elem_of_row[[b$prior_decl]]
    add(k, b, if (is.null(unit)) e else unit[e], b$prior_decl)
    for (ch in b$children) {
      if (isTRUE(ch$dynamic)) return(NULL)
      add(k, b, if (is.null(unit)) ch$elem else ch$unit_row, ch$decl)
    }
  }
  p <- sum(free)
  A <- diag(p) > 0
  members <- function(k, id) {
    b <- blocks[[k]]
    e <- if (is.null(b$unit)) id else which(b$unit == id)
    g <- offset[k] + e
    to_v[g[free[g]]]
  }
  for (entries in by_decl) {
    len <- max(vapply(entries, \(x) length(x$key), numeric(1)))
    keys <- vapply(entries, \(x) as.integer(rep_len(x$key, len)), integer(len))
    keys <- unique(matrix(keys, ncol = length(entries)))
    for (r in seq_len(nrow(keys))) {
      idx <- unlist(lapply(seq_along(entries), \(j) if (!is.na(keys[r, j])) members(entries[[j]]$block, keys[r, j])))
      if (length(idx) > 0) A[idx, idx] <- TRUE
    }
  }
  A
}

# 欄的分組：同一組的兩欄沒有共同的鄰居，所以一次擾動整組，每一列的反應只來自其中一欄
color_columns <- function(A) {
  B <- (A %*% A) > 0
  color <- integer(ncol(A))
  for (j in seq_len(ncol(A))) {
    used <- color[B[, j]]
    k <- 1L
    while (k %in% used) k <- k + 1L
    color[j] <- k
  }
  color
}

# 邊際後驗的 Hessian（Louis 1982 的恆等式）：
#   權重固定時期望完整資料對數概似的 Hessian（稀疏，照上面的分組差分梯度）
#   加上每一類裡完整資料分數在節點事後分配下的變異（分數用對數權重的差分，類的常數不影響變異）
marginal_hessian_louis <- function(m, u, h = 1e-4) {
  if (is.null(m$pattern) || !isTRUE(m$plain)) return(NULL)
  o <- m$lp(u)
  W <- o$weights
  if (!is.matrix(W)) return(NULL)
  # 和很多元素相連的欄（例如所有題目共用的斜率）單獨擾動，它的那一列由對稱補上，
  # 其餘的欄拿掉這些欄之後再分組
  A <- m$pattern
  hub <- rep(FALSE, m$p)
  color <- color_columns(A)
  repeat {
    j <- which.max(colSums(A))
    if (sum(A[, j]) <= 1) break
    A2 <- A
    A2[j, ] <- FALSE
    A2[, j] <- FALSE
    color2 <- color_columns(A2)
    if (max(color2[!hub & seq_len(m$p) != j]) + sum(hub) + 1 >= max(color[!hub]) + sum(hub)) break
    A <- A2
    hub[j] <- TRUE
    color <- color2
  }
  color[hub] <- 0L
  H <- matrix(0, m$p, m$p)
  column <- function(cols) {
    e <- numeric(m$p)
    e[cols] <- h
    (m$grad(u + e, weights = W) - m$grad(u - e, weights = W)) / (2 * h)
  }
  for (k in seq_len(max(color))) {
    cols <- which(color == k)
    d <- column(cols)
    for (j in cols) H[A[, j], j] <- d[A[, j]]
  }
  for (j in which(hub)) H[, j] <- H[j, ] <- column(j)
  live <- W > 0
  logW <- log(W)
  S <- matrix(0, length(W), m$p)
  for (j in seq_len(m$p)) {
    e <- replace(numeric(m$p), j, h)
    s <- (log(m$lp(u + e)$weights) - logW) / h
    s[!live | !is.finite(s)] <- 0
    S[, j] <- s
  }
  w <- as.numeric(W)
  size <- m$freq %||% rep(1, nrow(W))
  G <- rowsum(w * S, rep(seq_len(nrow(W)), ncol(W)), reorder = TRUE)
  H <- H + crossprod(S, w * S) - crossprod(G, G / size)
  (H + t(H)) / 2
}

# 眾數與曲率：Hessian 用梯度的中央差分，再走幾步牛頓把眾數移到自由尺度（含 Jacobian）的眾數
marginal_hessian_dense <- function(m, u, h = 1e-3) {
  H <- vapply(seq_len(m$p), \(j) {
    e <- replace(numeric(m$p), j, h)
    (m$grad(u + e) - m$grad(u - e)) / (2 * h)
  }, numeric(m$p))
  (H + t(H)) / 2
}

marginal_laplace <- function(m, n_newton = 3, method = c("louis", "dense")) {
  method <- match.arg(method)
  u <- m$u0
  H <- if (method == "louis") marginal_hessian_louis(m, u)
  if (is.null(H)) {
    H <- marginal_hessian_dense(m, u)
    method <- "dense"
  }
  info <- -H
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
  list(mode = u, cov = S, R = chol(S), method = method)
}
