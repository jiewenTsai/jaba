# 外層格點的比較：乘積格點、稀疏格點（Smolyak）、k = 1 與中心複合設計（CCD）。
# 輸出 bench/elgm/grids.csv：每個例子、每種格點的點數、秒數、log p(y)，以及平均和 SD 對參考的最大誤差（以參考 SD 為單位）。
# 參考：eight schools 用暴力積分的平均；GLMM 用乘積格點 k = 5（78,125 點）；2PL 用稀疏格點 level 4（6,545 點）。
# CCD 不在套件裡（結論見 README.md），這裡是原型：用 jaba_elgm() 結果的眾數、Hessian 與目標函數重新正規化。
source("bench/elgm/common.R")

# CCD（Rue, Martino & Chopin, 2009）：z 尺度上的中心點、2d 個軸點與 2N 個角點，除中心外都在半徑 f0 sqrt(d) 的球面上。
# 角點取 Sylvester–Hadamard 矩陣（N 是 ≥ d + 1 的 2 的次方）的第 2 到 d + 1 欄加上反號：各欄平衡、兩兩正交。
# 權重對 g = exp(-|z|²/2) 與 |z|² exp(-|z|²/2) 都精確：a = 1 / (f0² - 1)，中心 C = (2π)^{d/2} / (1 + a)，
# 其餘各 C a exp(r²/2) / m
ccd_design <- function(d, f0 = 1.1) {
  r <- f0 * sqrt(d)
  n_h <- 2^ceiling(log2(d + 1))
  h <- matrix(1, 1, 1)
  while (nrow(h) < n_h) h <- rbind(cbind(h, h), cbind(h, -h))
  corner <- h[, 1 + seq_len(d), drop = FALSE]
  corner <- f0 * rbind(corner, -corner)
  axial <- rbind(diag(r, d), diag(-r, d))
  z <- rbind(rep(0, d), axial, corner)
  m <- nrow(z) - 1
  a <- 1 / (f0^2 - 1)
  log_c <- d / 2 * log(2 * pi) - log1p(a)
  list(z = z, log_w = c(log_c, rep(log_c + log(a) + r^2 / 2 - log(m), m)))
}

# u = 眾數 + V Λ^{1/2} S z（V Λ V' = H^{-1}）。S 是 INLA 的偏態修正：沿每個主軸在 z = ±2 求 log 後驗，
# 下降 Δ 時該方向的尺度 s = 2 / sqrt(2 Δ)。權重乘上各座標的 s（z_j = 0 時取兩邊平均）
ccd_normalize <- function(optres, cores) {
  d <- length(optres$mode)
  design <- ccd_design(d)
  eval_rows <- function(rows) unlist(parallel::mclapply(rows, optres$ff$fn, mc.cores = cores))
  eg <- eigen(solve(optres$hessian), symmetric = TRUE)
  l_mat <- eg$vectors %*% diag(sqrt(pmax(eg$values, 0)), d)
  lp0 <- optres$ff$fn(optres$mode)
  probe <- rbind(diag(2, d), diag(-2, d))
  drop <- lp0 - eval_rows(lapply(seq_len(2 * d), \(i) optres$mode + as.vector(l_mat %*% probe[i, ])))
  s_dir <- ifelse(is.finite(drop) & drop > 0, 2 / sqrt(2 * drop), 1)
  s_pos <- s_dir[seq_len(d)]
  s_neg <- s_dir[d + seq_len(d)]
  z <- design$z
  n_z <- nrow(z)
  s_mat <- ifelse(z > 0, rep(s_pos, each = n_z), ifelse(z < 0, rep(s_neg, each = n_z),
    rep((s_pos + s_neg) / 2, each = n_z)))
  nodes <- sweep((z * s_mat) %*% t(l_mat), 2, optres$mode, "+")
  log_w <- design$log_w + sum(log(sqrt(pmax(eg$values, 0)))) + rowSums(log(s_mat))
  logpost <- eval_rows(lapply(seq_len(n_z), \(i) nodes[i, ]))
  lw <- logpost + log_w
  top <- max(lw)
  log_ml <- top + log(sum(exp(lw - top)))
  nw <- as.data.frame(nodes)
  names(nw) <- paste0("theta", seq_len(d))
  nw$weights <- exp(log_w)
  nw$logpost <- logpost
  nw$logpost_normalized <- logpost - log_ml
  list(nodesandweights = nw, lognormconst = log_ml, n_eval = n_z + 2 * d + 1)
}

# 原尺度的平均與 SD（和 aghq_summary() 相同的節點動差）
node_moments <- function(quad, fit) {
  d <- length(fit$mode_u)
  nd <- quad_nodes(quad, d)
  tr <- outer_transform(fit$model$lower, fit$model$upper)
  x <- t(apply(nd$u, 1, tr$to_x))
  if (d == 1) x <- matrix(x, ncol = 1)
  m <- colSums(nd$w * x)
  list(mean = m, sd = sqrt(pmax(colSums(nd$w * x^2) - m^2, 0)))
}

rows <- list()
add <- function(case, grid, n, sec, log_ml, mom, ref_mean, ref_sd) {
  rows[[length(rows) + 1]] <<- data.frame(case = case, grid = grid, points = n, sec = round(sec, 2),
    log_ml = log_ml, mean_err_sd = max(abs(mom$mean - ref_mean) / ref_sd),
    sd_err_rel = if (is.null(ref_sd) || all(is.na(ref_sd))) NA else max(abs(mom$sd - ref_sd) / ref_sd))
}

# 重要性抽樣的參考值：u = 眾數 + L t（t 是自由度 df 的多元 t，L L' = H^{-1}），權重 = 後驗 / 提案。
# 給 log p(y)（附 delta 法的 SE）、原尺度的平均與 SD、有效樣本數。抽樣固定種子
is_reference <- function(fit, n_draw = 10000, df = 6, seed = 1) {
  set.seed(seed)
  optres <- fit$optresults
  d <- length(optres$mode)
  l_mat <- t(chol(solve(optres$hessian)))
  z <- matrix(stats::rnorm(n_draw * d), n_draw) / sqrt(stats::rchisq(n_draw, df) / df)
  u <- sweep(z %*% t(l_mat), 2, optres$mode, "+")
  log_q <- lgamma((df + d) / 2) - lgamma(df / 2) - d / 2 * log(df * pi) - sum(log(diag(l_mat))) -
    (df + d) / 2 * log1p(rowSums(z^2) / df)
  logpost <- unlist(parallel::mclapply(seq_len(n_draw), \(i) optres$ff$fn(u[i, ]), mc.cores = bench_cores))
  lw <- logpost - log_q
  ok <- is.finite(lw)
  top <- max(lw[ok])
  w_raw <- ifelse(ok, exp(lw - top), 0)
  log_ml <- top + log(mean(w_raw))
  se <- stats::sd(w_raw) / sqrt(n_draw) / mean(w_raw)
  w <- w_raw / sum(w_raw)
  tr <- outer_transform(fit$model$lower, fit$model$upper)
  x <- t(apply(u, 1, tr$to_x))
  m <- colSums(w * x)
  list(log_ml = log_ml, se = se, ess = 1 / sum(w^2), mean = m, sd = sqrt(colSums(w * x^2) - m^2))
}

run_case <- function(cs, ref_grid, grids) {
  if (identical(ref_grid$grid, "is")) {
    f1 <- suppressMessages(jaba_elgm(cs$model, k = 1))
    t0 <- tic()
    isr <- is_reference(f1)
    ref_mom <- list(mean = isr$mean, sd = isr$sd)
    ref_mean <- isr$mean
    ref_sd <- isr$sd
    add(cs$name, sprintf("IS (reference; ESS %.0f, SE of log p(y) %.4f)", isr$ess, isr$se), 10000,
      tic() - t0, isr$log_ml, ref_mom, ref_mean, ref_sd)
  } else {
    ref_fit <- suppressMessages(jaba_elgm(cs$model, grid = ref_grid$grid, k = ref_grid$k, cores = bench_cores))
    ref_mom <- list(mean = ref_fit$summary$mean, sd = ref_fit$summary$sd)
    ref_mean <- if (is.null(cs$ref)) ref_mom$mean else cs$ref
    ref_sd <- ref_mom$sd
    add(cs$name, sprintf("%s %d (reference)", ref_grid$grid, ref_grid$k), ref_fit$checks$n_nodes, ref_fit$sec,
      ref_fit$log_ml, ref_mom, ref_mean, ref_sd)
    if (isTRUE(ref_grid$is_check)) {
      isr <- is_reference(ref_fit)
      add(cs$name, sprintf("IS check (ESS %.0f, SE of log p(y) %.4f)", isr$ess, isr$se), 10000, NA, isr$log_ml,
        list(mean = isr$mean, sd = isr$sd), ref_mean, ref_sd)
    }
  }
  for (g in grids) {
    f <- suppressMessages(jaba_elgm(cs$model, grid = g$grid, k = g$k, cores = bench_cores))
    lab <- if (g$k == 1) "k = 1" else sprintf("%s %d", g$grid, g$k)
    add(cs$name, lab, f$checks$n_nodes, f$sec, f$log_ml, list(mean = f$summary$mean, sd = f$summary$sd), ref_mean,
      ref_sd)
  }
  # CCD：用 k = 1 的眾數與 Hessian（找眾數的時間算在 k = 1 那一列）
  f1 <- suppressMessages(jaba_elgm(cs$model, k = 1))
  t0 <- tic()
  cq <- ccd_normalize(f1$optresults, bench_cores)
  add(cs$name, "ccd (prototype)", cq$n_eval, f1$sec + tic() - t0, cq$lognormconst, node_moments(cq, f1), ref_mean,
    ref_sd)
}

run_case(bench_eight(), list(grid = "product", k = 15),
  list(list(grid = "product", k = 3), list(grid = "product", k = 7), list(grid = "product", k = 1)))
run_case(bench_glmm(), list(grid = "product", k = 5, is_check = TRUE),
  list(list(grid = "product", k = 3), list(grid = "sparse", k = 3), list(grid = "product", k = 1)))
run_case(bench_2pl(), list(grid = "is"),
  list(list(grid = "sparse", k = 4), list(grid = "sparse", k = 3), list(grid = "product", k = 1)))

out <- do.call(rbind, rows)
utils::write.csv(out, "bench/elgm/grids.csv", row.names = FALSE)
print(out, digits = 4)
