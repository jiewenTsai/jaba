# ELGM 版原型第七版（v6 加：題目參數層 Laplace 的重要性抽樣修正 E19，LOAD 跳過眾數階段）
# 以下為 v6 說明。ELGM 版原型第六版（共用磁帶只輸出觀測類別，類別指標用 DataEval）：結構化 Laplace（Louis Hessian 加 adjoint 梯度）放進 jaba 的調整版 ELGM
# 三層：θ 適應求積（每個外層值重新放點）、題目參數 z 用 Laplace、超參數 h 用 AGHQ。
# 由 proto_struct3.R（arm C）改來：
#   1. θ 節點不再固定：set_nodes() 依條件眾數與曲率放點，重錄共用磁帶（只有題目參數是輸入）。
#   2. h 加先驗：σ 用 PC prior（Simpson et al. 2017；jaba 預設 P(σ > U) = 0.01，U = 3），平均 N(0, 30)。
#      h 已是 log σ 尺度，log 先驗含 Jacobian：log λ − λσ + log σ。
#   3. 眾數階段照 jaba_ml 的適應求積：固定節點找眾數、在眾數重新放點，重複到目標值穩定。
#   4. 眾數的 Hessian 對梯度做中央差分。
#   5. AGHQ（d = 6 時 jaba 預設乘積格點 k = 3，729 點）：每個節點先用 ψ̂(h0) + (dψ̂/dh)(h − h0) 外推，
#      在那裡算 θ 的條件眾數與曲率重新放點，再跑完整的內層 Newton。
# 環境變數：N、J、Q、K（AGHQ 每維點數）、CORES、NODES（只算前幾個節點，量時間用）、CHECK（小例對 TMB）
library(RTMB)
n <- as.integer(Sys.getenv("N", "200"))
n_item <- as.integer(Sys.getenv("J", "5"))
q <- as.integer(Sys.getenv("Q", "10"))
k_gh <- as.integer(Sys.getenv("K", "3"))
cores <- as.integer(Sys.getenv("CORES", "1"))
n_nodes_max <- as.integer(Sys.getenv("NODES", "0"))
do_check <- Sys.getenv("CHECK", "0") == "1"
out_tag <- Sys.getenv("TAG", sprintf("n%d_j%d", n, n_item))
# 輸出與讀入的資料夾（el/ 放 v6 的眾數快取，el7/ 放這一版的結果）
proto_dir <- Sys.getenv("PROTO_DIR", "proto_out")
peak_mb <- function() {
  st <- readLines("/proc/self/status")
  as.numeric(sub("\\D+(\\d+).*", "\\1", grep("^VmHWM", st, value = TRUE))) / 1024
}
tic <- function() proc.time()[["elapsed"]]
say <- function(...) {
  cat(sprintf(...), "\n", sep = "")
  flush.console()
}

# 資料（和 proto_struct3.R 相同）
set.seed(1)
n_step <- 3
n_cat <- n_step + 1
true_sa <- as.numeric(Sys.getenv("SA", "0.3"))
true_sb <- as.numeric(Sys.getenv("SB", "0.5"))
a0 <- matrix(exp(rnorm(n_item * n_step, 0, true_sa)), n_item, n_step)
b0 <- matrix(rnorm(n_item * n_step, rep(c(-1, 0, 1), each = n_item), true_sb), n_item, n_step)
th0 <- rnorm(n)
tppcm_lp <- function(th, a, b) {
  eta <- sapply(seq_len(n_step), \(l) a[l] * (th - b[l]))
  cum <- cbind(0, t(apply(matrix(eta, ncol = n_step), 1, cumsum)))
  cum - apply(cum, 1, max) - log(rowSums(exp(cum - apply(cum, 1, max))))
}
y_wide <- matrix(NA_integer_, n, n_item)
for (i in seq_len(n_item)) {
  lp <- tppcm_lp(th0, a0[i, ], b0[i, ])
  y_wide[, i] <- apply(exp(lp), 1, \(pr) sample.int(n_cat, 1, prob = pr))
}

# Gauss–Hermite（機率權重，總和 1）
gh_prob <- function(m) {
  jm <- matrix(0, m, m)
  for (j in seq_len(m - 1)) {
    jm[j, j + 1] <- sqrt(j)
    jm[j + 1, j] <- sqrt(j)
  }
  eg <- eigen(jm, symmetric = TRUE)
  list(x = eg$values, w = eg$vectors[1, ]^2)
}
gh_q <- gh_prob(q)
gx <- gh_q$x
gw <- gh_q$w

nq <- n * q
n_z <- 6 * n_item
idx_i <- lapply(seq_len(n_item), \(i) 6 * (i - 1) + 1:6)
cat_row <- lapply(seq_len(n_item), \(i) (rep(y_wide[, i], q) - 1) * nq + seq_len(nq))
is_la <- rep(c(rep(TRUE, 3), rep(FALSE, 3)), n_item)
step_of <- rep(1:3, 2 * n_item)
psi_idx <- seq_len(n_z)
k <- n_z
n_h <- 6

# θ 的條件眾數與曲率（給定全部題目參數 z）：每個單位一維 Newton，向量化跨單位。
# TPPCM：c_k = Σ_{l ≤ k} a_l (θ − b_l)，dc_k/dθ = A_k；dℓ/dθ = A_y − E[A]，d²ℓ/dθ² = −Var(A)
theta_modes <- function(z, start) {
  tc <- start
  for (it in 1:30) {
    g <- -tc
    h2 <- rep(-1, n)
    for (i in seq_len(n_item)) {
      x <- z[idx_i[[i]]]
      a <- exp(x[1:3])
      b <- x[4:6]
      c1 <- a[1] * (tc - b[1])
      c2 <- c1 + a[2] * (tc - b[2])
      c3 <- c2 + a[3] * (tc - b[3])
      cm <- cbind(0, c1, c2, c3)
      mx <- pmax(0, c1, c2, c3)
      pr <- exp(cm - mx)
      pr <- pr / rowSums(pr)
      a_cum <- c(0, cumsum(a))
      e1 <- as.vector(pr %*% a_cum)
      e2 <- as.vector(pr %*% a_cum^2)
      g <- g + a_cum[y_wide[, i]] - e1
      h2 <- h2 - (e2 - e1^2)
    }
    step <- g / h2
    tc <- tc - step
    if (max(abs(step)) < 1e-10) break
  }
  list(ctr = tc, scl = 1 / sqrt(-h2))
}

# 放點並重錄共用磁帶。tp_s（三階）只有梯度要用，延後到第一次用時再錄
# θ 節點用 DataEval 從 env 取：換節點時只要 force.update，不重錄（E05、E06）
node_env <- new.env()
fetch_th <- function(dummy) node_env$th
fetch_ind <- function(dummy) node_env$ind
f_lp <- function(x) {
  th <- DataEval(fetch_th, x[1])
  ind <- DataEval(fetch_ind, x[1])
  a <- exp(x[1:3])
  b <- x[4:6]
  c1 <- a[1] * (th - b[1])
  c2 <- c1 + a[2] * (th - b[2])
  c3 <- c2 + a[3] * (th - b[3])
  lse <- log(1 + exp(c1) + exp(c2) + exp(c3))
  ind[seq_len(nq)] * c1 + ind[nq + seq_len(nq)] * c2 + ind[2 * nq + seq_len(nq)] * c3 - lse
}
# 每題的類別指標（類別 2、3、4；長度 3nq），換題時 force.update 所有磁帶
ind_list <- lapply(seq_len(n_item), \(i) {
  yy <- rep(y_wide[, i], q)
  c(yy == 2, yy == 3, yy == 4) * 1
})
all_tapes <- function() Filter(Negate(is.null), list(tp_l, tp_j, tp_h, tp_wh, tp_tau, tp_t2, tp_t4))
use_item <- function(i) {
  node_env$ind <- ind_list[[i]]
  for (tp in all_tapes()) tp$force.update()
}
x_tape <- c(0, 0, 0, -1, 0, 1)
memo <- new.env()
use_fast_tr <- Sys.getenv("FAST_TR", "1") == "1"
inner_tol <- 1e-8
tp_l <- NULL
tp_tau <- NULL
tp_t2 <- NULL
tp_t4 <- NULL
tp_j <- NULL
tp_h <- NULL
tp_wh <- NULL
tp_s <- NULL
set_nodes <- function(ctr, scl) {
  th <<- as.vector(outer(ctr, rep(1, q)) + outer(scl, gx))
  lw <<- as.vector(outer(rep(1, n), log(gw)) + dnorm(matrix(th, n, q), log = TRUE) -
    outer(rep(1, n), dnorm(gx, log = TRUE)) + log(scl))
  node_env$th <- th
  if (is.null(node_env$ind)) node_env$ind <- ind_list[[1]]
  if (is.null(tp_l)) {
    tp_l <<- MakeTape(f_lp, x_tape)
    tp_j <<- tp_l$jacfun()
    tp_h <<- tp_j$jacfun()
    build_tp_w()
  } else {
    tp_l$force.update()
    tp_j$force.update()
    tp_h$force.update()
    tp_wh$force.update()
    if (!is.null(tp_s)) tp_s$force.update()
    if (!is.null(tp_tau)) {
      tp_tau$force.update()
      tp_t2$force.update()
      tp_t4$force.update()
    }
  }
  memo$phi <- NULL
  invisible()
}
# 函數值只要每題的 Σ π S（6 × 6）：錄「加權和」的 Hessian 磁帶，權重 π 也用 DataEval 換（E08）
fetch_w <- function(dummy) node_env$w
f_w <- function(x) sum(DataEval(fetch_w, x[1]) * f_lp(x))
build_tp_w <- function() {
  node_env$w <- numeric(nq)
  tp_w <<- MakeTape(f_w, x_tape)
  tp_wh <<- tp_w$jacfun()$jacfun()
}
# 梯度用的三條磁帶（E12）：W、U 也用 DataEval 換，各群共用
fetch_wm <- function(dummy) node_env$wm
fetch_u <- function(dummy) node_env$u
build_grad_tapes <- function() {
  node_env$wm <- numeric(36)
  node_env$u <- numeric(nq * 6)
  # τ_r = tr(W H_r)：逐列，輸出 4nq 個數（不把 4nq × 36 的 Hessian 拿回 R）
  tp_tau <<- MakeTape(function(x) {
    hm <- matrix(tp_h(x), nq, 36)
    as.vector(hm %*% DataEval(fetch_wm, x[1]))
  }, x_tape)
  # t2 = ∇ tr(W ∇²(Σ π ℓ))（π 固定）：對加權和 Hessian 磁帶再微分一次
  tp_t2 <<- MakeTape(function(x) sum(DataEval(fetch_wm, x[1]) * tp_wh(x)), x_tape)$jacfun()
  # t4 = 2 Σ π H_r v_r = 2 ∇ Σ_r U_r · ∇ℓ_r，U_r = π_r v_r
  tp_t4 <<- MakeTape(function(x) sum(DataEval(fetch_u, x[1]) * tp_j(x)), x_tape)$jacfun()
}
build_tp_s <- function() {
  f_s <- function(zz) {
    x <- zz[1:6]
    cw <- zz[6 + seq_len(nq)]
    w <- zz[6 + nq + 1:36]
    hs <- matrix(tp_h(x), nq, 36)
    sum(cw * as.vector(hs %*% w))
  }
  tp_s <<- MakeTape(f_s, c(x_tape, numeric(nq), numeric(36)))
}

# 只算梯度（給固定 Hessian 的 Newton）：tp_l、tp_j 與 π
grad_only <- function(z, h) {
  ell <- lw
  dmat <- matrix(0, nq, n_z)
  for (i in seq_len(n_item)) {
    x <- z[idx_i[[i]]]
    use_item(i)
    ell <- ell + tp_l(x)
    dmat[, idx_i[[i]]] <- matrix(tp_j(x), nq, 6)
  }
  lm <- matrix(ell, n, q)
  mx <- apply(lm, 1, max)
  pi_v <- as.vector(exp(lm - (log(rowSums(exp(lm - mx))) + mx)))
  -colSums(pi_v * dmat) + prior_parts(z, h)$gpsi
}
eval_items <- function(z, full = TRUE) {
  ell <- lw
  dmat <- matrix(0, nq, n_z)
  s_list <- vector("list", n_item)
  for (i in seq_len(n_item)) {
    x <- z[idx_i[[i]]]
    use_item(i)
    ell <- ell + tp_l(x)
    dmat[, idx_i[[i]]] <- matrix(tp_j(x), nq, 6)
    if (full) s_list[[i]] <- matrix(tp_h(x), nq, 36)
  }
  lm <- matrix(ell, n, q)
  mx <- apply(lm, 1, max)
  m_p <- log(rowSums(exp(lm - mx))) + mx
  pi_v <- as.vector(exp(lm - m_p))
  g_bar <- rowsum(pi_v * dmat, rep(seq_len(n), q), reorder = TRUE)
  dc <- dmat - g_bar[rep(seq_len(n), q), ]
  a_full <- -crossprod(sqrt(pi_v) * dc)
  for (i in seq_len(n_item)) {
    ii <- idx_i[[i]]
    sw <- if (full) {
      matrix(colSums(pi_v * s_list[[i]]), 6, 6)
    } else {
      node_env$w <- pi_v
      use_item(i)
      matrix(tp_wh(z[ii]), 6, 6)
    }
    a_full[ii, ii] <- a_full[ii, ii] - sw
  }
  list(z = z, m_p = m_p, pi_v = pi_v, dc = dc, s_list = if (full) s_list, a_full = a_full,
    g_data = -colSums(pi_v * dmat), full = full)
}

# 題目參數的高斯先驗（給定 h）：la ~ N(h1, e^{h2})，b_l ~ N(h_{2+l}, e^{h6})
prior_parts <- function(z, h) {
  mu <- ifelse(is_la, h[1], h[2 + step_of])
  sg <- ifelse(is_la, exp(h[2]), exp(h[6]))
  r <- (z - mu) / sg
  nlp <- sum(0.5 * r^2 + log(sg)) + k / 2 * log(2 * pi)
  mu_col <- ifelse(is_la, 1, 2 + step_of)
  sg_col <- ifelse(is_la, 2, 6)
  dh_nlp <- numeric(n_h)
  dh_prec <- matrix(0, k, n_h)
  dh_gpsi <- matrix(0, k, n_h)
  for (j in seq_len(k)) {
    dh_nlp[mu_col[j]] <- dh_nlp[mu_col[j]] - r[j] / sg[j]
    dh_nlp[sg_col[j]] <- dh_nlp[sg_col[j]] + 1 - r[j]^2
    dh_prec[j, sg_col[j]] <- -2 / sg[j]^2
    dh_gpsi[j, mu_col[j]] <- -1 / sg[j]^2
    dh_gpsi[j, sg_col[j]] <- -2 * r[j] / sg[j]
  }
  list(nlp = nlp, gpsi = r / sg, prec = 1 / sg^2, dh_nlp = dh_nlp, dh_prec = dh_prec, dh_gpsi = dh_gpsi)
}

# 超參數的先驗（jaba 的預設）：平均 N(0, 10U)，σ 用 PC prior，U = 3
u_pc <- 3
lambda_pc <- -log(0.01) / u_pc
is_sd_h <- c(FALSE, TRUE, FALSE, FALSE, FALSE, TRUE)
hyper_nlp <- function(h) {
  s <- h[is_sd_h]
  -sum(dnorm(h[!is_sd_h], 0, 10 * u_pc, log = TRUE)) - sum(log(lambda_pc) - lambda_pc * exp(s) + s)
}
hyper_gr <- function(h) {
  g <- numeric(n_h)
  g[!is_sd_h] <- h[!is_sd_h] / (10 * u_pc)^2
  g[is_sd_h] <- lambda_pc * exp(h[is_sd_h]) - 1
  g
}

inner <- function(phi, psi_start = NULL) {
  if (!is.null(memo$phi) && identical(memo$phi, phi)) return(memo$st)
  psi <- if (is.null(psi_start)) memo$psi else psi_start
  for (it in 1:50) {
    ev <- eval_items(psi, full = FALSE)
    pr <- prior_parts(psi, phi)
    g <- ev$g_data + pr$gpsi
    h <- ev$a_full + diag(pr$prec, k)
    # 試到極端的 h 時內層可能發散：回傳 Inf 讓 nlminb 退回，ψ 還原成起點
    if (!all(is.finite(g)) || !all(is.finite(h))) {
      st <- list(bad = TRUE)
      memo$phi <- phi
      memo$st <- st
      return(st)
    }
    if (max(abs(g)) < inner_tol) break
    psi <- psi - solve(h, g)
  }
  memo$psi <- psi
  st <- list(psi = psi, ev = ev, pr = pr, h = h, iters = it)
  memo$phi <- phi
  memo$st <- st
  st
}
lap_fn <- function(phi) {
  st <- inner(phi)
  if (isTRUE(st$bad)) return(Inf)
  -sum(st$ev$m_p) + st$pr$nlp + 0.5 * determinant(st$h)$modulus - k / 2 * log(2 * pi)
}
trace_terms <- function(st, w) {
  if (is.null(tp_s)) build_tp_s()
  ev <- st$ev
  pi_v <- ev$pi_v
  wdc <- ev$dc %*% w
  tau <- numeric(nq)
  t2 <- numeric(n_z)
  t4 <- numeric(n_z)
  for (i in seq_len(n_item)) {
    ii <- idx_i[[i]]
    wii <- w[ii, ii]
    tau <- tau + as.vector(ev$s_list[[i]] %*% as.vector(wii))
    cw <- numeric(nq)
    cw[cat_row[[i]]] <- pi_v
    t2[ii] <- as.vector(tp_s$jacobian(c(st$psi[ii], cw, as.vector(wii))))[1:6]
    s_i <- ev$s_list[[i]]
    v <- wdc[, ii]
    sv <- matrix(0, nq, 6)
    for (j in 1:6) sv <- sv + s_i[, (j - 1) * 6 + 1:6] * v[, j]
    t4[ii] <- 2 * colSums(pi_v * sv)
  }
  kappa <- rowSums(wdc * ev$dc)
  t1 <- colSums(pi_v * tau * ev$dc)
  t3 <- colSums(pi_v * kappa * ev$dc)
  -(t1 + t2 + t3 + t4)
}
trace_terms_fast <- function(st, w) {
  if (is.null(tp_tau)) build_grad_tapes()
  ev <- st$ev
  pi_v <- ev$pi_v
  wdc <- ev$dc %*% w
  tau <- numeric(nq)
  t2 <- numeric(n_z)
  t4 <- numeric(n_z)
  for (i in seq_len(n_item)) {
    ii <- idx_i[[i]]
    x <- st$psi[ii]
    node_env$wm <- as.vector(w[ii, ii])
    node_env$w <- pi_v
    node_env$u <- as.vector(pi_v * wdc[, ii])
    use_item(i)
    tau <- tau + tp_tau(x)
    t2[ii] <- tp_t2(x)
    t4[ii] <- 2 * tp_t4(x)
  }
  kappa <- rowSums(wdc * ev$dc)
  t1 <- colSums(pi_v * tau * ev$dc)
  t3 <- colSums(pi_v * kappa * ev$dc)
  -(t1 + t2 + t3 + t4)
}
lap_gr <- function(phi) {
  st <- inner(phi)
  w <- solve(st$h)
  dld_psi <- 0.5 * (if (use_fast_tr) trace_terms_fast(st, w) else {
    if (!isTRUE(st$ev$full)) st$ev <- eval_items(st$psi, full = TRUE)
    trace_terms(st, w)
  })
  j_pf <- st$pr$dh_gpsi
  dj <- st$pr$dh_nlp
  dld_dir <- 0.5 * colSums(diag(w) * st$pr$dh_prec)
  dj + dld_dir - as.vector(crossprod(j_pf, w %*% dld_psi))
}
post_fn <- function(h) lap_fn(h) + hyper_nlp(h)
post_gr <- function(h) lap_gr(h) + hyper_gr(h)
# 條件眾數對 h 的導數（固定節點）：dψ̂/dh = −H⁻¹ J_ψh
dpsi_dh <- function(h) {
  st <- inner(h)
  -solve(st$h, st$pr$dh_gpsi)
}

# 起點：題目參數用真值，θ 節點放在真值下的條件眾數
z0 <- as.vector(sapply(seq_len(n_item), \(i) c(log(a0[i, ]), b0[i, ])))
h0 <- c(0, log(true_sa), -1, 0, 1, log(true_sb))
t_start <- tic()
memo$psi <- z0
tm <- theta_modes(z0, rep(0, n))
t0 <- tic()
set_nodes(tm$ctr, tm$scl)
say("tapes (no third order) %.1f s, peak %.0f MB", tic() - t0, peak_mb())

load_tag <- Sys.getenv("LOAD", "")
if (nzchar(load_tag)) {
  # 讀 v6 存好的眾數與 Hessian（同一份資料：同 seed、N、J、SA、SB、Q）
  saved <- readRDS(file.path(proto_dir, "el", sprintf("elgm6_%s.rds", load_tag)))
  stopifnot(saved$n == n, saved$n_item == n_item, saved$q == q)
  memo$psi <- saved$psi_mode
  tm <- theta_modes(saved$psi_mode, rep(0, n))
  set_nodes(tm$ctr, tm$scl)
  h_mode <- saved$h_mode
  st_mode <- inner(h_mode, saved$psi_mode)
  psi_mode <- st_mode$psi
  ctr_mode <- tm$ctr
  hess <- saved$hess
  say("loaded mode and Hessian from elgm6_%s.rds", load_tag)
} else {
t_mode <- tic()
h_cur <- h0
obj_prev <- Inf
n_fn <- 0
n_gr <- 0
for (round in 1:6) {
  t0 <- tic()
  opt <- nlminb(h_cur, \(p) {
    n_fn <<- n_fn + 1
    post_fn(p)
  }, \(p) {
    n_gr <<- n_gr + 1
    post_gr(p)
  })
  h_cur <- opt$par
  say("round %d: %.1f s, conv %d, -log post %.6f, h = %s, peak %.0f MB", round, tic() - t0, opt$convergence,
    opt$objective, paste(signif(h_cur, 5), collapse = " "), peak_mb())
  if (abs(obj_prev - opt$objective) < 1e-4) break
  obj_prev <- opt$objective
  st <- inner(h_cur)
  tm <- theta_modes(st$psi, tm$ctr)
  set_nodes(tm$ctr, tm$scl)
}
say("mode stage %.1f s, %d fn, %d gr", tic() - t_mode, n_fn, n_gr)
h_mode <- h_cur
st_mode <- inner(h_mode)
psi_mode <- st_mode$psi
ctr_mode <- tm$ctr

# 眾數的 Hessian：對梯度中央差分（固定節點）
t0 <- tic()
step_h <- 1e-4
hess <- matrix(0, n_h, n_h)
for (j in seq_len(n_h)) {
  e <- numeric(n_h)
  e[j] <- step_h
  memo$psi <- psi_mode
  gp <- post_gr(h_mode + e)
  memo$psi <- psi_mode
  gm <- post_gr(h_mode - e)
  hess[, j] <- (gp - gm) / (2 * step_h)
}
hess <- (hess + t(hess)) / 2
}
memo$psi <- psi_mode
jac_psi <- dpsi_dh(h_mode)
a_data_mode <- inner(h_mode)$ev$a_full
f_mode <- post_fn(h_mode)
say("Hessian at mode (%.1f s); eigenvalues %s", if (nzchar(load_tag)) 0 else tic() - t0, paste(signif(eigen(hess, symmetric = TRUE)$values, 4),
  collapse = " "))
cov_h <- solve(hess)
say("Gaussian (k = 1) SD: %s", paste(signif(sqrt(diag(cov_h)), 4), collapse = " "))

# 每個節點重新放點的目標函數。內層停在 |g| < 1e-6：二次收斂下多走一步對函數值的影響 < 1e-12（E08）
inner_tol <- as.numeric(Sys.getenv("GRID_TOL", "1e-6"))
chord <- Sys.getenv("CHORD", "0") == "1"
fn_recentred <- function(h) {
  psi_pred <- psi_mode + as.vector(jac_psi %*% (h - h_mode))
  tmh <- theta_modes(psi_pred, ctr_mode)
  set_nodes(tmh$ctr, tmh$scl)
  n_cheap <- 0
  if (chord) {
    # Hessian：眾數的資料部分加上這個節點的先驗精度（先驗精度隨 h 變很多，資料部分變得少）。
    # 梯度不降或不是有限值就放棄，從外推點改跑完整的 Newton
    h_ch <- tryCatch(chol(a_data_mode + diag(prior_parts(psi_pred, h)$prec, k)), error = function(e) NULL)
    psi <- psi_pred
    g_first <- NA
    ok <- !is.null(h_ch)
    for (it in seq_len(if (ok) 12 else 0)) {
      g <- grad_only(psi, h)
      n_cheap <- n_cheap + 1
      gm <- max(abs(g))
      if (is.na(g_first)) g_first <- gm
      if (!is.finite(gm) || gm > g_first) {
        ok <- FALSE
        break
      }
      if (gm < inner_tol) break
      psi <- psi - backsolve(h_ch, forwardsolve(t(h_ch), g))
    }
    if (ok) psi_pred <- psi
  }
  memo$psi <- psi_pred
  v <- post_fn(h)
  c(v, memo$st$iters + n_cheap)
}
# 題目參數層 Laplace 的重要性抽樣修正（E19）。
# 在這個 h：q(ψ) = N(ψ̂, H⁻¹)（Laplace 本身的高斯），θ 節點不動。
# log p(y | h) = Laplace + c(h)，c(h) = log mean_m exp(−NLL(ψ_m) + NLL(ψ̂) + |ε_m|² / 2)。
# 抽樣用固定的 ε（共同亂數、正負成對），c(h) 對 h 才平滑（Kuk 1999；Lai, Margossian & Sheldon 2026）
loglik_only <- function(z) {
  ell <- lw
  for (i in seq_len(n_item)) {
    x <- z[idx_i[[i]]]
    a <- exp(x[1:3])
    b <- x[4:6]
    c1 <- a[1] * (th - b[1])
    c2 <- c1 + a[2] * (th - b[2])
    c3 <- c2 + a[3] * (th - b[3])
    mx <- pmax(0, c1, c2, c3)
    lse <- mx + log(exp(-mx) + exp(c1 - mx) + exp(c2 - mx) + exp(c3 - mx))
    ind <- ind_list[[i]]
    ell <- ell + ind[seq_len(nq)] * c1 + ind[nq + seq_len(nq)] * c2 + ind[2 * nq + seq_len(nq)] * c3 - lse
  }
  lm <- matrix(ell, n, q)
  mx <- lm[cbind(seq_len(n), max.col(lm, ties.method = "first"))]
  sum(log(rowSums(exp(lm - mx))) + mx)
}
n_is <- as.integer(Sys.getenv("NIS", "400"))
set.seed(as.integer(Sys.getenv("ISSEED", "20261207")))
eps_half <- matrix(rnorm(k * n_is / 2), k, n_is / 2)
eps_is <- cbind(eps_half, -eps_half)
is_corr <- function(h, eps = eps_is, shift = 0) {
  st <- memo$st
  r_h <- chol(st$h)
  nll_hat <- -loglik_only(st$psi) + prior_parts(st$psi, h)$nlp
  lw_is <- apply(eps, 2, \(e) {
    psi <- st$psi + shift + backsolve(r_h, e)
    nll <- -loglik_only(psi) + prior_parts(psi, h)$nlp
    -nll + nll_hat + 0.5 * sum(e^2)
  })
  top <- max(lw_is)
  wn <- exp(lw_is - top)
  c(corr = top + log(mean(wn)), ess = sum(wn)^2 / sum(wn^2) / length(wn), nll_hat = nll_hat)
}

# 逐題區塊的 IS 修正（E21）：Laplace 誤差大多逐題累加。每題 i 在其他題固定於 ψ̂ 時，
# 用條件高斯 N(ψ̂_i, H_ii⁻¹) 抽 6 維，c ≈ Σ_i c_i。6 維的權重比 180 維穩定很多。
item_lp <- function(i, x) {
  a <- exp(x[1:3])
  b <- x[4:6]
  c1 <- a[1] * (th - b[1])
  c2 <- c1 + a[2] * (th - b[2])
  c3 <- c2 + a[3] * (th - b[3])
  mx <- pmax(0, c1, c2, c3)
  lse <- mx + log(exp(-mx) + exp(c1 - mx) + exp(c2 - mx) + exp(c3 - mx))
  ind <- ind_list[[i]]
  ind[seq_len(nq)] * c1 + ind[nq + seq_len(nq)] * c2 + ind[2 * nq + seq_len(nq)] * c3 - lse
}
n_isb <- as.integer(Sys.getenv("NISB", "200"))
set.seed(as.integer(Sys.getenv("ISSEED", "20261207")) + 1)
epsb_half <- matrix(rnorm(6 * n_isb / 2), 6, n_isb / 2)
eps_blk <- cbind(epsb_half, -epsb_half)
is_corr_block <- function(h, eps = eps_blk) {
  st <- memo$st
  psi <- st$psi
  mu <- ifelse(is_la, h[1], h[2 + step_of])
  sg <- ifelse(is_la, exp(h[2]), exp(h[6]))
  lp_hat <- lapply(seq_len(n_item), \(i) item_lp(i, psi[idx_i[[i]]]))
  ell_hat <- lw + Reduce(`+`, lp_hat)
  person <- rep(seq_len(n), q)
  lse_rows <- function(ell) {
    lm <- matrix(ell, n, q)
    mx <- lm[cbind(seq_len(n), max.col(lm, ties.method = "first"))]
    sum(log(rowSums(exp(lm - mx))) + mx)
  }
  m_hat <- lse_rows(ell_hat)
  c_i <- numeric(n_item)
  ess_i <- numeric(n_item)
  for (i in seq_len(n_item)) {
    ii <- idx_i[[i]]
    r_i <- chol(st$h[ii, ii])
    x_hat <- psi[ii]
    pr_hat <- sum(0.5 * ((x_hat - mu[ii]) / sg[ii])^2)
    lw_i <- apply(eps, 2, \(e) {
      x <- x_hat + backsolve(r_i, e)
      m_new <- lse_rows(ell_hat - lp_hat[[i]] + item_lp(i, x))
      pr_new <- sum(0.5 * ((x - mu[ii]) / sg[ii])^2)
      (m_new - m_hat) - (pr_new - pr_hat) + 0.5 * sum(e^2)
    })
    top <- max(lw_i)
    wn <- exp(lw_i - top)
    c_i[i] <- top + log(mean(wn))
    ess_i[i] <- sum(wn)^2 / sum(wn^2) / length(wn)
    xs <- x_hat + backsolve(r_i, eps)
    shift_blk[ii] <<- as.vector(xs %*% (wn / sum(wn))) - x_hat
  }
  c(corr = sum(c_i), ess = min(ess_i), nll_hat = NA)
}
shift_blk <- numeric(k)
is_corr_shift <- function(h) {
  is_corr_block(h)
  is_corr(h, shift = shift_blk)
}
is_mode <- Sys.getenv("ISMODE", "full")
is_fun <- switch(is_mode, block = is_corr_block, shift = is_corr_shift, is_corr)

# 固定在眾數節點時兩者應相同（眾數的 θ 中心本來就由 psi_mode 算出）
t0 <- tic()
v_chk <- fn_recentred(h_mode)
say("recentred fn at mode %.6f vs fixed-node %.6f (%.1f s, %d Newton)", v_chk[1], f_mode, tic() - t0, v_chk[2])

# 檢查 loglik_only 與 Laplace 目標一致：lap_fn = NLL(ψ̂) + log|H| / 2 − k log(2π) / 2
v0 <- fn_recentred(h_mode)
st0 <- memo$st
chk <- -loglik_only(st0$psi) + prior_parts(st0$psi, h_mode)$nlp + 0.5 * determinant(st0$h)$modulus - k / 2 * log(2 * pi)
say("loglik_only check: %.8f vs post_fn %.8f", chk + hyper_nlp(h_mode), v0[1])
sd_h <- sqrt(diag(cov_h))
c_fit <- NULL
if (Sys.getenv("ISDIAG", "1") == "1") {
  # 在眾數與每一維 ±1 SD 算 c(h)（13 點平行），配 c(h) ≈ c0 + g'(h − m) + ½ Σ_j c2_j (h_j − m_j)²（E24）。
  # 一階預測的平均偏移 = Σ g
  t0 <- tic()
  pts <- rbind(h_mode, do.call(rbind, lapply(seq_len(n_h), \(j) {
    e <- numeric(n_h)
    e[j] <- sd_h[j]
    rbind(h_mode + e, h_mode - e)
  })))
  ics <- parallel::mclapply(seq_len(nrow(pts)), \(r) {
    fn_recentred(pts[r, ])
    is_fun(pts[r, ])[1:2]
  }, mc.cores = cores, mc.preschedule = FALSE)
  ics <- do.call(rbind, ics)
  c0 <- ics[1, 1]
  cp <- ics[2 * seq_len(n_h), 1]
  cm <- ics[2 * seq_len(n_h) + 1, 1]
  g_c <- (cp - cm) / (2 * sd_h)
  c2 <- (cp - 2 * c0 + cm) / sd_h^2
  say("IS (%s) at %d points: %.1f s wall; c at mode %.5f, min ESS/M %.3f", is_mode, nrow(pts), tic() - t0, c0,
    min(ics[, 2]))
  say("  slope %s", paste(sprintf("%.4f", g_c), collapse = " "))
  say("  curvature %s", paste(sprintf("%.4f", c2), collapse = " "))
  shift <- as.vector(cov_h %*% g_c)
  say("predicted mean shift (first order) %s", paste(sprintf("%.5f", shift), collapse = " "))
  say("  in posterior SD units %s", paste(sprintf("%.3f", shift / sd_h), collapse = " "))
  c_fit <- function(h) sum(g_c * (h - h_mode)) + 0.5 * sum(c2 * (h - h_mode)^2)
}
do_is_grid <- Sys.getenv("ISGRID", "0") == "1"
do_is_fit <- Sys.getenv("ISFIT", "0") == "1" && !is.null(c_fit)
if (do_is_fit) do_is_grid <- TRUE
fn_node <- function(h) {
  v <- fn_recentred(h)
  if (do_is_fit) return(c(v[1], c_fit(h), 1))
  if (!do_is_grid) return(c(v[1], 0, NA))
  ic <- is_fun(h)
  c(v[1], ic[1], ic[2])
}

# 外層格點：同一個眾數與 Hessian，比較好幾種格點（照 jaba 的 grid_normalize()：mvQuad 建點、去重複與零權重）
grid_specs <- strsplit(Sys.getenv("GRIDS", "product:1,sparse:3,sparse:4"), ",")[[1]]
log_ml_k1 <- -f_mode + n_h / 2 * log(2 * pi) - 0.5 * determinant(hess)$modulus
results <- list()
for (spec in grid_specs) {
  parts <- strsplit(spec, ":")[[1]]
  type <- parts[1]
  lev <- as.integer(parts[2])
  if (type == "product" && lev == 1) {
    results[[spec]] <- list(n = 1, sec = 0, log_ml = log_ml_k1, mean = h_mode, sd = sqrt(diag(cov_h)))
    say("%s: 1 node, log p(y) %.4f", spec, log_ml_k1)
    next
  }
  thegrid <- mvQuad::createNIGrid(dim = n_h, type = if (type == "product") "GHe" else "nHe", level = lev,
    ndConstruction = type)
  base_nodes <- matrix(mvQuad::getNodes(thegrid), ncol = n_h)
  base_w <- as.vector(mvQuad::getWeights(thegrid))
  mvQuad::rescale(thegrid, m = h_mode, C = Matrix::forceSymmetric(cov_h), dec.type = 2)
  nodes <- matrix(mvQuad::getNodes(thegrid), ncol = n_h)
  weights <- as.vector(mvQuad::getWeights(thegrid))
  key <- apply(round(base_nodes, 10) + 0, 1, paste, collapse = ",")
  grp <- match(key, unique(key))
  first <- !duplicated(grp)
  nodes <- nodes[first, , drop = FALSE]
  weights <- as.vector(tapply(weights, grp, sum))
  w_base <- as.vector(tapply(base_w, grp, sum))
  keep <- abs(w_base) > 1e-12 * sum(abs(w_base))
  nodes <- nodes[keep, , drop = FALSE]
  weights <- weights[keep]
  t0 <- tic()
  vals <- parallel::mclapply(seq_len(nrow(nodes)), \(r) {
    tryCatch(fn_node(nodes[r, ]), error = function(e) c(NA_real_, NA_real_, NA_real_))
  }, mc.cores = cores, mc.preschedule = TRUE)
  sec <- tic() - t0
  vm <- do.call(rbind, vals)
  for (variant in if (do_is_grid) c("laplace", "is") else "laplace") {
  logpost <- -vm[, 1] + if (variant == "is") vm[, 2] else 0
  if (variant == "is") say("  IS correction over nodes: range %.4f to %.4f, min ESS/M %.3f", min(vm[, 2], na.rm = TRUE),
    max(vm[, 2], na.rm = TRUE), min(vm[, 3], na.rm = TRUE))
  ok <- is.finite(logpost)
  lwg <- logpost[ok] + log(abs(weights[ok]))
  sg <- sign(weights[ok])
  top <- max(lwg)
  signed_sum <- sum(sg * exp(lwg - top))
  log_ml <- top + log(signed_sum)
  p <- sg * exp(lwg - top) / signed_sum
  u <- nodes[ok, , drop = FALSE]
  mu <- colSums(p * u)
  sdv <- sqrt(colSums(p * sweep(u, 2, mu)^2))
  key_r <- paste(spec, variant)
  results[[key_r]] <- list(n = nrow(nodes), sec = sec, log_ml = log_ml, mean = mu, sd = sdv,
    cancel = sum(exp(lwg - top)) / signed_sum, non_finite = sum(!ok), vm = vm, nodes = nodes, weights = weights)
  say("%s [%s]: %d nodes, %.1f s wall (%d cores), log p(y) %.4f, non-finite %d, cancel %.3f", spec, variant,
    nrow(nodes), sec, cores, log_ml, sum(!ok), results[[key_r]]$cancel)
  say("  mean %s", paste(sprintf("%.5f", mu), collapse = " "))
  say("  sd   %s", paste(sprintf("%.5f", sdv), collapse = " "))
  }
}
# 非對稱尺度的 AGHQ（E20）：沿 Σ = VΛV' 的特徵方向（Rue et al. 2009 §3.1），在 z = ±2 量 log 後驗的下降 d±，
# 兩側各配尺度 σ± = sqrt(2 / d±)（Martins et al. 2013 §3.2.1 的二段高斯：±2 SD 處下降 2）。
# 節點 u 取 Gauss–Hermite，z_j = σ±_j u_j，h = m + VΛ^{1/2} z；積分 ∫ f dh = |VΛ^{1/2}| ∫ φ(u) f(h(u)) ∏σ / φ(u) du。
# ASYM="3:3,3:5"：第一個數是一般方向的點數，第二個是偏態方向（max(σ+, σ−, 1/σ+, 1/σ−) > ASYM_TOL）的點數
asym_specs <- strsplit(Sys.getenv("ASYM", ""), ",")[[1]]
if (length(asym_specs)) {
  eg_h <- eigen(cov_h, symmetric = TRUE)
  a_mat <- eg_h$vectors %*% diag(sqrt(eg_h$values))
  t0 <- tic()
  probe <- parallel::mclapply(seq_len(2 * n_h), \(r) {
    j <- (r + 1) %/% 2
    z <- numeric(n_h)
    z[j] <- if (r %% 2 == 1) 2 else -2
    tryCatch(fn_recentred(h_mode + as.vector(a_mat %*% z))[1], error = function(e) NA_real_)
  }, mc.cores = cores)
  drop <- matrix(unlist(probe) - f_mode, 2)
  drop[!is.finite(drop)] <- 50
  sig_p <- sqrt(2 / pmax(drop[1, ], 0.02))
  sig_m <- sqrt(2 / pmax(drop[2, ], 0.02))
  say("asym probes %.1f s; sigma+ %s", tic() - t0, paste(sprintf("%.3f", sig_p), collapse = " "))
  say("                  sigma- %s", paste(sprintf("%.3f", sig_m), collapse = " "))
  say("  eigen-directions (columns, loading on h): %s", paste(apply(round(eg_h$vectors, 2), 2, \(v)
    paste0("[", paste(v, collapse = ","), "]")), collapse = " "))
  asym_tol <- as.numeric(Sys.getenv("ASYM_TOL", "1.15"))
  skewish <- pmax(sig_p, sig_m, 1 / sig_p, 1 / sig_m) > asym_tol
  log_det_a <- sum(log(sqrt(eg_h$values)))
  for (spec in asym_specs) {
    kk <- as.integer(strsplit(spec, ":")[[1]])
    k_j <- ifelse(skewish, kk[2], kk[1])
    rules <- lapply(k_j, gh_prob)
    u <- as.matrix(expand.grid(lapply(rules, \(r) r$x)))
    lwu <- rowSums(log(as.matrix(expand.grid(lapply(rules, \(r) r$w)))))
    sg_u <- sapply(seq_len(n_h), \(j) ifelse(u[, j] >= 0, sig_p[j], sig_m[j]))
    sg_u <- matrix(sg_u, ncol = n_h)
    z <- u * sg_u
    nodes <- sweep(z %*% t(a_mat), 2, h_mode, "+")
    t0 <- tic()
    vals <- parallel::mclapply(seq_len(nrow(nodes)), \(r) {
      tryCatch(fn_node(nodes[r, ]), error = function(e) c(NA_real_, NA_real_, NA_real_))
    }, mc.cores = cores, mc.preschedule = TRUE)
    sec <- tic() - t0
    vm <- do.call(rbind, vals)
    for (variant in if (do_is_grid) c("laplace", "is") else "laplace") {
      logpost <- -vm[, 1] + if (variant == "is") vm[, 2] else 0
      lt <- logpost + lwu + rowSums(log(sg_u)) + rowSums(u^2) / 2
      ok <- is.finite(lt)
      top <- max(lt[ok])
      p <- exp(lt[ok] - top)
      log_ml <- top + log(sum(p)) + n_h / 2 * log(2 * pi) + log_det_a
      p <- p / sum(p)
      hh <- nodes[ok, , drop = FALSE]
      mu <- colSums(p * hh)
      sdv <- sqrt(colSums(p * sweep(hh, 2, mu)^2))
      key_r <- paste0("asym:", spec, " ", variant)
      results[[key_r]] <- list(n = nrow(nodes), sec = sec, log_ml = log_ml, mean = mu, sd = sdv, non_finite = sum(!ok),
        vm = vm, nodes = nodes, sig_p = sig_p, sig_m = sig_m, k_j = k_j)
      say("asym %s (k per direction %s) [%s]: %d nodes, %.1f s wall, log p(y) %.4f, non-finite %d", spec,
        paste(k_j, collapse = ""), variant, nrow(nodes), sec, log_ml, sum(!ok))
      say("  mean %s", paste(sprintf("%.5f", mu), collapse = " "))
      say("  sd   %s", paste(sprintf("%.5f", sdv), collapse = " "))
    }
  }
}
# 拆塊（E27，Gibbs 式的分工）：偏態方向（skewish，見上面的探測）放密的格點，其他方向用高斯處理。
# 在特徵座標 z 裡，高斯近似下各方向彼此獨立；容易的方向取條件平均 z_E = 0（一點），它的變異數 1 用解析式加回。
# 難的方向沿軸探索：步長 SPLIT_STEP × σ±，直到 log 密度降超過 SPLIT_DROP，再取等距格點（梯形，每維 SPLIT 點）
n_split <- as.integer(Sys.getenv("SPLIT", "0"))
if (n_split > 0 && exists("sig_p") && any(skewish)) {
  drop_max <- as.numeric(Sys.getenv("SPLIT_DROP", "12"))
  step_k <- as.numeric(Sys.getenv("SPLIT_STEP", "0.75"))
  hard <- which(skewish)
  t0 <- tic()
  # 沿每個難方向的兩側探索（各最多 16 步），找出 log 密度降到 drop_max 的範圍
  rng <- sapply(hard, \(j) {
    ends <- c(-1, 1)
    sapply(ends, \(sgn) {
      sg <- if (sgn > 0) sig_p[j] else sig_m[j]
      steps <- seq_len(16) * step_k * sg
      fz <- unlist(parallel::mclapply(steps, \(s) {
        z <- numeric(n_h)
        z[j] <- sgn * s
        tryCatch(fn_recentred(h_mode + as.vector(a_mat %*% z))[1], error = function(e) NA_real_)
      }, mc.cores = cores))
      dr <- fz - f_mode
      hit <- which(!is.finite(dr) | dr > drop_max)
      last <- if (length(hit)) max(1, hit[1] - 1) else length(steps)
      sgn * steps[min(length(steps), last + 1)]
    })
  })
  sec_probe <- tic() - t0
  axes <- lapply(seq_along(hard), \(m) seq(rng[1, m], rng[2, m], length.out = n_split))
  zh <- as.matrix(expand.grid(axes))
  z <- matrix(0, nrow(zh), n_h)
  z[, hard] <- zh
  nodes <- sweep(z %*% t(a_mat), 2, h_mode, "+")
  t0 <- tic()
  vals <- parallel::mclapply(seq_len(nrow(nodes)), \(r) {
    tryCatch(fn_node(nodes[r, ]), error = function(e) c(NA_real_, NA_real_, NA_real_))
  }, mc.cores = cores, mc.preschedule = TRUE)
  sec <- tic() - t0
  vm <- do.call(rbind, vals)
  easy <- setdiff(seq_len(n_h), hard)
  a_e <- a_mat[, easy, drop = FALSE]
  var_easy <- a_e %*% t(a_e)
  # E27b：容易方向的條件 Laplace。粗格點（每個難方向 SPLIT_COARSE 點）上，每個容易方向 j 在 z_j = 0、±1 各算一次，
  # 得斜率 g_j 與曲率 c_j（彼此獨立的二次近似）。g、log c 對 z_H 配二次多項式，套到細格點：
  # log ∫ exp(−f) dz_E ≈ −f(z_H, 0) + Σ_j [g_j² / (2 c_j) + ½ log(2π / c_j)]，z_E | z_H ~ N(−g / c, 1 / c)
  n_coarse <- as.integer(Sys.getenv("SPLIT_COARSE", "0"))
  cond <- NULL
  if (n_coarse > 0) {
    t1 <- tic()
    axes_c <- lapply(seq_along(hard), \(m) seq(rng[1, m], rng[2, m], length.out = n_coarse))
    zc <- as.matrix(expand.grid(axes_c))
    pts <- do.call(rbind, lapply(seq_len(nrow(zc)), \(r) {
      base <- numeric(n_h)
      base[hard] <- zc[r, ]
      rows <- list(base)
      for (j in easy) {
        e <- numeric(n_h)
        e[j] <- 1
        rows <- c(rows, list(base + e, base - e))
      }
      do.call(rbind, rows)
    }))
    fc <- unlist(parallel::mclapply(seq_len(nrow(pts)), \(r) {
      tryCatch(fn_node(h_mode + as.vector(a_mat %*% pts[r, ]))[1], error = function(e) NA_real_)
    }, mc.cores = cores, mc.preschedule = TRUE))
    per <- 1 + 2 * length(easy)
    fm <- matrix(fc, per)
    g_c <- sapply(seq_along(easy), \(m) (fm[2 * m, ] - fm[2 * m + 1, ]) / 2)
    c_c <- sapply(seq_along(easy), \(m) fm[2 * m, ] - 2 * fm[1, ] + fm[2 * m + 1, ])
    g_c <- matrix(g_c, nrow(zc))
    c_c <- matrix(pmax(c_c, 0.05), nrow(zc))
    design <- function(zz) cbind(1, zz, zz^2, if (ncol(zz) > 1) zz[, 1] * zz[, 2])
    ok_c <- is.finite(rowSums(g_c)) & is.finite(rowSums(c_c))
    xc <- design(zc[ok_c, , drop = FALSE])
    coef_g <- qr.solve(xc, g_c[ok_c, , drop = FALSE])
    coef_c <- qr.solve(xc, log(c_c[ok_c, , drop = FALSE]))
    xf <- design(zh)
    g_f <- xf %*% coef_g
    c_f <- exp(xf %*% coef_c)
    cond <- list(g = g_f, c = c_f, sec = tic() - t1, n = nrow(pts))
    say("split conditional fit: %d coarse evaluations, %.1f s; curvature range %s", nrow(pts), cond$sec,
      paste(sprintf("%.2f-%.2f", apply(c_c, 2, min), apply(c_c, 2, max)), collapse = " "))
  }
  for (variant in if (do_is_grid) c("laplace", "is") else "laplace") {
    logpost <- -vm[, 1] + if (variant == "is") vm[, 2] else 0
    if (!is.null(cond)) {
      logpost <- logpost + rowSums(cond$g^2 / (2 * cond$c) + 0.5 * log(1 / cond$c))
    }
    ok <- is.finite(logpost)
    top <- max(logpost[ok])
    p <- exp(logpost[ok] - top)
    cell <- prod(sapply(axes, \(a) diff(a[1:2])))
    log_ml <- top + log(sum(p) * cell) + length(easy) / 2 * log(2 * pi) + log_det_a
    p <- p / sum(p)
    hh <- nodes[ok, , drop = FALSE]
    if (!is.null(cond)) {
      # 條件平均 z_E = −g / c 移動節點；條件變異 1 / c 逐點加回
      ze <- -cond$g[ok, , drop = FALSE] / cond$c[ok, , drop = FALSE]
      hh <- hh + ze %*% t(a_e)
      var_e <- Reduce(`+`, lapply(seq_along(easy), \(m) sum(p / cond$c[ok, m]) * tcrossprod(a_e[, m])))
    } else {
      var_e <- var_easy
    }
    mu <- colSums(p * hh)
    cov_hard <- crossprod(sqrt(p) * sweep(hh, 2, mu))
    sdv <- sqrt(diag(cov_hard + var_e))
    edge <- c(sum(p[zh[ok, 1] == rng[1, 1] | zh[ok, 1] == rng[2, 1]]))
    results[["split laplace"]] <- list(n = nrow(nodes), sec = sec + sec_probe, mean = mu, sd = sdv, log_ml = log_ml,
      vm = vm, nodes = nodes, rng = rng, hard = hard)
    say("split [%s] (hard directions %s, %d points each): %d nodes, probe %.1f s, grid %.1f s, log p(y) %.4f, non-finite %d, edge mass %.2g",
      variant, paste(hard, collapse = ","), n_split, nrow(nodes), sec_probe, sec, log_ml, sum(!ok), edge)
    say("  range (z) %s", paste(sprintf("[%.2f, %.2f]", rng[1, ], rng[2, ]), collapse = " "))
    say("  mean %s", paste(sprintf("%.5f", mu), collapse = " "))
    say("  sd   %s", paste(sprintf("%.5f", sdv), collapse = " "))
  }
}
# 拆塊，原座標版（E27c）：難的一塊是 log σ（is_sd_h），放密的乘積格點（梯形）；容易的一塊（平均）給定 σ 用條件高斯：
# 條件平均 m_E + Σ_EH Σ_HH⁻¹ (h_H − m_H)，條件共變異 S_E = (Q_EE)⁻¹（Q = 眾數的 Hessian）。每個格點一次求值。
# SPLITO_COARSE > 0 時，沿 S_E 的特徵方向在粗格點上量 ±1 的曲率與斜率，修正容易方向的條件平均與變異（截在 0.25 到 4）
n_splito <- as.integer(Sys.getenv("SPLITO", "0"))
if (n_splito > 0) {
  drop_max <- as.numeric(Sys.getenv("SPLIT_DROP", "12"))
  hard <- which(is_sd_h)
  easy <- which(!is_sd_h)
  reg <- cov_h[easy, hard, drop = FALSE] %*% solve(cov_h[hard, hard, drop = FALSE])
  s_e <- solve(hess[easy, easy, drop = FALSE])
  eg_e <- eigen(s_e, symmetric = TRUE)
  b_e <- eg_e$vectors %*% diag(sqrt(eg_e$values), length(easy))
  log_det_e <- 0.5 * sum(log(eg_e$values))
  node_of <- function(dh, ze = NULL) {
    h <- h_mode
    h[hard] <- h_mode[hard] + dh
    h[easy] <- h_mode[easy] + as.vector(reg %*% dh) + if (is.null(ze)) 0 else as.vector(b_e %*% ze)
    h
  }
  t0 <- tic()
  rng <- sapply(seq_along(hard), \(m) {
    sapply(c(-1, 1), \(sgn) {
      steps <- seq_len(16) * 0.75 * sd_h[hard[m]]
      fz <- unlist(parallel::mclapply(steps, \(s) {
        dh <- numeric(length(hard))
        dh[m] <- sgn * s
        tryCatch(fn_recentred(node_of(dh))[1], error = function(e) NA_real_)
      }, mc.cores = cores))
      dr <- fz - f_mode
      hit <- which(!is.finite(dr) | dr > drop_max)
      last <- if (length(hit)) max(1, hit[1] - 1) else length(steps)
      sgn * steps[min(length(steps), last + 1)]
    })
  })
  sec_probe <- tic() - t0
  axes <- lapply(seq_along(hard), \(m) seq(rng[1, m], rng[2, m], length.out = n_splito))
  dh_grid <- as.matrix(expand.grid(axes))
  n_coarse <- as.integer(Sys.getenv("SPLITO_COARSE", "0"))
  cond <- NULL
  if (n_coarse > 0) {
    t1 <- tic()
    axes_c <- lapply(seq_along(hard), \(m) seq(rng[1, m], rng[2, m], length.out = n_coarse))
    dc <- as.matrix(expand.grid(axes_c))
    ne <- length(easy)
    pts <- do.call(rbind, lapply(seq_len(nrow(dc)), \(r) {
      rows <- list(node_of(dc[r, ]))
      for (j in seq_len(ne)) {
        e <- numeric(ne)
        e[j] <- 1
        rows <- c(rows, list(node_of(dc[r, ], e), node_of(dc[r, ], -e)))
      }
      do.call(rbind, rows)
    }))
    fc <- unlist(parallel::mclapply(seq_len(nrow(pts)), \(r) {
      tryCatch(fn_node(pts[r, ])[1], error = function(e) NA_real_)
    }, mc.cores = cores, mc.preschedule = TRUE))
    fm <- matrix(fc, 1 + 2 * ne)
    g_c <- matrix(sapply(seq_len(ne), \(j) (fm[2 * j, ] - fm[2 * j + 1, ]) / 2), nrow(dc))
    c_c <- matrix(sapply(seq_len(ne), \(j) fm[2 * j, ] - 2 * fm[1, ] + fm[2 * j + 1, ]), nrow(dc))
    c_c <- pmin(pmax(c_c, 0.25), 4)
    design <- function(zz) cbind(1, zz, zz^2, if (ncol(zz) > 1) zz[, 1] * zz[, 2])
    ok_c <- is.finite(rowSums(g_c)) & is.finite(rowSums(c_c))
    xc <- design(dc[ok_c, , drop = FALSE])
    coef_g <- qr.solve(xc, g_c[ok_c, , drop = FALSE])
    coef_c <- qr.solve(xc, log(c_c[ok_c, , drop = FALSE]))
    xf <- design(dh_grid)
    cond <- list(g = xf %*% coef_g, c = pmin(pmax(exp(xf %*% coef_c), 0.25), 4))
    say("splito conditional fit: %d evaluations, %.1f s; curvature range %s", nrow(pts), tic() - t1,
      paste(sprintf("%.2f-%.2f", apply(c_c, 2, min), apply(c_c, 2, max)), collapse = " "))
  }
  nodes <- t(apply(dh_grid, 1, \(dh) node_of(dh)))
  if (!is.null(cond)) {
    # 先把容易方向移到條件眾數，再求值（f 在那裡的值已含二次修正的主要部分）
    ze_shift <- -cond$g / cond$c
    nodes <- t(sapply(seq_len(nrow(dh_grid)), \(r) node_of(dh_grid[r, ], ze_shift[r, ])))
  }
  t0 <- tic()
  vals <- parallel::mclapply(seq_len(nrow(nodes)), \(r) {
    tryCatch(fn_node(nodes[r, ]), error = function(e) c(NA_real_, NA_real_, NA_real_))
  }, mc.cores = cores, mc.preschedule = TRUE)
  sec <- tic() - t0
  vm <- do.call(rbind, vals)
  for (variant in if (do_is_grid) c("laplace", "is") else "laplace") {
    logpost <- -vm[, 1] + if (variant == "is") vm[, 2] else 0
    if (!is.null(cond)) logpost <- logpost + rowSums(0.5 * log(1 / cond$c))
    ok <- is.finite(logpost)
    top <- max(logpost[ok])
    p <- exp(logpost[ok] - top)
    cell <- prod(sapply(axes, \(a) diff(a[1:2])))
    log_ml <- top + log(sum(p) * cell) + length(easy) / 2 * log(2 * pi) + log_det_e
    p <- p / sum(p)
    hh <- nodes[ok, , drop = FALSE]
    mu <- colSums(p * hh)
    cov_g <- crossprod(sqrt(p) * sweep(hh, 2, mu))
    var_e <- matrix(0, n_h, n_h)
    if (is.null(cond)) {
      var_e[easy, easy] <- s_e
    } else {
      for (j in seq_along(easy)) {
        bj <- numeric(n_h)
        bj[easy] <- b_e[, j]
        var_e <- var_e + sum(p / cond$c[ok, j]) * tcrossprod(bj)
      }
    }
    sdv <- sqrt(diag(cov_g + var_e))
    edge_rows <- dh_grid[ok, 1] %in% range(axes[[1]]) | dh_grid[ok, ncol(dh_grid)] %in% range(axes[[ncol(dh_grid)]])
    results[[paste("splito", variant)]] <- list(n = nrow(nodes), sec = sec + sec_probe, mean = mu, sd = sdv,
      log_ml = log_ml, vm = vm, nodes = nodes, rng = rng)
    say("splito [%s] (log sigma on a %d x %d grid): probe %.1f s, grid %.1f s, log p(y) %.4f, non-finite %d, edge mass %.2g",
      variant, n_splito, n_splito, sec_probe, sec, log_ml, sum(!ok), sum(p[edge_rows]))
    say("  range (h - mode) %s", paste(sprintf("[%.2f, %.2f]", rng[1, ], rng[2, ]), collapse = " "))
    say("  mean %s", paste(sprintf("%.5f", mu), collapse = " "))
    say("  sd   %s", paste(sprintf("%.5f", sdv), collapse = " "))
  }
}
# 拆塊加條件最佳化（E33）：E27c 的條件平均用全域迴歸線性外推，平均參數隨 σ 非線性移動時偏掉（h1 偏 0.3 SD）。
# 改成在粗格點（每個難方向 SPLITO_OPT 點）上真的解容易方向的條件眾數：白化座標 ze（S_E = Q_EE⁻¹ 的平方根），
# Hessian 約為 I，用固定 Hessian 的 Newton（chord；Lange 定理 15.3.1）加中央差分梯度，再在條件眾數量完整的
# 條件 Hessian（中央差分）。條件眾數、log det 與條件共變異用二次曲面內插到細格點；細格點在內插的條件眾數求值，
# log 後驗加 −½ log det（容易方向的 Laplace；Tierney & Kadane 1986），平均與變異用全變異公式
n_opt <- as.integer(Sys.getenv("SPLITO_OPT", "0"))
if (n_splito > 0 && n_opt > 0) {
  ne <- length(easy)
  fd <- as.numeric(Sys.getenv("SPLITO_FD", "0.25"))
  f_at <- function(dh, ze) tryCatch(fn_node(node_of(dh, ze))[1], error = function(e) NA_real_)
  grad_fd <- function(dh, ze) {
    sapply(seq_len(ne), \(j) {
      e <- numeric(ne)
      e[j] <- fd
      (f_at(dh, ze + e) - f_at(dh, ze - e)) / (2 * fd)
    })
  }
  hess_fd <- function(dh, ze, f0) {
    hm <- matrix(0, ne, ne)
    for (j in seq_len(ne)) {
      ej <- numeric(ne)
      ej[j] <- fd
      hm[j, j] <- (f_at(dh, ze + ej) - 2 * f0 + f_at(dh, ze - ej)) / fd^2
      for (l in seq_len(j - 1)) {
        el <- numeric(ne)
        el[l] <- fd
        hm[j, l] <- (f_at(dh, ze + ej + el) - f_at(dh, ze + ej - el) - f_at(dh, ze - ej + el) +
          f_at(dh, ze - ej - el)) / (4 * fd^2)
        hm[l, j] <- hm[j, l]
      }
    }
    hm
  }
  cond_opt <- function(dh) {
    ze <- numeric(ne)
    n_step <- 0
    for (it in seq_len(8)) {
      g <- grad_fd(dh, ze)
      if (!all(is.finite(g))) return(NULL)
      n_step <- it
      if (max(abs(g)) < 1e-3) break
      ze <- ze - g
    }
    f0 <- f_at(dh, ze)
    hm <- hess_fd(dh, ze, f0)
    ev <- eigen(hm, symmetric = TRUE, only.values = TRUE)$values
    if (!is.finite(f0) || any(!is.finite(ev)) || min(ev) <= 0) return(NULL)
    list(ze = ze, f = f0, h = hm, steps = n_step)
  }
  t1 <- tic()
  axes_c <- lapply(seq_along(hard), \(m) seq(rng[1, m], rng[2, m], length.out = n_opt))
  dc <- as.matrix(expand.grid(axes_c))
  co <- parallel::mclapply(seq_len(nrow(dc)), \(r) cond_opt(dc[r, ]), mc.cores = cores, mc.preschedule = FALSE)
  ok_c <- !vapply(co, is.null, logical(1))
  sec_opt <- tic() - t1
  say("splito-opt: %d coarse points (%d failed), %.1f s; chord steps %s", nrow(dc), sum(!ok_c), sec_opt,
    paste(range(sapply(co[ok_c], \(x) x$steps)), collapse = "-"))
  ze_c <- do.call(rbind, lapply(co[ok_c], \(x) x$ze))
  ld_c <- sapply(co[ok_c], \(x) as.numeric(determinant(x$h)$modulus))
  hinv_c <- do.call(rbind, lapply(co[ok_c], \(x) as.vector(solve(x$h))))
  say("  conditional mode shift (whitened) range %s", paste(sprintf("[%.2f, %.2f]", apply(ze_c, 2, min),
    apply(ze_c, 2, max)), collapse = " "))
  say("  log det range [%.2f, %.2f]", min(ld_c), max(ld_c))
  design <- function(zz) cbind(1, zz, zz^2, if (ncol(zz) > 1) zz[, 1] * zz[, 2])
  xc <- design(dc[ok_c, , drop = FALSE])
  xf <- design(dh_grid)
  ze_f <- xf %*% qr.solve(xc, ze_c)
  ld_f <- as.vector(xf %*% qr.solve(xc, ld_c))
  hinv_f <- xf %*% qr.solve(xc, hinv_c)
  nodes_o <- t(sapply(seq_len(nrow(dh_grid)), \(r) node_of(dh_grid[r, ], ze_f[r, ])))
  t0 <- tic()
  fo <- unlist(parallel::mclapply(seq_len(nrow(nodes_o)), \(r) {
    tryCatch(fn_node(nodes_o[r, ])[1], error = function(e) NA_real_)
  }, mc.cores = cores, mc.preschedule = TRUE))
  sec <- tic() - t0
  logpost <- -fo - 0.5 * ld_f
  ok <- is.finite(logpost)
  top <- max(logpost[ok])
  p <- exp(logpost[ok] - top)
  cell <- prod(sapply(axes, \(a) diff(a[1:2])))
  log_ml <- top + log(sum(p) * cell) + ne / 2 * log(2 * pi) + log_det_e
  p <- p / sum(p)
  hh <- nodes_o[ok, , drop = FALSE]
  mu <- colSums(p * hh)
  cov_g <- crossprod(sqrt(p) * sweep(hh, 2, mu))
  hinv_mean <- matrix(colSums(p * hinv_f[ok, , drop = FALSE]), ne)
  var_e <- matrix(0, n_h, n_h)
  var_e[easy, easy] <- b_e %*% hinv_mean %*% t(b_e)
  sdv <- sqrt(diag(cov_g + var_e))
  results[["splito opt"]] <- list(n = nrow(nodes_o) + nrow(dc), sec = sec + sec_opt + sec_probe, mean = mu,
    sd = sdv, log_ml = log_ml)
  say("splito-opt (log sigma on a %d x %d grid, conditional modes on %d x %d): probe %.1f s, opt %.1f s, grid %.1f s, log p(y) %.4f, non-finite %d",
    n_splito, n_splito, n_opt, n_opt, sec_probe, sec_opt, sec, log_ml, sum(!ok))
  say("  mean %s", paste(sprintf("%.5f", mu), collapse = " "))
  say("  sd   %s", paste(sprintf("%.5f", sdv), collapse = " "))
}
# 外層重要性抽樣（E22）：提議分配沿特徵方向是二段 Student-t（尺度 σ± 乘 OIS_INFL，自由度 OIS_DF），
# 由 E20 的探測得到 σ±（Berild et al. 2022 的 IS-INLA 想法；診斷用 PSIS 的 Pareto k，Vehtari et al. 2024）
n_ois <- as.integer(Sys.getenv("OIS", "0"))
if (n_ois > 0 && exists("sig_p")) {
  # 多輪時照 AMIS（Cornuet et al. 2012；Berild et al. 2022 的 AMIS-INLA）：每輪用到目前為止的加權抽樣，
  # 沿每個特徵方向重估兩側的尺度（加權的單側均方根），再抽一輪。
  # 所有抽樣的權重都用混合密度 Σ_r (n_r / N) q_r（deterministic mixture），所以前幾輪的抽樣也一起用
  nu <- as.numeric(Sys.getenv("OIS_DF", "4"))
  infl <- as.numeric(Sys.getenv("OIS_INFL", "1.2"))
  n_round <- as.integer(Sys.getenv("OIS_ROUNDS", "1"))
  ainfl <- as.numeric(Sys.getenv("OIS_AINFL", "1"))
  set.seed(as.integer(Sys.getenv("OIS_SEED", "11")))
  draw_tp <- function(m, sp, sm) {
    side_neg <- matrix(runif(m * n_h) < rep(sm / (sp + sm), each = m), m)
    tt <- abs(matrix(rt(m * n_h, nu), m))
    sc <- ifelse(side_neg, rep(sm, each = m), rep(sp, each = m))
    ifelse(side_neg, -1, 1) * tt * sc
  }
  # 二段 t 的密度：2 / (σ+ + σ−) · t_ν(z / σ±)
  log_tp <- function(z, sp, sm) {
    m <- nrow(z)
    sc <- ifelse(z < 0, rep(sm, each = m), rep(sp, each = m))
    rowSums(log(2) - log(rep(sp + sm, each = m)) + dt(z / sc, nu, log = TRUE))
  }
  props <- list(list(sp = sig_p * infl, sm = sig_m * infl))
  z_all <- NULL
  vm <- NULL
  sec <- 0
  variants <- if (do_is_grid) c("laplace", "is") else "laplace"
  for (rnd in seq_len(n_round)) {
    pr <- props[[rnd]]
    z_new <- draw_tp(n_ois, pr$sp, pr$sm)
    nodes_new <- sweep(z_new %*% t(a_mat), 2, h_mode, "+")
    t0 <- tic()
    vals <- parallel::mclapply(seq_len(n_ois), \(r) {
      tryCatch(fn_node(nodes_new[r, ]), error = function(e) c(NA_real_, NA_real_, NA_real_))
    }, mc.cores = cores, mc.preschedule = TRUE)
    sec <- sec + tic() - t0
    z_all <- rbind(z_all, z_new)
    vm <- rbind(vm, do.call(rbind, vals))
    nodes <- sweep(z_all %*% t(a_mat), 2, h_mode, "+")
    lq_each <- sapply(props, \(pp) log_tp(z_all, pp$sp, pp$sm))
    lq_each <- matrix(lq_each, nrow(z_all))
    mx_q <- apply(lq_each, 1, max)
    log_q <- mx_q + log(rowMeans(exp(lq_each - mx_q)))
    for (variant in variants) {
      logpost <- -vm[, 1] + if (variant == "is") vm[, 2] else 0
      lr <- logpost - log_q
      ok <- is.finite(lr)
      ps <- loo::psis(lr[ok], r_eff = 1)
      wts <- as.vector(exp(ps$log_weights - max(ps$log_weights)))
      wts <- wts / sum(wts)
      hh <- nodes[ok, , drop = FALSE]
      mu <- colSums(wts * hh)
      sdv <- sqrt(colSums(wts * sweep(hh, 2, mu)^2))
      wr <- exp(lr[ok] - max(lr[ok]))
      ess <- sum(wr)^2 / sum(wr^2)
      log_ml <- max(lr[ok]) + log(mean(wr)) + log_det_a
      results[[paste("ois", variant)]] <- list(n = nrow(z_all), sec = sec, mean = mu, sd = sdv,
        khat = ps$diagnostics$pareto_k, ess = ess, log_ml = log_ml, vm = vm, nodes = nodes, log_q = log_q,
        props = props, n_bad = sum(!ok))
      say("outer IS [%s] round %d (two-piece t, df %g): %d draws, %.1f s wall, ESS %.0f, Pareto k %.3f, log p(y) %.4f, non-finite %d",
        variant, rnd, nu, nrow(z_all), sec, ess, ps$diagnostics$pareto_k, log_ml, sum(!ok))
      say("  mean %s", paste(sprintf("%.5f", mu), collapse = " "))
      say("  sd   %s", paste(sprintf("%.5f", sdv), collapse = " "))
    }
    if (rnd < n_round) {
      # 下一輪的尺度：用 Laplace 版的平滑權重，沿每個方向算兩側的加權均方根
      lr <- -vm[, 1] - log_q
      ok <- is.finite(lr)
      lw_l <- as.vector(loo::psis(lr[ok], r_eff = 1)$log_weights)
      w_l <- exp(lw_l - max(lw_l))
      zz <- z_all[ok, , drop = FALSE]
      side_rms <- function(pos) {
        sapply(seq_len(n_h), \(j) {
          s <- if (pos) zz[, j] > 0 else zz[, j] < 0
          sqrt(sum(w_l[s] * zz[s, j]^2) / sum(w_l[s]))
        })
      }
      new_sp <- side_rms(TRUE) * ainfl
      new_sm <- side_rms(FALSE) * ainfl
      props[[rnd + 1]] <- list(sp = new_sp, sm = new_sm)
      say("  AMIS next scales  sigma+ %s", paste(sprintf("%.3f", new_sp), collapse = " "))
      say("                    sigma- %s", paste(sprintf("%.3f", new_sm), collapse = " "))
    }
  }
}
t_total <- tic() - t_start
say("total wall %.1f s (mode stage + Hessian + all grids)", t_total)
saveRDS(list(h_mode = h_mode, hess = hess, psi_mode = psi_mode, results = results, q = q, n = n, n_item = n_item,
  true_sa = true_sa, true_sb = true_sb), file.path(proto_dir, "el7", sprintf("elgm7_%s.rds", out_tag)))

if (do_check) {
  # 小例：在幾個節點，用相同的重新放點，把節點與權重當資料給 TMB 的 Laplace，比較函數值
  cat_row4 <- lapply(seq_len(n_item), \(i) (rep(y_wide[, i], q) - 1) * nq + seq_len(nq))
  f_lp_const <- function(x) {
    a <- exp(x[1:3])
    b <- x[4:6]
    c1 <- a[1] * (th - b[1])
    c2 <- c1 + a[2] * (th - b[2])
    c3 <- c2 + a[3] * (th - b[3])
    lse <- log(1 + exp(c1) + exp(c2) + exp(c3))
    c(-lse, c1 - lse, c2 - lse, c3 - lse)
  }
  nll_tmb <- function(p) {
    getAll(p)
    ell <- lw
    for (i in seq_len(n_item)) ell <- ell + f_lp_const(psi[idx_i[[i]]])[cat_row4[[i]]]
    lm <- matrix(ell, n, q)
    m_p <- log(rowSums(exp(lm)))
    nlp <- -sum(dnorm(psi[is_la], h[1], exp(h[2]), log = TRUE)) -
      sum(dnorm(psi[!is_la], h[2 + step_of[!is_la]], exp(h[6]), log = TRUE))
    -sum(m_p) + nlp
  }
  memo$psi <- psi_mode
  set_nodes(ctr_mode, theta_modes(psi_mode, ctr_mode)$scl)
  st_c <- inner(h_mode + 0.05)
  w_c <- solve(st_c$h)
  obj_g <- MakeADFun(nll_tmb, list(psi = st_c$psi, h = h_mode + 0.05), random = "psi", silent = TRUE)
  g_t <- as.vector(obj_g$gr(h_mode + 0.05))
  memo$phi <- NULL
  g_s <- lap_gr(h_mode + 0.05)
  say("gradient vs TMB: max diff %.2e (max |g| %.2e)", max(abs(g_s - g_t)), max(abs(g_t)))
  u_chk <- rbind(h_mode + 0.1, h_mode - 0.2)
  for (r in 1:2) {
    v_s <- fn_recentred(u_chk[r, ])[1]
    obj <- MakeADFun(nll_tmb, list(psi = memo$psi, h = u_chk[r, ]), random = "psi", silent = TRUE)
    v_t <- obj$fn(u_chk[r, ]) + hyper_nlp(u_chk[r, ])
    say("node %d: struct %.8f  TMB %.8f  diff %.2e", r, v_s, v_t, v_s - v_t)
  }
}
say("done, peak %.0f MB", peak_mb())
