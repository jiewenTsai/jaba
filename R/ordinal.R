# 多類別題目：次序反應（GRM 的累積 logit／probit）、部分給分（PCM、GPCM、TPPCM）、
# 名目反應（NRM，categorical(logit = ...)）。
#
# jaba.ir 的 IR：
# - dordlogit(eta, cut)、dordprobit(eta, cut)：類別 1..K，P(y <= k) = F(cut[k] - eta)
# - dpcm(eta, cut, disc)：log P(y = k) ∝ sum_{h < k} disc * (eta - cut[h])
# - dtppcm(eta, cut, disc)：同上，disc 每個步驟一個（disc[h]）
# - dcatlogit(z)：log P(y = k) = z[k] - logsumexp(z)
# cut、disc、z 每一列是一個向量，整欄求值得到 n_rows × L 的矩陣。
# 這些宣告的族是 general：讀到它們的參數在 Gibbs 用 MH，在 ECM 用數值牛頓的 CM 步。

ordinal_dists <- c("dordlogit", "dordprobit", "dpcm", "dtppcm")

is_ordinal_dist <- function(dist) dist %in% ordinal_dists

# 宣告 k 的式子整欄求值，每一列一個長度 L 的向量：回傳 n_rows × L。
# 向量化求值不成功時逐列求值（慢，但一定對）
eval_decl_mat <- function(cm, k, expr, values) {
  d <- cm$ir$decls[[k]]
  n <- d$n_rows
  out <- tryCatch(eval_rows(cm, k, expr, values, vector_eval(cm, k, expr)), error = function(e) NULL)
  if (!is.null(out)) {
    if (is.matrix(out) && nrow(out) == n) return(dbl(if (is.null(dimnames(out))) out else unname(out)))
    out <- as.numeric(out)
    if (!any(all.vars(expr) %in% d$index_names)) return(matrix(out, n, length(out), byrow = TRUE))
    if (length(out) == n) return(matrix(out, n, 1))
  }
  eval_rows_vec(cm, k, expr, values)
}

# 次序與部分給分宣告每一列的類別對數機率（n_rows × K）
ordinal_logp <- function(dist, eta, cut, disc = 1) {
  n <- length(eta)
  L <- ncol(cut)
  if (dist %in% c("dpcm", "dtppcm")) {
    disc <- matrix(disc, n, L)
    steps <- disc * (eta - cut)
    lp <- cbind(0, steps)
    if (L > 1) for (h in 2:L) lp[, h + 1] <- lp[, h] + steps[, h]
    m <- apply(lp, 1, max)
    return(lp - (m + log(rowSums(exp(lp - m)))))
  }
  # 累積模型：P(y = k) = F(c_k - eta) - F(c_{k-1} - eta)。上尾用 1 - F 的形式，數值較穩
  z <- cut - eta
  lower <- if (dist == "dordlogit") \(q) stats::plogis(q, log.p = TRUE) else \(q) stats::pnorm(q, log.p = TRUE)
  upper <- if (dist == "dordlogit") \(q) stats::plogis(q, lower.tail = FALSE, log.p = TRUE) else
    \(q) stats::pnorm(q, lower.tail = FALSE, log.p = TRUE)
  lp <- matrix(0, n, L + 1)
  lp[, 1] <- lower(z[, 1])
  lp[, L + 1] <- upper(z[, L])
  if (L > 1) for (h in 2:L) {
    a <- z[, h - 1]
    b <- z[, h]
    # log(F(b) - F(a))，a < b：兩端都在右尾時用上尾機率相減
    right <- a > 0
    out <- numeric(n)
    out[!right] <- lower(b[!right]) + log1p(-exp(lower(a[!right]) - lower(b[!right])))
    out[right] <- upper(a[right]) + log1p(-exp(upper(b[right]) - upper(a[right])))
    out[!(b > a)] <- -Inf
    lp[, h] <- out
  }
  lp
}

ordinal_args <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  a <- jaba.ir::ir_dist_args(d)
  list(
    eta = eval_decl(cm, k, a$eta, values),
    cut = eval_decl_mat(cm, k, a$cut, values),
    disc = if (is.null(a$disc)) 1 else eval_decl_mat(cm, k, a$disc, values)
  )
}

pick_category <- function(lp, x) {
  ok <- !is.na(x) & x >= 1 & x <= ncol(lp) & x == round(x)
  out <- rep(-Inf, nrow(lp))
  out[ok] <- lp[cbind(which(ok), x[ok])]
  out
}

ordinal_type <- function(dist) c(dpcm = 0L, dtppcm = 0L, dordlogit = 1L, dordprobit = 2L)[[dist]]

# 被選到那一類的對數機率（C++，不必算整個類別矩陣）
ordinal_chosen <- function(dist, eta, cut, disc, x) {
  .ordinal_loglik_nodes(ordinal_type(dist), dbl(as.matrix(eta)), dbl(cut), dbl(as.matrix(disc)), dbl(x))
}

ordinal_decl_loglik <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  a <- ordinal_args(cm, k, values)
  .ordinal_loglik(ordinal_type(d$dist), dbl(a$eta), dbl(a$cut), dbl(as.matrix(a$disc)), dbl(decl_target(cm, k, values)))
}

ordinal_decl_simulate <- function(cm, k, values) {
  d <- cm$ir$decls[[k]]
  a <- ordinal_args(cm, k, values)
  draw_rows_cat(ordinal_logp(d$dist, a$eta, a$cut, a$disc))
}

# ECM：所有節點上的對數概似（n_rows × Q）。cut、disc 不讀積分變數（不讀時節點間相同）
ordinal_loglik_nodes <- function(cm, setup, k, values, stacked) {
  d <- cm$ir$decls[[k]]
  a <- jaba.ir::ir_dist_args(d)
  vars <- names(stacked)
  if (any(all.vars(c(a$cut, a$disc)) %in% vars)) return(NULL)
  eta <- eval_decl_nodes(cm, setup, k, a$eta, values, stacked)
  if (is.null(eta)) return(NULL)
  cut <- eval_decl_mat(cm, k, a$cut, values)
  disc <- if (is.null(a$disc)) 1 else eval_decl_mat(cm, k, a$disc, values)
  ordinal_chosen(d$dist, eta, cut, disc, decl_target(cm, k, values))
}

# NRM（categorical(logit = ...)）在所有節點上的對數概似。只有一個積分變數、logit 對它是仿射時：
# z = A + B theta，A、B 各求值一次，再對每個節點算 logsumexp。不符合時回傳 NULL（逐節點迴圈）
cat_loglik_nodes <- function(cm, setup, k, values, stacked) {
  d <- cm$ir$decls[[k]]
  if (d$dist != "dcatlogit" || is.null(setup$latent_children) || !is.null(setup$freq)) return(NULL)
  z <- jaba.ir::ir_dist_args(d)$z
  v <- intersect(all.vars(z), names(stacked))
  if (length(v) != 1) return(NULL)
  ch <- Find(\(c) c$decl == k && identical(c$var, v), setup$latent_children)
  if (is.null(ch) || anyNA(ch$elem)) return(NULL)
  at <- function(x) {
    values[[v]][] <- x
    eval_decl_mat(cm, k, z, values)
  }
  A <- at(0)
  B <- at(1) - A
  if (max(abs(at(2) - (A + 2 * B))) > 1e-8 * (1 + max(abs(A), abs(B)))) return(NULL)
  Q <- nrow(setup$nodes)
  th <- matrix(stacked[[v]], length(values[[v]]), Q)[ch$elem, , drop = FALSE]
  x <- decl_target(cm, k, values)
  n <- nrow(A)
  K <- ncol(A)
  ok <- !is.na(x) & x >= 1 & x <= K & x == round(x)
  pick <- cbind(seq_len(n)[ok], x[ok])
  out <- matrix(-Inf, n, Q)
  for (q in seq_len(Q)) {
    Z <- A + B * th[, q]
    m <- Z[, 1]
    if (K > 1) for (j in 2:K) m <- pmax(m, Z[, j])
    out[ok, q] <- Z[pick] - (m[ok] + log(rowSums(exp(Z - m)))[ok])
  }
  out
}
