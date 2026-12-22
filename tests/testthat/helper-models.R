# 測試用的小模型與資料（2PL、probit、對數常態反應時間）
sim_2pl <- function(N = 60, J = 5, seed = 1) {
  set.seed(seed)
  theta <- stats::rnorm(N)
  a <- stats::runif(J, 0.7, 1.5)
  b <- stats::rnorm(J)
  person <- rep(seq_len(N), times = J)
  item <- rep(seq_len(J), each = N)
  eta <- a[item] * (theta[person] - b[item])
  list(
    y = stats::rbinom(N * J, 1, stats::plogis(eta)),
    log_t = stats::rnorm(N * J, 0.5 - 0.3 * theta[person], 0.6),
    person = person,
    item = item,
    N = N,
    J = J
  )
}

model_2pl <- jaba.ir::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})

model_probit_ln <- jaba.ir::jaba_model({
  a ~ lognormal(0, 0.5, dim = J)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(probit = a[item] * (theta[person] - b[item]), observed = TRUE)
})

model_rt <- jaba.ir::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  beta ~ normal(0, 1, dim = J)
  theta ~ normal(0, 1, dim = N)
  tau ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - tau[person] + 0.3 * theta[person], 0.6, observed = TRUE)
})

tol_constant_spread <- 1e-8
z_max <- 4.5

# 精確度加 Gamma 先驗：tau 是每題反應時間的精確度，phi 是 beta 的精確度（階層）
model_prec <- jaba.ir::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  phi ~ gamma(3, 2)
  beta ~ normal(0, 1 / sqrt(phi), dim = J)
  tau ~ gamma(3, 2, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - 0.3 * theta[person], 1 / sqrt(tau[item]), observed = TRUE)
})

# 同上，theta 用積分（ECM 的邊際 ML），沒有 phi 的階層
model_prec_q <- jaba.ir::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  beta ~ normal(0, 1, dim = J)
  tau ~ gamma(3, 2, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - 0.3 * theta[person], 1 / sqrt(tau[item]), observed = TRUE)
})

# 變異數加逆 Gamma 先驗（jaba.ir 的 DSL 要有 inv_gamma()，0.4.0 之後的 feat/inv-gamma 分支）
# dsl_dists 在新版 jaba.ir 是函數（加上自訂分配），舊版是清單
has_inv_gamma <- "inv_gamma" %in% names(if (is.function(jaba.ir::dsl_dists)) jaba.ir::dsl_dists() else jaba.ir::dsl_dists)

model_var <- jaba.ir::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  psi ~ inv_gamma(3, 2)
  beta ~ normal(0, sqrt(psi), dim = J)
  s2 ~ inv_gamma(3, 2, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - 0.3 * theta[person], sqrt(s2[item]), observed = TRUE)
})

model_var_q <- jaba.ir::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  beta ~ normal(0, 1, dim = J)
  s2 ~ inv_gamma(3, 2, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  log_t ~ normal(beta[item] - 0.3 * theta[person], sqrt(s2[item]), observed = TRUE)
})

# ---- 離散類別：LCA、GMM、二元屬性 --------------------------------------------------

# 潛在類別資料：K 類，每類各題答對機率不同
sim_lca <- function(N = 200, J = 6, w = c(0.6, 0.4), seed = 1) {
  set.seed(seed)
  K <- length(w)
  p <- matrix(stats::runif(J * K), J, K)
  p[, 1] <- seq(0.15, 0.35, length.out = J)
  if (K > 1) p[, K] <- seq(0.85, 0.65, length.out = J)
  cls <- sample(K, N, replace = TRUE, prob = w)
  person <- rep(seq_len(N), times = J)
  item <- rep(seq_len(J), each = N)
  list(y = stats::rbinom(N * J, 1, p[cbind(item, cls[person])]), person = person, item = item,
    N = N, J = J, K = K, p_true = p, cls_true = cls)
}

model_lca <- jaba.ir::jaba_model({
  w ~ dirichlet(rep(1, K))
  p ~ beta(1, 1, dim = c(J, K))
  cls ~ categorical(w, dim = N) |> enumerate()
  y ~ bernoulli(p = p[item, cls[person]], observed = TRUE)
})

# 一維高斯混合：類別平均不同，共同變異數
sim_gmm <- function(N = 300, mu = c(-2, 2), w = c(0.5, 0.5), sd = 1, seed = 1) {
  set.seed(seed)
  z <- sample(length(mu), N, replace = TRUE, prob = w)
  list(x = stats::rnorm(N, mu[z], sd), N = N, K = length(mu), z_true = z)
}

model_gmm <- jaba.ir::jaba_model({
  w ~ dirichlet(rep(2, K))
  mu ~ normal(0, 5, dim = K)
  s2 ~ inv_gamma(3, 2)
  z ~ categorical(w, dim = N) |> enumerate()
  x ~ normal(mu[z], sqrt(s2), observed = TRUE)
})

# 二元屬性（DINA 的骨架）：al[i, j] 是第 i 人有沒有第 j 個屬性，題目 j 只看屬性 j，
# 猜測 0.2，有屬性時 0.8
model_attr <- jaba.ir::jaba_model({
  pa ~ beta(2, 2, dim = J)
  al ~ bernoulli(pa, dim = c(N, J))
  y ~ bernoulli(p = 0.2 + 0.6 * al[person, item], observed = TRUE)
})

# ---- 多變量常態：CFA、多維 IRT -------------------------------------------------------

# 兩因素 CFA 資料：每題一個因素，因素相關 0.5
sim_cfa <- function(N = 300, J = 6, seed = 1) {
  set.seed(seed)
  fac <- rep(1:2, each = J / 2)
  Phi <- matrix(c(1, 0.5, 0.5, 1), 2)
  eta <- matrix(stats::rnorm(N * 2), N) %*% chol(Phi)
  lam <- rep(c(1, 0.8, 1.2), length.out = J)
  nu <- seq(-0.5, 0.5, length.out = J)
  person <- rep(seq_len(N), times = J)
  item <- rep(seq_len(J), each = N)
  list(y = stats::rnorm(N * J, nu[item] + lam[item] * eta[cbind(person, fac[item])], sqrt(0.4)),
    person = person, item = item, fac = fac, N = N, J = J, zero = c(0, 0), I2 = diag(2),
    R = Phi, lam_true = lam, eta_true = eta)
}

model_cfa <- jaba.ir::jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N)
  y ~ normal(nu[item] + lam[item] * eta[person, fac[item]], sqrt(psi[item]), observed = TRUE)
})

# 二維 2PL，因素相關固定（ECM 用乘積格點積分）
model_mirt_q <- jaba.ir::jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ multi_normal(zero, cov = R, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * theta[person, fac[item]] - b[item], observed = TRUE)
})

# 精確度矩陣加 Wishart，logit 反應
model_wish <- jaba.ir::jaba_model({
  b ~ normal(0, 1.5, dim = J)
  P ~ wishart(nu = 4, Sigma = I2)
  theta ~ multi_normal(zero, prec = P, dim = N)
  y ~ bernoulli(logit = theta[person, fac[item]] - b[item], observed = TRUE)
})

# CFA 加積分：每個因素的第一題負荷固定為 1（mk），Phi 由 ECM 估
model_cfa_q <- jaba.ir::jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  eta ~ multi_normal(zero, cov = Phi, dim = N) |> quadrature()
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) * eta[person, fac[item]], sqrt(psi[item]),
    observed = TRUE)
})

# ---- 成長曲線與 SEM ------------------------------------------------------------------

# 線性成長：個人截距與斜率 ~ MVN((2, 0.5), Phi)，四個時間點
sim_growth <- function(N = 200, Tn = 4, seed = 1) {
  set.seed(seed)
  time <- seq_len(Tn) - 1
  B <- cbind(stats::rnorm(N, 2, 1), stats::rnorm(N, 0.5, 0.3))
  B[, 2] <- B[, 2] + 0.1 * (B[, 1] - 2)
  person <- rep(seq_len(N), Tn)
  occ <- rep(seq_len(Tn), each = N)
  list(y = B[person, 1] + B[person, 2] * time[occ] + stats::rnorm(N * Tn, 0, 0.5),
    person = person, occ = occ, time = time, N = N, T = Tn, I2 = diag(2))
}

model_growth <- jaba.ir::jaba_model({
  mu ~ normal(0, 10, dim = 2)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  psi ~ inv_gamma(2, 1)
  b ~ multi_normal(mu, cov = Phi, dim = N)
  y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi), observed = TRUE)
})

model_growth_q <- jaba.ir::jaba_model({
  mu ~ normal(0, 10, dim = 2)
  Phi ~ inv_wishart(nu = 4, Sigma = I2)
  psi ~ inv_gamma(2, 1)
  b ~ multi_normal(mu, cov = Phi, dim = N) |> quadrature()
  y ~ normal(b[person, 1] + b[person, 2] * time[occ], sqrt(psi), observed = TRUE)
})

# 潛在迴歸 eta2 = beta eta1 + zeta，各三題，每個因素第一題負荷固定 1
sim_sem <- function(N = 300, seed = 2) {
  set.seed(seed)
  e1 <- stats::rnorm(N)
  e2 <- 0.6 * e1 + stats::rnorm(N, 0, 0.8)
  J <- 6
  fac <- rep(1:2, each = 3)
  lam <- c(1, 0.8, 1.2, 1, 0.9, 1.1)
  item <- rep(seq_len(J), each = N)
  person <- rep(seq_len(N), J)
  eta <- ifelse(fac[item] == 1, e1[person], e2[person])
  list(y = lam[item] * eta + stats::rnorm(N * J, 0, 0.6), person = person, item = item, N = N, J = J,
    f1 = as.numeric(fac == 1), mk = c(1, 0, 0, 1, 0, 0))
}

model_sem <- jaba.ir::jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  beta ~ normal(0, 2)
  v1 ~ inv_gamma(2, 1)
  v2 ~ inv_gamma(2, 1)
  eta1 ~ normal(0, sqrt(v1), dim = N)
  eta2 ~ normal(beta * eta1, sqrt(v2), dim = N)
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) *
    (f1[item] * eta1[person] + (1 - f1[item]) * eta2[person]), sqrt(psi[item]), observed = TRUE)
})

# SEM 加聯合積分：eta1、eta2 一起積（每個人一個二維格點）
model_sem_q <- jaba.ir::jaba_model({
  lam ~ normal(1, 1, dim = J)
  nu ~ normal(0, 5, dim = J)
  psi ~ inv_gamma(2, 1, dim = J)
  beta ~ normal(0, 2)
  v1 ~ inv_gamma(2, 1)
  v2 ~ inv_gamma(2, 1)
  eta1 ~ normal(0, sqrt(v1), dim = N) |> quadrature()
  eta2 ~ normal(beta * eta1, sqrt(v2), dim = N) |> quadrature()
  y ~ normal(nu[item] + (mk[item] + (1 - mk[item]) * lam[item]) *
    (f1[item] * eta1[person] + (1 - f1[item]) * eta2[person]), sqrt(psi[item]), observed = TRUE)
})

# ---- 認知診斷：DINA（golden g347 的寫法） ----------------------------------------------

sim_dina <- function(N = 200, K = 2, seed = 1) {
  set.seed(seed)
  Q <- rbind(diag(K), diag(K), c(1, 1), c(1, 1), c(1, 0), c(0, 1))
  J <- nrow(Q)
  A <- matrix(rbinom(N * K, 1, 0.5), N)
  eta <- (A %*% t(Q)) == matrix(rowSums(Q), N, J, byrow = TRUE)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  p <- ifelse(eta[cbind(person, item)], 0.85, 0.2)
  list(y = rbinom(N * J, 1, p), person = person, item = item, Q = Q, n = N, n_item = J, K = K)
}

model_dina <- jaba.ir::jaba_model({
  pk ~ beta(1, 1, dim = K)
  alpha ~ enumerate(bernoulli(p = pk, dim = c(n, K)))
  guess ~ normal(0, 3, dim = n_item)
  one_minus_slip ~ normal(0, 3, dim = n_item)
  mastery <- prod(alpha[person, ]^Q[item, ])
  y ~ bernoulli(p = mastery * plogis(one_minus_slip[item]) + (1 - mastery) * plogis(guess[item]), observed = TRUE)
})

dina_init <- function(cm) {
  init <- cm$values
  init$guess[] <- -1.5
  init$one_minus_slip[] <- 1.5
  init
}

# G-DINA（logit 連結，K = 2）：主效果與交互作用都是 logit 仿射
sim_gdina <- function(N = 500, seed = 7) {
  set.seed(seed)
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1), c(1, 1), c(1, 0), c(0, 1), c(1, 1), c(1, 0))
  J <- nrow(Q)
  A <- matrix(rbinom(N * 2, 1, 0.5), N)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  lg <- -1.2 + A[person, 1] * Q[item, 1] + A[person, 2] * Q[item, 2] + 1.2 * A[person, 1] * A[person, 2] * Q[item, 1] * Q[item, 2]
  list(y = rbinom(N * J, 1, plogis(lg)), person = person, item = item, Q = Q, n = N, n_item = J, K = 2)
}

model_gdina <- jaba.ir::jaba_model({
  pk ~ beta(1, 1, dim = K)
  alpha ~ enumerate(bernoulli(p = pk, dim = c(n, K)))
  b0 ~ normal(0, 3, dim = n_item)
  b1 ~ normal(0, 3, dim = n_item)
  b2 ~ normal(0, 3, dim = n_item)
  b12 ~ normal(0, 3, dim = n_item)
  y ~ bernoulli(logit = b0[item] + b1[item] * Q[item, 1] * alpha[person, 1] + b2[item] * Q[item, 2] * alpha[person, 2] +
    b12[item] * Q[item, 1] * Q[item, 2] * alpha[person, 1] * alpha[person, 2], observed = TRUE)
})

# 高階 DINA：屬性的先驗是 logit = lam_k theta_i - bk_k，theta 用積分
sim_hodina <- function(N = 600, seed = 11) {
  set.seed(seed)
  K <- 3
  Q <- rbind(diag(K), diag(K), c(1, 1, 0), c(0, 1, 1), c(1, 0, 1), c(1, 1, 1), c(1, 0, 0), c(0, 1, 0))
  J <- nrow(Q)
  th <- rnorm(N)
  A <- matrix(rbinom(N * K, 1, plogis(outer(th, c(1.5, 1.2, 1.8)) - matrix(c(-0.5, 0, 0.5), N, K, byrow = TRUE))), N)
  eta <- (A %*% t(Q)) == matrix(rowSums(Q), N, J, byrow = TRUE)
  person <- rep(seq_len(N), J)
  item <- rep(seq_len(J), each = N)
  list(y = rbinom(N * J, 1, ifelse(eta[cbind(person, item)], 0.85, 0.2)), person = person, item = item, Q = Q,
    n = N, n_item = J, K = K)
}

model_hodina <- jaba.ir::jaba_model({
  theta ~ normal(0, 1, dim = n) |> quadrature()
  lam ~ normal(0, 3, dim = K)
  bk ~ normal(0, 3, dim = K)
  alpha ~ enumerate(bernoulli(logit = lam * theta - bk, dim = c(n, K)))
  guess ~ normal(0, 3, dim = n_item)
  one_minus_slip ~ normal(0, 3, dim = n_item)
  mastery <- prod(alpha[person, ]^Q[item, ])
  y ~ bernoulli(p = mastery * plogis(one_minus_slip[item]) + (1 - mastery) * plogis(guess[item]), observed = TRUE)
})

# ---- 多類別題目：PCM、GPCM、TPPCM、GRM、NRM ---------------------------------------
# type：pcm（共同斜率）、gpcm（每題一個斜率）、tppcm（每個步驟一個斜率）、grm（累積 logit）
sim_poly <- function(N = 500, J = 5, K = 4, type = "pcm", seed = 21) {
  set.seed(seed)
  L <- K - 1
  th <- stats::rnorm(N)
  # 步驟拉開，每一類都會出現（空類別的 ML 在邊界上，外部套件也會重新編碼）
  steps <- t(apply(matrix(stats::rnorm(J * L, 0, 0.5), J), 1, sort)) + matrix(seq(-1.2, 1.2, length.out = L), J, L, byrow = TRUE)
  disc <- switch(type,
    pcm = matrix(1.2, J, L),
    gpcm = matrix(stats::runif(J, 0.7, 1.8), J, L),
    tppcm = matrix(stats::runif(J * L, 0.5, 2), J),
    grm = matrix(stats::runif(J, 0.7, 1.8), J, L)
  )
  person <- rep(seq_len(N), times = J)
  item <- rep(seq_len(J), each = N)
  y <- integer(N * J)
  for (r in seq_along(y)) {
    j <- item[r]
    e <- th[person[r]]
    if (type == "grm") {
      p_le <- c(stats::plogis(disc[j, 1] * (steps[j, ] - e)), 1)
      y[r] <- 1L + sum(stats::runif(1) > p_le)
    } else {
      lp <- cumsum(c(0, disc[j, ] * (e - steps[j, ])))
      y[r] <- sample.int(K, 1, prob = exp(lp - max(lp)))
    }
  }
  list(y = y, person = person, item = item, N = N, J = J, K = K, L = L, wide = matrix(y, N, J) - 1L,
    zero = matrix(c(0, rep(NA, L)), J, K, byrow = TRUE))
}

model_pcm <- jaba.ir::jaba_model({
  s ~ normal(1, 1, lower = 0)
  d ~ normal(0, 2, dim = c(J, L))
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = s, observed = TRUE)
})

model_gpcm <- jaba.ir::jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  d ~ normal(0, 2, dim = c(J, L))
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = a[item], observed = TRUE)
})

# 步驟斜率限制為正（birt、sirt::xxirt 的作法）。不加下界時，某個斜率經過 0 會讓對應的步驟發散
model_tppcm <- jaba.ir::jaba_model({
  a ~ normal(1, 1, dim = c(J, L), lower = 0)
  d ~ normal(0, 2, dim = c(J, L))
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ partial_credit(eta = theta[person], steps = d[item, ], disc = a[item, ], observed = TRUE)
})

model_grm <- jaba.ir::jaba_model({
  a ~ normal(1, 1, dim = J, lower = 0)
  cc ~ normal(0, 3, dim = c(J, L)) |> ordered(axis = 2)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ ordered_logistic(eta = a[item] * theta[person], cutpoints = cc[item, ], observed = TRUE)
})

# NRM（Bock）：log P(y = k) = sl[item, k] theta + ic[item, k] - logsumexp，第一類固定為 0
model_nrm <- jaba.ir::jaba_model({
  sl ~ normal(0, 2, dim = c(J, K)) |> fix(zero)
  ic ~ normal(0, 3, dim = c(J, K)) |> fix(zero)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ categorical(logit = sl[item, ] * theta[person] + ic[item, ], observed = TRUE)
})

# 絕對誤差的比較（testthat 3e 的 tolerance 是相對的）
expect_close <- function(x, y, tol) expect_lt(max(abs(as.vector(x) - as.vector(y))), tol)
