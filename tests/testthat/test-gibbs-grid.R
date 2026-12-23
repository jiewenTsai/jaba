# cond_gibbs(collapse = TRUE)：能力在格點上消去，後驗相同的人合併，參數從邊際後驗抽

test_that("the merged sampler returns parameters and person summaries", {
  d <- sim_poly(N = 300, J = 4, K = 3, type = "pcm")
  cm <- cond_model(model_pcm, d)
  set.seed(1)
  g <- cond_gibbs(cm, n_iter = 60, n_burn = 60, collapse = TRUE)
  expect_equal(nrow(g$draws), 60)
  expect_false(any(grepl("^theta", colnames(g$draws))))
  # 所有題目共用一個斜率：一類是一個總分
  expect_equal(g$n_patterns, length(unique(rowSums(d$wide))))
  expect_length(g$eap, d$N)
  expect_true(all(g$psd > 0))
  expect_gt(g$accept, 0.2)
  # 總分相同的人摘要相同，總分越高能力越高
  score <- rowSums(d$wide)
  expect_true(all(tapply(g$eap, score, \(x) diff(range(x))) == 0))
  expect_gt(stats::cor(g$eap, score), 0.95)
  expect_error(cond_gibbs(cm, n_iter = 5, n_burn = 5, collapse = TRUE, monitor = "theta"), "only the parameters")
  s <- cond_setup(cm, "gibbs", collapse = TRUE)
  expect_error(cond_fit(s, callbacks = cond_callback_progress()), "not available with collapse")
  expect_error(cond_gibbs(cond_model(model_lca, sim_lca()), n_iter = 5, n_burn = 5, collapse = TRUE), "collapse = TRUE needs")
})

test_that("the curvature from Louis's identity equals the differenced gradient", {
  for (case in list(list(model_2pl, sim_2pl(N = 300, J = 4, seed = 5)), list(model_pcm, sim_poly(N = 300, J = 4, K = 3, type = "pcm")))) {
    fit <- cond_ecm(cond_model(case[[1]], case[[2]]), prior = "map")
    setup <- fit$collapse$setup %||% fit$setup
    setup$stack_cache <- new.env(parent = emptyenv())
    setup$stack_init <- fit$values
    m <- marginal_frame(fit$collapse$cm %||% fit$cm, setup, (fit$collapse$plan %||% fit$plan)[setup$params], fit$values)
    fast <- marginal_hessian_louis(m, m$u0)
    expect_false(is.null(fast))
    dense <- marginal_hessian_dense(m, m$u0)
    expect_lt(max(abs(fast - dense)) / max(abs(dense)), 1e-3)
  }
})

test_that("two-dimensional variables and covariance blocks are sampled; eap has one column per dimension", {
  d <- sim_cfa(N = 150)
  d$mk <- c(1, 0, 0, 1, 0, 0)
  set.seed(3)
  g <- suppressWarnings(cond_gibbs(cond_model(model_cfa_q, d), n_iter = 300, n_burn = 100, collapse = TRUE, n_nodes = 5))
  expect_equal(dim(g$eap), c(150L, 2L))
  expect_gt(g$accept, 0.2)
  expect_equal(g$curvature, "dense")
  expect_gt(stats::cor(g$eap[, 1], d$eta_true[, 1]), 0.8)
})

test_that("the log Jacobian of the covariance and simplex transforms matches numerical determinants", {
  b <- list(update = "invwishart", dim = 3L)
  u <- c(0.2, -0.3, 0.5, -0.1, 0.4, 0.3)
  low <- which(lower.tri(diag(3), diag = TRUE))
  J <- vapply(seq_along(u), \(j) {
    e <- replace(numeric(6), j, 1e-6)
    (chol_from_free(u + e, 3)[low] - chol_from_free(u - e, 3)[low]) / 2e-6
  }, numeric(6))
  expect_equal(block_log_jacobian(b, u), log(abs(det(J))), tolerance = 1e-6)
  bd <- list(update = "dirichlet", n_elem = 4L)
  ud <- c(0.3, -0.6, 0.1)
  Jd <- vapply(seq_along(ud), \(j) {
    e <- replace(numeric(3), j, 1e-6)
    (block_from_free(bd, ud + e)[1:3] - block_from_free(bd, ud - e)[1:3]) / 2e-6
  }, numeric(3))
  expect_equal(block_log_jacobian(bd, ud), log(abs(det(Jd))), tolerance = 1e-6)
})

test_that("the gradient from the EM identity is the gradient of the marginal posterior", {
  d <- sim_2pl(N = 300, J = 4, seed = 5)
  cm <- cond_model(model_2pl, d)
  fit <- cond_ecm(cm, prior = "map")
  setup <- fit$collapse$setup %||% fit$setup
  ccm <- fit$collapse$cm %||% fit$cm
  plan <- fit$collapse$plan %||% fit$plan
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$values
  m <- marginal_frame(ccm, setup, plan[setup$params], fit$values)
  set.seed(1)
  u <- m$u0 + stats::rnorm(m$p, 0, 0.1)
  numeric_grad <- vapply(seq_len(m$p), \(j) {
    e <- replace(numeric(m$p), j, 1e-5)
    (m$lp(u + e)$value - m$lp(u - e)$value) / 2e-5
  }, numeric(1))
  expect_equal(m$grad(u), numeric_grad, tolerance = 1e-5)
  # 眾數上梯度是 0，曲率是正定的
  lap <- marginal_laplace(m)
  expect_lt(max(abs(m$grad(lap$mode)) * sqrt(diag(lap$cov))), 1e-3)
  expect_true(all(eigen(lap$cov, symmetric = TRUE)$values > 0))
})

test_that("the merged sampler and the sampler with one theta per person agree", {
  skip_if(!identical(Sys.getenv("JABA_COND_LONG"), "true"), "long test")
  agree <- function(model, d, vars) {
    cm <- cond_model(model, d)
    set.seed(1)
    a <- cond_gibbs(cm, n_iter = 5000, n_burn = 1000, collapse = TRUE)
    set.seed(2)
    b <- cond_gibbs(cm, n_iter = 5000, n_burn = 1000, monitor = vars)
    keep <- apply(a$draws, 2, stats::sd) > 0
    A <- a$draws[, keep]
    B <- b$draws[, colnames(A)]
    z <- (colMeans(A) - colMeans(B)) / sqrt(apply(A, 2, batch_mcse)^2 + apply(B, 2, batch_mcse)^2)
    expect_lt(max(abs(z)), z_max)
    ratio <- apply(A, 2, stats::sd) / apply(B, 2, stats::sd)
    expect_gt(min(ratio), 0.8)
    expect_lt(max(ratio), 1.25)
  }
  agree(model_pcm, sim_poly(N = 800, J = 5, K = 3, type = "pcm"), setdiff(cond_model(model_pcm, sim_poly(N = 50, J = 5, K = 3, type = "pcm"))$est_vars, "theta"))
  agree(model_2pl, sim_2pl(N = 500, J = 5, seed = 3), c("a", "b"))
})

test_that("the proposal weights give the log marginal likelihood (against a direct integral)", {
  # 一題兩類：斜率與一個步驟，兩個自由參數，可以直接在平面上積分
  d <- sim_poly(N = 300, J = 1, K = 2, type = "pcm")
  cm <- cond_model(model_pcm, d)
  set.seed(4)
  g <- cond_gibbs(cm, n_iter = 100, n_burn = 100, collapse = TRUE, n_weights = 3000)
  expect_named(g$proposal, c("n", "ess", "log_evidence", "mcse"))
  fit <- g$start
  setup <- fit$collapse$setup %||% fit$setup
  setup$stack_cache <- new.env(parent = emptyenv())
  setup$stack_init <- fit$values
  m <- marginal_frame(fit$collapse$cm %||% fit$cm, setup, (fit$collapse$plan %||% fit$plan)[setup$params], fit$values)
  expect_equal(m$p, 2)
  lap <- marginal_laplace(m)
  z <- seq(-8, 8, length.out = 81)
  grid <- as.matrix(expand.grid(z, z))
  lw <- apply(grid, 1, \(zz) m$lp(lap$mode + as.numeric(crossprod(lap$R, zz)))$value)
  lw[!is.finite(lw)] <- -Inf
  direct <- max(lw) + log(sum(exp(lw - max(lw))) * (z[2] - z[1])^2) + sum(log(diag(lap$R)))
  expect_lt(abs(g$proposal$log_evidence - direct), max(4 * g$proposal$mcse, 0.02))
  # n_weights = 0 不算，也不動抽樣值
  set.seed(4)
  g0 <- cond_gibbs(cm, n_iter = 100, n_burn = 100, collapse = TRUE, n_weights = 0)
  expect_null(g0$proposal)
  expect_identical(g0$draws, g$draws)
})

test_that("cond_check_grid() sees a grid that is too coarse and passes the default one", {
  d <- sim_2pl(N = 2000, J = 8)
  cm <- cond_model(model_2pl, d)
  set.seed(2)
  coarse <- cond_gibbs(cm, n_iter = 300, n_burn = 200, collapse = TRUE, n_nodes = 5, n_weights = 0)
  set.seed(2)
  fine <- cond_gibbs(cm, n_iter = 300, n_burn = 200, collapse = TRUE, n_weights = 0)
  ck5 <- cond_check_grid(coarse, n_nodes = 41)
  ck21 <- cond_check_grid(fine)
  expect_equal(unname(ck21$n_nodes), c(21, 43))
  expect_equal(ck5$n_draws, 200)
  expect_length(ck5$shift, ncol(coarse$draws))
  expect_gt(ck21$ess, 0.999)
  expect_lt(ck21$max_shift, 0.01)
  expect_lt(ck5$ess, 0.95)
  expect_gt(ck5$sd_log_weight, 20 * ck21$sd_log_weight)
  expect_error(cond_check_grid(cond_gibbs(cm, n_iter = 5, n_burn = 5)), "collapse = TRUE")
})

test_that("the marginal sampler mixes three moves and reports them", {
  cm <- cond_model(model_2pl, sim_2pl(N = 80, J = 4))
  set.seed(1)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 400, n_burn = 400, n_weights = 0)
  expect_named(g$moves, c("independent", "random_walk", "augmentation", "slice"))
  expect_equal(g$moves[["slice"]], 0)
  expect_equal(sum(g$moves), 1)
  expect_true(all(g$moves[c("independent", "random_walk", "augmentation")] > 0))
  expect_true(g$adapted)
  expect_false(anyNA(g$draws))
  # 同一個種子結果相同
  set.seed(1)
  again <- cond_gibbs(cm, collapse = TRUE, n_iter = 400, n_burn = 400, n_weights = 0)
  expect_identical(again$draws, g$draws)
  # 掃描裡有 MH 區塊時回報它們的接受率
  cm2 <- cond_model(model_gpcm, sim_poly(N = 120, J = 4, K = 3, type = "gpcm"))
  set.seed(2)
  g2 <- cond_gibbs(cm2, collapse = TRUE, n_iter = 300, n_burn = 300, n_weights = 0)
  expect_gt(g2$moves[["augmentation"]], 0)
  expect_true(all(g2$accept_da > 0 & g2$accept_da < 1))
  # 很短的預燒也跑得動（不換提議、不調比例）
  set.seed(3)
  short <- cond_gibbs(cm, collapse = TRUE, n_iter = 20, n_burn = 1, n_weights = 0)
  expect_false(short$adapted)
  expect_false(anyNA(short$draws))
  set.seed(3)
  none <- cond_gibbs(cm, collapse = TRUE, n_iter = 20, n_burn = 0, n_weights = 0)
  expect_false(anyNA(none$draws))
  # 不留抽樣值也不會錯
  empty <- cond_gibbs(cm, collapse = TRUE, n_iter = 0, n_burn = 10, n_weights = 0)
  expect_equal(nrow(empty$draws), 0)
  expect_null(empty$eap)
  # 使用者的亂數設定不影響結果（掃描一律用平行亂數流）
  old <- options(jaba.cond.rng = "r")
  set.seed(1)
  other <- cond_gibbs(cm, collapse = TRUE, n_iter = 400, n_burn = 400, n_weights = 0)
  options(old)
  expect_identical(other$draws, g$draws)
  # 測試用的開關：0 與 0L 都是關掉掃描
  for (off in list(0, 0L)) {
    old <- options(jaba.cond.collapse_da = off)
    set.seed(1)
    no_da <- cond_gibbs(cm, collapse = TRUE, n_iter = 30, n_burn = 30, n_weights = 0)
    options(old)
    expect_equal(no_da$moves[["augmentation"]], 0)
    expect_null(no_da$accept_da)
  }
})

# 起點與掃描，直接拿內部的零件出來測
grid_parts <- function(cm) {
  old <- options(jaba.cond.rng = "stream")
  on.exit(options(old))
  plan <- cond_plan(cm)
  st <- jaba.cond:::grid_start(cm, plan)
  cur <- st$m$lp(st$lap$mode)
  da <- jaba.cond:::grid_da(cm, plan, st$start, st$setup, st$m, cur, st$lap)
  list(m = st$m, lap = st$lap, cur = cur, da = da, values = st$m$values_at(st$lap$mode))
}

test_that("a start at a saddle point is left, towards the mirror mode with the larger parameters", {
  # NRM 的斜率從 0 出發：正負對稱，ECM 停在鞍點，那裡的負 Hessian 不是正定
  d <- sim_poly(N = 400, J = 3, K = 3, type = "gpcm")
  d$zero <- matrix(c(0, NA, NA), 3, 3, byrow = TRUE)
  cm <- cond_model(model_nrm, d)
  set.seed(1)
  expect_no_warning(g <- cond_gibbs(cm, collapse = TRUE, n_iter = 600, n_burn = 600, n_weights = 0))
  expect_gt(g$accept, 0.1)
  # 兩個鏡像的眾數一樣高，固定取斜率為正的那個：能力估計和總分同方向
  slopes <- colMeans(g$draws)[paste0("sl[", 4:9, "]")]
  expect_true(all(slopes > 0.3))
  expect_gt(cor(as.numeric(g$eap), as.numeric(tapply(d$y, d$person, sum))), 0.9)
  # 起點可以自己給，可以只給一部分變數；fix() 固定的元素改不動
  init <- cm$values
  init$sl[, -1] <- -matrix(c(0.7, 1.4), 3, 2, byrow = TRUE)
  init$sl[, 1] <- 1
  set.seed(1)
  h <- cond_gibbs(cm, collapse = TRUE, n_iter = 50, n_burn = 50, n_weights = 0, init = list(sl = init$sl))
  expect_lt(mean(h$draws[, "sl[9]"]), 0)
  expect_true(all(h$draws[, paste0("sl[", 1:3, "]")] == 0))
  expect_error(cond_gibbs(cm, collapse = TRUE, n_iter = 5, n_burn = 5, init = list(sl = 1:2)), "init\\$sl")
  expect_error(cond_gibbs(cm, collapse = TRUE, n_iter = 5, n_burn = 5, init = list(nothing = 1)), "named list")
})

test_that("a parameter that the ECM fit puts on its bound is sampled, and slopes near 0 do not break the mode search", {
  # 反向計分的一題：斜率的 ECM 值在下界 0，自由尺度是負無限大。它不能被當成固定的
  d <- sim_2pl(N = 300, J = 6, seed = 3)
  d$y[d$item == 1] <- 1L - d$y[d$item == 1]
  cm <- cond_model(model_2pl, d)
  set.seed(1)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 1500, n_burn = 1000, n_weights = 0)
  expect_lt(g$start$values$a[1], 1e-8)
  expect_equal(g$n_free, 12)
  expect_true(all(apply(g$draws, 2, sd) > 0))
  expect_gt(mean(g$draws[, "a[1]"]), 0.01)
  expect_lt(mean(g$draws[, "a[1]"]), 0.3)
  # 三題是純雜訊：斜率很小，ECM 的點在自由尺度上梯度是 1、曲率接近 0，不加阻尼的牛頓步會飛出去
  d <- sim_2pl(N = 400, J = 8, seed = 3)
  set.seed(3)
  for (j in 1:3) d$y[d$item == j] <- rbinom(400, 1, 0.5)
  parts <- grid_parts(cond_model(model_2pl, d))
  expect_null(parts$lap$downhill)
  expect_true(all(is.finite(parts$lap$mode)))
  expect_lt(max(abs(parts$m$grad(parts$lap$mode))), 0.05)
  expect_lt(max(sqrt(diag(parts$lap$cov))), 5)
})

test_that("slopes that a Metropolis block leaves at 1e-100 count as on the bound; odd curvatures do not break the search", {
  # GRM 的斜率是 MH 區塊，反向題的斜率不會剛好是 0，會停在很小的數（自由尺度 -100 以下）
  d <- sim_poly(N = 250, J = 5, K = 4, type = "grm", seed = 22)
  d$y[d$item == 1] <- 5L - d$y[d$item == 1]
  parts <- grid_parts(cond_model(model_grm, d))
  expect_equal(parts$m$n_edge, 1)
  expect_true(parts$lap$converged)
  expect_lt(max(abs(parts$m$grad(parts$lap$mode)) * sqrt(diag(parts$lap$cov))), 0.1)
  expect_lt(max(sqrt(diag(parts$lap$cov))), 5)
  # 只有一個參數、起點是鏡像的鞍點：負 Hessian 的特徵值全部不是正的
  one <- jaba.ir::jaba_model({
    s ~ normal(0, 2)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = s * theta[person], observed = TRUE)
  })
  set.seed(1)
  expect_no_warning(g <- cond_gibbs(cond_model(one, sim_2pl(N = 200, J = 5)[c("y", "person", "N")]), collapse = TRUE,
    n_iter = 200, n_burn = 200, n_weights = 0))
  expect_gt(mean(g$draws), 0.5)
})

# Rasch，能力的標準差要估
model_ri <- jaba.ir::jaba_model({
  sg ~ normal(0, 1, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, sg, dim = N) |> quadrature()
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
test_that("a grid that depends on the parameters is placed again for every set of values", {
  # 能力的標準差要估：每個人的格點放在他自己的條件眾數上。只在 ECM 的解上放一次的話，
  # 標準差走遠了目標就是錯的。對照是標準化節點上的直接積分（節點是 sg * z，跟著 sg 走）
  set.seed(1)
  N <- 200
  J <- 5
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  d <- list(y = rbinom(N * J, 1, plogis(rnorm(N, 0, 0.3)[person] - seq(-1, 1, length.out = J)[item])), person = person, item = item, N = N, J = J)
  cm <- cond_model(model_ri, d)
  parts <- grid_parts(cm)
  expect_true(parts$m$adaptive)
  expect_null(parts$da)
  Y <- matrix(d$y, N, J)
  z <- seq(-7, 7, length.out = 141)
  w <- dnorm(z) / sum(dnorm(z))
  direct <- function(log_sg, b) {
    eta <- outer(exp(log_sg) * z, b, "-")
    ll <- Y %*% t(plogis(eta, log.p = TRUE)) + (1 - Y) %*% t(plogis(-eta, log.p = TRUE))
    top <- apply(ll, 1, max)
    sum(top + log(exp(ll - top) %*% w)) - exp(2 * log_sg) / 2 + log_sg + sum(dnorm(b, 0, 1.5, log = TRUE))
  }
  at <- parts$m$index
  gap <- vapply(c(0, -0.5, -1, -2, -3, -4), \(log_sg) {
    u <- parts$m$u0
    u[at$sg] <- log_sg
    parts$m$lp(u)$value - direct(log_sg, u[at$b])
  }, numeric(1))
  # 只差一個常數（半常態先驗的常數）
  expect_lt(diff(range(gap)), 0.01)
  set.seed(1)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 300, n_burn = 300, n_weights = 0)
  expect_equal(g$moves[["augmentation"]], 0)
  expect_gt(g$moves[["slice"]], 0.05)
  expect_equal(dim(as.matrix(g$eap)), c(N, 1))
  # 格點只看參數：走過別的點、算過梯度之後，同一點的值、權重、節點一模一樣
  u <- parts$m$u0
  u[at$sg] <- -1
  first <- parts$m$lp(u)
  for (k in 1:5) parts$m$lp(u + 0.3 * k)
  parts$m$grad(parts$m$u0)
  again <- parts$m$lp(u)
  expect_identical(again$value, first$value)
  expect_identical(again$setup$node_array, first$setup$node_array)
  # 切片抽樣：留在同一條座標上，新位置的邊際後驗就是那一點算出來的
  set.seed(5)
  cur <- parts$m$lp(parts$m$u0)
  moved <- grid_slice(parts$m, parts$m$u0, cur, at$sg, rep(0.5, parts$m$p))
  expect_identical(moved$u[-at$sg], parts$m$u0[-at$sg])
  expect_false(moved$u[at$sg] == parts$m$u0[at$sg])
  expect_identical(moved$state$value, parts$m$lp(moved$u)$value)
  # 格點太粗時 cond_check_grid() 看得出來
  set.seed(1)
  coarse <- cond_gibbs(cm, collapse = TRUE, n_iter = 300, n_burn = 300, n_weights = 0, n_nodes = 3)
  expect_lt(cond_check_grid(coarse)$ess, cond_check_grid(g)$ess)
})

test_that("a parameter far from its bound is not taken to be on it (a variance of 1e14)", {
  model_big <- jaba.ir::jaba_model({
    b ~ normal(0, 1.5, dim = J)
    m0 ~ normal(0, 10)
    s2 ~ inv_gamma(2, 1)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
    x ~ normal(m0 * sc + L * theta[person], sqrt(s2), observed = TRUE)
  })
  set.seed(1)
  N <- 200
  J <- 5
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  th <- rnorm(N)
  sc <- 1e7
  d <- list(y = rbinom(N * J, 1, plogis(th[person] - seq(-1, 1, length.out = J)[item])), person = person, item = item, N = N, J = J,
    x = sc * (0.3 + 0.5 * th[person] + rnorm(N * J)), sc = sc, L = 0.5 * sc)
  parts <- grid_parts(cond_model(model_big, d))
  expect_equal(parts$m$n_edge, 0)
  expect_true(parts$lap$converged)
  expect_gt(parts$values$s2, 1e13)
})

test_that("a hierarchical scale that the ECM fit sends to 0: restart from other values, or stop", {
  model_h <- jaba.ir::jaba_model({
    sg ~ normal(0, 1, lower = 0)
    b ~ normal(0, sg, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  data_h <- function(sd_b) {
    set.seed(8)
    N <- 300
    J <- 8
    person <- rep(1:N, J)
    item <- rep(1:J, each = N)
    b <- rnorm(J, 0, sd_b)
    list(y = rbinom(N * J, 1, plogis(rnorm(N)[person] - b[item])), person = person, item = item, N = N, J = J)
  }
  # b 從 0 出發，sg 的 CM 步一次就到 0：那是聯合密度的奇異點。從擾動過的起始值再跑會找到裡面的眾數
  cm <- cond_model(model_h, data_h(1))
  expect_lt(cond_ecm(cm, prior = "map")$values$sg, 1e-8)
  set.seed(1)
  expect_no_warning(g <- cond_gibbs(cm, collapse = TRUE, n_iter = 400, n_burn = 400, n_weights = 0))
  expect_gt(g$start$values$sg, 0.2)
  expect_gt(mean(g$draws[, "sg"]), 0.3)
  # 題目的差異小的時候沒有裡面的眾數可以出發：停下來，不回傳困在 0 旁邊的鏈
  set.seed(1)
  expect_error(cond_gibbs(cond_model(model_h, data_h(0.3)), collapse = TRUE, n_iter = 50, n_burn = 50), "collapse = FALSE")
})

test_that("the sweep starts its Metropolis steps from the normal approximation and reports acceptance after the burn-in", {
  # 合併得多時掃描佔的比例很小，預燒期調不了幾次。步長從常態近似的條件標準差出發
  cm <- cond_model(model_gpcm, sim_poly(N = 1500, J = 4, K = 3, type = "gpcm"))
  parts <- grid_parts(cm)
  csd <- 1 / sqrt(diag(solve(parts$lap$cov)))
  for (v in c("a", "d")) expect_equal(as.numeric(parts$da$state$step[[v]]), as.numeric(1.5 * csd[parts$m$index[[v]]]))
  # 計數歸零
  old <- options(jaba.cond.rng = "stream")
  state <- parts$da$state
  state$it <- 1
  set.seed(2)
  state <- parts$da$sweep(state, parts$values, parts$cur$weights)
  options(old)
  expect_gt(sum(unlist(state$tries[c("a", "d")])), 0)
  expect_equal(sum(unlist(parts$da$reset(state)$tries)), 0)
  set.seed(6)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 1500, n_burn = 800, n_weights = 0)
  expect_lt(g$moves[["augmentation"]], 0.15)
  expect_true(all(g$accept_da > 0.25 & g$accept_da < 0.7))
  # 預燒結束時計數歸零：預燒之後沒有再抽，接受率就是 0 次裡的 0 次
  set.seed(6)
  none <- cond_gibbs(cm, collapse = TRUE, n_iter = 0, n_burn = 400, n_weights = 0)
  expect_true(all(none$accept_da == 0))
})

test_that("the sweep draws the lasso scale variable again: what an earlier sweep left does not matter", {
  # 兩個區塊互相牽動（theta - b - dl）。中間參數會被別的動作改掉，沿用上一次掃描的尺度變數目標就不對
  model_conf <- jaba.ir::jaba_model({
    b ~ normal(0, 1, dim = J)
    dl ~ double_exponential(0, s, dim = J)
    theta ~ normal(0, 1, dim = N) |> quadrature()
    y ~ bernoulli(logit = theta[person] - b[item] - dl[item], observed = TRUE)
  })
  set.seed(11)
  N <- 40
  J <- 3
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  d <- list(y = rbinom(N * J, 1, plogis(rnorm(N)[person] - c(2, -2, 2.5)[item])), person = person, item = item, N = N, J = J, s = 1)
  parts <- grid_parts(cond_model(model_conf, d))
  expect_false(is.null(parts$da))
  old <- options(jaba.cond.rng = "stream")
  sweep_from <- function(tau2) {
    state <- parts$da$state
    state$it <- 1
    state$lasso_tau2 <- list(dl = rep(tau2, J))
    set.seed(4)
    parts$da$sweep(state, parts$values, parts$cur$weights)$values[c("b", "dl")]
  }
  small <- sweep_from(1e-6)
  large <- sweep_from(1e6)
  options(old)
  expect_identical(small, large)
  expect_true(all(small$dl != parts$values$dl))
})

# 批次平均的有效樣本數
batch_ess <- function(x) {
  n <- length(x)
  if (stats::var(x) == 0) return(0)
  nb <- floor(sqrt(n))
  len <- n %/% nb
  bm <- colMeans(matrix(x[seq_len(nb * len)], len, nb))
  min(n, n * stats::var(x) / (len * stats::var(bm)))
}

test_that("the three moves have the same target: the sampler agrees with the sweep-only and the no-sweep chains, tails included", {
  # 這筆資料的後驗是漏斗形：斜率小的地方難度的範圍寬 2 到 3 倍。固定尺度的提議在尾巴走不動
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"))
  d <- sim_2pl(N = 200, J = 5)
  cm <- cond_model(model_2pl, d)
  run <- function(da, seed, n_iter) {
    old <- options(jaba.cond.collapse_da = da)
    on.exit(options(old))
    set.seed(seed)
    cond_gibbs(cm, collapse = TRUE, n_iter = n_iter, n_burn = 3000, n_weights = 0)
  }
  # 只做格點上的資料擴充：和邊際抽樣同一個目標分配，當參考
  ref <- run(1, 11, 40000)
  fit <- run(NULL, 1, 40000)
  off <- run(0, 2, 40000)
  expect_equal(ref$moves[["augmentation"]], 1)
  expect_equal(off$moves[["augmentation"]], 0)
  expect_gt(fit$moves[["augmentation"]], 0.1)
  sd_ref <- apply(ref$draws, 2, sd)
  expect_lt(max(abs(log(apply(fit$draws, 2, sd) / sd_ref))), 0.1)
  expect_lt(max(abs(colMeans(fit$draws) - colMeans(ref$draws)) / sd_ref), 0.1)
  # 沒有掃描的鏈目標相同，但在這筆資料上混合差，所以門檻放寬
  expect_lt(max(abs(log(apply(off$draws, 2, sd) / sd_ref))), 0.35)
  expect_lt(max(abs(colMeans(off$draws) - colMeans(ref$draws)) / sd_ref), 0.2)
  # 尾巴：參考鏈的 5% 與 95% 分位數以外的比例，以及這兩個指標的有效樣本數（Vehtari 等 2021 的 tail-ESS 的想法）
  lo <- apply(ref$draws, 2, quantile, 0.05)
  hi <- apply(ref$draws, 2, quantile, 0.95)
  below <- sweep(fit$draws, 2, lo, "<")
  above <- sweep(fit$draws, 2, hi, ">")
  expect_true(all(abs(colMeans(below) - 0.05) < 0.015))
  expect_true(all(abs(colMeans(above) - 0.05) < 0.015))
  tail_ess <- pmin(apply(below, 2, batch_ess), apply(above, 2, batch_ess))
  expect_gt(min(tail_ess), 1000)
  # 沒有資料擴充的鏈在尾巴的有效樣本數比較少
  tail_off <- pmin(apply(sweep(off$draws, 2, lo, "<"), 2, batch_ess), apply(sweep(off$draws, 2, hi, ">"), 2, batch_ess))
  expect_gt(median(tail_ess), median(tail_off))
  # 和抽連續能力的一般 Gibbs 也相符（目標差在格點誤差，21 個節點時很小）
  set.seed(13)
  gibbs <- cond_gibbs(cm, n_iter = 20000, n_burn = 2000)
  cn <- colnames(fit$draws)
  expect_lt(max(abs(log(apply(fit$draws, 2, sd) / apply(gibbs$draws[, cn], 2, sd)))), 0.15)
  expect_lt(max(abs(colMeans(fit$draws) - colMeans(gibbs$draws[, cn])) / apply(gibbs$draws[, cn], 2, sd)), 0.1)
})

test_that("a sampled scale of the quadrature variable: tail near 0 and eap agree with references", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"))
  set.seed(1)
  N <- 200
  J <- 5
  person <- rep(1:N, J)
  item <- rep(1:J, each = N)
  d <- list(y = rbinom(N * J, 1, plogis(rnorm(N, 0, 0.3)[person] - seq(-1, 1, length.out = J)[item])), person = person, item = item, N = N, J = J)
  cm <- cond_model(model_ri, d)
  # 參考：標準化節點（節點是 sg × z）的直接積分，上面跑隨機漫步
  Y <- matrix(d$y, N, J)
  z <- seq(-7, 7, length.out = 141)
  w <- dnorm(z) / sum(dnorm(z))
  direct <- function(u) {
    eta <- outer(exp(u[1]) * z, u[-1], "-")
    ll <- Y %*% t(plogis(eta, log.p = TRUE)) + (1 - Y) %*% t(plogis(-eta, log.p = TRUE))
    top <- apply(ll, 1, max)
    sum(top + log(exp(ll - top) %*% w)) - exp(2 * u[1]) / 2 + u[1] + sum(dnorm(u[-1], 0, 1.5, log = TRUE))
  }
  set.seed(901)
  n <- 150000
  ref <- numeric(n)
  u <- c(-1, rep(0, J))
  cur <- direct(u)
  step <- c(0.8, rep(0.15, J))
  for (t in seq_len(n)) {
    new <- u + step * rnorm(J + 1) * if (runif(1) < 0.3) 2 else 0.7
    value <- direct(new)
    if (log(runif(1)) < value - cur) {
      u <- new
      cur <- value
    }
    ref[t] <- exp(u[1])
  }
  ref <- ref[-(1:5000)]
  set.seed(1)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 40000, n_burn = 2000, n_weights = 0)
  sg <- g$draws[, "sg"]
  expect_lt(abs(mean(sg) - mean(ref)), 0.015)
  expect_lt(abs(mean(sg < 0.1) - mean(ref < 0.1)), 0.025)
  # 沒有切片抽樣時這一格是 0.0006 到 0.0051（參考 0.009 到 0.010）
  expect_gt(mean(sg < 0.01), 0.006)
  expect_lt(mean(sg < 0.01), 0.016)
  set.seed(2)
  plain <- cond_gibbs(cm, n_iter = 20000, n_burn = 2000, monitor = c("sg", "theta"))
  theta <- colMeans(plain$draws[, grep("^theta", colnames(plain$draws))])
  expect_lt(max(abs(as.numeric(g$eap) - theta)), 0.1)
})

test_that("the slice step is exact on a known target (log of an exponential variable)", {
  # u = log X，X 是 Exp(1)：密度的對數是 u - exp(u)，下尾是指數形的，P(u < c) = 1 - exp(-exp(c))
  m <- list(lp = function(u) list(value = u[1] - exp(u[1])))
  set.seed(11)
  n <- 20000
  draws <- numeric(n)
  u <- 0
  cur <- m$lp(u)
  for (t in seq_len(n)) {
    at <- grid_slice(m, u, cur, 1, 1)
    u <- at$u
    cur <- at$state
    draws[t] <- u
  }
  expect_identical(cur$value, m$lp(u)$value)
  expect_lt(abs(mean(draws < -3) - (1 - exp(-exp(-3)))), 0.008)
  expect_lt(abs(mean(draws < -5) - (1 - exp(-exp(-5)))), 0.003)
  expect_lt(abs(mean(draws > 1) - exp(-exp(1))), 0.008)
})
