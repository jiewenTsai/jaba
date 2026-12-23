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
  # Phi 是對稱正定的
  Phi <- matrix(g$draws[300, grep("^Phi", colnames(g$draws))], 2)
  expect_equal(Phi[1, 2], Phi[2, 1])
  expect_gt(det(Phi), 0)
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
  expect_true(g$proposal$ess > 0 && g$proposal$ess <= 1)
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
  expect_named(g$moves, c("independent", "random_walk", "augmentation"))
  expect_equal(sum(g$moves), 1)
  expect_true(all(g$moves > 0))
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

test_that("a start at a saddle point is left before the sampler takes the curvature", {
  # NRM 的斜率從 0 出發：正負對稱，ECM 停在鞍點，那裡的負 Hessian 不是正定
  d <- sim_poly(N = 400, J = 3, K = 3, type = "gpcm")
  d$zero <- matrix(c(0, NA, NA), 3, 3, byrow = TRUE)
  cm <- cond_model(model_nrm, d)
  set.seed(1)
  expect_no_warning(g <- cond_gibbs(cm, collapse = TRUE, n_iter = 600, n_burn = 600, n_weights = 0))
  expect_gt(g$accept, 0.1)
  # 斜率離開了 0
  expect_gt(max(abs(colMeans(g$draws)[grepl("^sl", colnames(g$draws))])), 0.3)
  # 起點也可以自己給
  init <- cm$values
  init$sl[, -1] <- matrix(c(0.7, 1.4), 3, 2, byrow = TRUE)
  set.seed(1)
  h <- cond_gibbs(cm, collapse = TRUE, n_iter = 50, n_burn = 50, n_weights = 0, init = init)
  expect_gt(mean(h$draws[, "sl[9]"]), 0)
})

test_that("the sweep tunes its Metropolis steps even when it is rare", {
  # 合併得多時掃描佔的比例很小。步長從常態近似的條件標準差出發，接受率不會掉到接近 0
  cm <- cond_model(model_gpcm, sim_poly(N = 1500, J = 4, K = 3, type = "gpcm"))
  set.seed(6)
  g <- cond_gibbs(cm, collapse = TRUE, n_iter = 1500, n_burn = 800, n_weights = 0)
  expect_lt(g$moves[["augmentation"]], 0.15)
  expect_true(all(g$accept_da > 0.2 & g$accept_da < 0.8))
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

test_that("a lasso block keeps the same target under the mixed moves (its scale variable is drawn again at every sweep)", {
  skip_if_not(identical(Sys.getenv("JABA_COND_LONG"), "true"))
  # 兩個區塊互相牽動（theta - b - dl）。尺度變數如果沿用上一次掃描的，dl 的尾巴會偏輕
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
  cm <- cond_model(model_conf, d)
  run <- function(da, seed) {
    old <- options(jaba.cond.collapse_da = da)
    on.exit(options(old))
    set.seed(seed)
    g <- cond_gibbs(cm, collapse = TRUE, n_iter = 60000, n_burn = 2000, n_weights = 0)
    g$draws[, grepl("^dl", colnames(g$draws))]^2
  }
  mcse <- function(x) stats::sd(x) / sqrt(batch_ess(x))
  ref <- run(1, 2)
  mix <- run(0.5, 5)
  z <- (colMeans(mix) - colMeans(ref)) / sqrt(apply(mix, 2, mcse)^2 + apply(ref, 2, mcse)^2)
  expect_lt(max(abs(z)), 3)
  expect_lt(max(abs(colMeans(mix) / colMeans(ref) - 1)), 0.04)
})
