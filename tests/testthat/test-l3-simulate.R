# simulate()：觀測值在產生的目標函數裡標成 RTMB::OBS()，RTMB 依各列的密度重抽，隨機效果也從先驗重抽

sim_data <- function() {
  set.seed(2)
  n_person <- 200
  n_item <- 4
  theta <- rnorm(n_person)
  y <- matrix(rbinom(n_person * n_item, 1, plogis(outer(theta, c(-1, 0, 0.5, 1), "-"))), n_person, n_item)
  n <- 300
  list(y = y, P = n_person, J = n_item, z = rnorm(n, 0.3, 0.7), k = rpois(n, exp(0.4)), N = n)
}

sim_code <- quote({
  for (j in 1:J) {
    b[j] ~ dnorm(0, sd = 2)
  }
  for (p in 1:P) {
    theta[p] ~ dnorm(0, 1)
    for (j in 1:J) {
      y[p, j] ~ dbern(ilogit(theta[p] - b[j]))
    }
  }
  sig ~ dexp(1)
  m ~ dnorm(0, sd = 10)
  l ~ dnorm(0, sd = 10)
  for (i in 1:N) {
    z[i] ~ dnorm(m, sd = sig)
    k[i] ~ dpois(exp(l))
  }
})

test_that("simulate() redraws the data and the random effects at the estimate", {
  dat <- sim_data()
  mod <- jaba(sim_code, data = dat, latent = list(laplace = "theta"))
  # OBS() 不改變目標函數：和估計時同一個值
  expect_true(any(grepl("RTMB::OBS(y)", mod$code_text, fixed = TRUE)))
  fit <- jaba_ml(mod)
  nll <- fit$nll
  rng <- .Random.seed
  sims <- simulate(fit, nsim = 100, seed = 7)
  # 種子：結果可重現，亂數狀態還原
  expect_identical(.Random.seed, rng)
  expect_identical(simulate(fit, nsim = 2, seed = 7), sims[1:2])
  expect_length(sims, 100)
  expect_setequal(names(sims[[1]]), c("y", "z", "k"))
  expect_equal(dim(sims[[1]]$y), dim(dat$y))
  # 模擬的平均接近資料（各項估計值下的期望）
  item_means <- rowMeans(sapply(sims, \(s) colMeans(s$y)))
  expect_lt(max(abs(item_means - colMeans(dat$y))), 0.02)
  expect_lt(abs(mean(sapply(sims, \(s) mean(s$z))) - mean(dat$z)), 0.02)
  expect_lt(abs(mean(sapply(sims, \(s) sd(s$z))) - sd(dat$z)), 0.03)
  expect_lt(abs(mean(sapply(sims, \(s) mean(s$k))) - mean(dat$k)), 0.05)
  # random = TRUE：θ 從先驗 N(0, 1) 重抽
  s_re <- simulate(fit, nsim = 20, seed = 1, random = TRUE)
  expect_true("theta" %in% names(s_re[[1]]))
  expect_lt(abs(mean(sapply(s_re, \(s) sd(s$theta))) - 1), 0.05)
  # 模擬後目標函數照舊
  expect_equal(mod$obj$fn(fit$par), nll, tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("checkConsistency() works on a jaba model", {
  skip_on_cran()
  dat <- sim_data()
  mod <- jaba(sim_code, data = dat, latent = list(laplace = "theta"))
  fit <- jaba_ml(mod)
  set.seed(3)
  cc <- RTMB::checkConsistency(mod$obj, n = 50)
  expect_gt(summary(cc)$marginal$p.value, 0.01)
})

test_that("jaba's own densities simulate: ordinal, SHASH, asymmetric Laplace, probit", {
  set.seed(4)
  n <- 3000
  # 序位 logit：類別比例接近模式的機率
  y_ord <- sample(1:3, n, TRUE, prob = c(0.2, 0.5, 0.3))
  ord <- jaba(quote({
    for (k in 1:2) {
      cut0[k] ~ dnorm(0, sd = 5)
    }
    for (i in 1:N) {
      y[i] ~ dordlogit(0, cut0[1:2])
    }
  }), data = list(y = y_ord, N = n), inits = list(cut0 = c(-1, 1)))
  s_ord <- simulate(jaba_ml(ord), nsim = 20, seed = 1)
  prop <- rowMeans(sapply(s_ord, \(s) tabulate(s$y, 3) / n))
  expect_lt(max(abs(prop - tabulate(y_ord, 3) / n)), 0.01)
  # SHASH、非對稱 Laplace、probit 的抽樣和定義一致：抽樣的分位數對密度積分出的分位數
  draws <- function(dist, args) {
    x <- RTMB:::simref(n)
    do.call(vec_dist[[dist]], c(list(x), args))
    x$value
  }
  set.seed(5)
  x_sh <- draws("dshash", list(mu = 1, sigma = 2, nu = 0.5, tau = 0.8))
  dens_sh <- \(v) exp(vec_dist$dshash(v, 1, 2, 0.5, 0.8))
  expect_equal(mean(x_sh <= 2), integrate(dens_sh, -Inf, 2)$value, tolerance = 0.03)
  x_ald <- draws("dald", list(mu = 0, sigma = 1, tau = 0.25))
  expect_equal(mean(x_ald <= 0), 0.25, tolerance = 0.03)
  x_pr <- draws("dbern_probit", list(eta = 0.5))
  expect_equal(mean(x_pr), pnorm(0.5), tolerance = 0.03)
  # 不是模擬時照常算密度
  expect_equal(vec_dist$dordlogit(2, 0, c(-1, 1)), log(plogis(1) - plogis(-1)))
})

test_that("models simulate() cannot draw from give a clear error", {
  set.seed(4)
  # 自訂對數概似：沒有抽樣的方法
  ll_mod <- jaba(jaba_model({
    mu ~ normal(0, 10)
    y ~ loglik(-(y - mu)^2 / 2, dim = n)
  }), data = list(y = rnorm(30), n = 30))
  expect_error(simulate(jaba_ml(ll_mod)), "cannot be simulated")
})

test_that("simulate() draws grid-integrated latent variables (sr, adaptive) from their prior", {
  dat <- sim_data()
  for (lat in list(list(sr = "theta"), list(quadrature = "theta"))) {
    mod <- jaba(sim_code, data = dat, latent = lat)
    fit <- jaba_ml(mod)
    sims <- simulate(fit, nsim = 60, seed = 2, random = TRUE)
    item_means <- rowMeans(sapply(sims, \(s) colMeans(s$y)))
    expect_lt(max(abs(item_means - colMeans(dat$y))), 0.02)
    expect_lt(abs(mean(sapply(sims, \(s) sd(s$theta))) - 1), 0.05)
    # 估計用的目標函數（適應性求積時是求積版）在模擬後照舊
    expect_equal(fit$model$obj$fn(fit$par), fit$nll, tolerance = 1e-6, ignore_attr = TRUE)
  }
})
