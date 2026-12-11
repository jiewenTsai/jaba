# 潛在變數的後驗（jaba_latent()）與 u 尺度眾數（jaba_aghq() 的找眾數）。
# 參考值：eight schools（Rubin, 1981）。外層 (mu, tau) 用二維細格點暴力積分；給定 (mu, tau) 時 theta_j 的條件後驗是常態，
# 有封閉解，所以 E[theta_j | y]、SD[theta_j | y] 是精確的（只差格點誤差）

eight_schools <- function() {
  list(y = c(28, 8, -3, 7, -1, 1, 18, 12), s = c(15, 10, 16, 11, 9, 11, 10, 18), J = 8)
}

eight_code <- quote({
  for (j in 1:J) {
    theta[j] ~ dnorm(mu, sd = tau)
    y[j] ~ dnorm(theta[j], sd = s[j])
  }
  mu ~ dnorm(0, sd = 20)
  tau ~ dunif(0, 30)
})

eight_reference <- function(dat) {
  gr <- expand.grid(mu = seq(-40, 50, length.out = 451), tau = seq(0.001, 30, length.out = 900))
  lp <- stats::dnorm(gr$mu, 0, 20, log = TRUE) +
    rowSums(vapply(seq_len(dat$J), \(j) stats::dnorm(dat$y[j], gr$mu, sqrt(gr$tau^2 + dat$s[j]^2), log = TRUE),
      numeric(nrow(gr))))
  w <- exp(lp - max(lp))
  w <- w / sum(w)
  theta <- t(vapply(seq_len(dat$J), \(j) {
    prec <- 1 / gr$tau^2 + 1 / dat$s[j]^2
    m <- (gr$mu / gr$tau^2 + dat$y[j] / dat$s[j]^2) / prec
    em <- sum(w * m)
    c(mean = em, sd = sqrt(sum(w * (1 / prec + m^2)) - em^2))
  }, numeric(2)))
  list(theta = theta, mu = sum(w * gr$mu), tau = sum(w * gr$tau))
}

test_that("ELGM finds the mode on the unconstrained scale when the original-scale mode is at the boundary", {
  dat <- eight_schools()
  ref <- eight_reference(dat)
  fit <- suppressMessages(jaba_elgm(eight_code, dat, k = 7))
  s <- fit$summary
  # 原尺度的後驗眾數是 tau = 0（邊界）。之前格點固定在那裡，u 尺度的眾數也卡在 tau ≈ 7e-6，平均 tau 是 7e-6
  # 參考值：E[mu | y] = 7.449，E[tau | y] = 6.324（格點暴力積分）；k = 7 實測差 0.003、0.032（k = 15：0.0004、0.013）
  expect_lt(abs(s$mean[s$par == "mu"] - ref$mu), 0.02)
  expect_lt(abs(s$mean[s$par == "tau"] - ref$tau), 0.08)
})

test_that("jaba_latent() averages the latent posterior over the outer posterior (eight schools)", {
  dat <- eight_schools()
  ref <- eight_reference(dat)
  fit <- suppressMessages(jaba_elgm(eight_code, dat, k = 7))
  lt <- jaba_latent(fit)
  expect_equal(lt$node, sprintf("theta[%d]", 1:8))
  # 實測最大差（k = 7）：平均 0.018、SD 0.010
  expect_lt(max(abs(lt$mean - ref$theta[, "mean"])), 0.05)
  expect_lt(max(abs(lt$sd - ref$theta[, "sd"])), 0.04)
  # 只代入眾數的 SD（4.4 到 4.9）比完整的後驗 SD（6.2 到 8.1）小很多：這就是要對外層積分的原因
  expect_true(all(lt$sd_mode < 0.8 * lt$sd))
  expect_true(all(lt$q025 < lt$q500 & lt$q500 < lt$q975))
  # 分位數是常態混合的：中位數在平均附近，區間包含平均
  expect_true(all(lt$q025 < lt$mean & lt$mean < lt$q975))
})

test_that("jaba_latent() refuses fits it cannot handle", {
  dat <- eight_schools()
  expect_error(jaba_latent(list()), "jaba_elgm")
})

test_that("ELGM checks: gradient, scaled Hessian condition, log p(y) by importance sampling", {
  dat <- eight_schools()
  set.seed(5)
  before <- stats::runif(1)
  set.seed(5)
  fit7 <- suppressMessages(jaba_elgm(eight_code, dat, k = 7))
  # 檢查用固定種子抽樣，抽完還原：使用者的亂數狀態不變
  expect_equal(stats::runif(1), before)
  ck <- fit7$checks
  expect_lt(ck$max_grad, 1e-3)
  expect_lt(ck$newton_decrement, 1e-3)
  expect_true(is.finite(ck$hess_cond) && ck$hess_cond >= 1)
  expect_equal(ck$n_nonfinite, 0)
  expect_equal(ck$is_draws, 200)
  expect_equal(ck$log_ml_change, fit7$log_ml - ck$is_log_ml)
  # 參考 log p(y) = -32.5051（乘積格點 k = 15，bench/elgm）：重要性抽樣實測差 0.025（SE 0.069）
  expect_lt(abs(ck$is_log_ml + 32.5051), 3 * ck$is_se)
  # log tau 往 tau → 0 有指數尾巴，離常態遠：Pareto k 0.74，超過 200 次抽樣的門檻 0.57，印出提醒
  expect_gt(ck$pareto_k, ck$pareto_k_max)
  out <- paste(utils::capture.output(print(fit7)), collapse = "\n")
  expect_match(out, "checks: distance to the mode .* joint SEs")
  expect_match(out, "Pareto k is above")
  # check_draws = 0 不做重要性抽樣
  fit0 <- suppressMessages(jaba_elgm(eight_code, dat, k = 3, check_draws = 0))
  expect_null(fit0$checks$is_log_ml)
})

test_that("quantiles = \"sir\" takes means, SDs and quantiles from importance sampling", {
  dat <- eight_schools()
  ref <- eight_reference(dat)
  fit <- suppressWarnings(suppressMessages(jaba_elgm(eight_code, dat, k = 3, quantiles = "sir", sir_draws = 4000)))
  s <- fit$summary
  # 參考：暴力積分 E[mu] = 7.449、E[tau] = 6.324。k = 3 的格點平均是 7.460、6.257
  expect_lt(abs(s$mean[s$par == "mu"] - ref$mu), 0.15)
  expect_lt(abs(s$mean[s$par == "tau"] - ref$tau), 0.25)
  expect_true(all(s$q025 < s$q500 & s$q500 < s$q975))
  expect_equal(nrow(fit$is$x), 4000)
  expect_equal(sum(fit$is$w), 1)
  expect_match(fit$quantile_source, "importance sampling")
  dr <- jaba_draws(fit, n = 500)
  expect_equal(dim(dr), c(500L, 2L))
  expect_true(is.finite(attr(dr, "pareto_k")))
})

test_that("pareto_k() matches loo::psis()", {
  # 參考值由 loo 2.10.1 的 psis(lw, r_eff = 1)$diagnostics$pareto_k 算出
  set.seed(11)
  x <- stats::rnorm(1000)
  lw1 <- stats::dnorm(x, 0, 1.5, log = TRUE) - stats::dnorm(x, log = TRUE)
  set.seed(12)
  x <- stats::rt(1000, 6)
  lw2 <- stats::dnorm(x, log = TRUE) - stats::dt(x, 6, log = TRUE)
  expect_equal(pareto_k(lw1), 0.597965, tolerance = 1e-5)
  expect_equal(pareto_k(lw2), -1.377107, tolerance = 1e-5)
})
