# 引擎一致（約 20 秒，含隨機）：Seeds 的 AGHQ k = 5 與 SIR 抽樣 vs tmbstan 全 MCMC；JABA_TEST_LEVEL >= 5 才跑
test_that("Seeds: AGHQ and SIR agree with tmbstan", {
  skip_if(test_level() < 5)
  skip_if_not_installed("tmbstan")
  skip_on_cran()
  code <- nimble::nimbleCode({
    alpha0 ~ dnorm(0.0, 1.0E-6)
    alpha1 ~ dnorm(0.0, 1.0E-6)
    alpha2 ~ dnorm(0.0, 1.0E-6)
    alpha12 ~ dnorm(0.0, 1.0E-6)
    tau ~ dgamma(1.0E-3, 1.0E-3)
    for (i in 1:N) {
      b[i] ~ dnorm(0.0, tau)
      logit(p[i]) <- alpha0 + alpha1 * x1[i] + alpha2 * x2[i] + alpha12 * x1[i] * x2[i] + b[i]
      r[i] ~ dbin(p[i], n[i])
    }
  })
  dat <- list(r = c(10, 23, 23, 26, 17, 5, 53, 55, 32, 46, 10, 8, 10, 8, 23, 0, 3, 22, 15, 32, 3))
  cons <- list(N = 21, n = c(39, 62, 81, 51, 39, 6, 74, 72, 51, 79, 13, 16, 30, 28, 45, 4, 12, 41, 30, 51, 7),
    x1 = rep(0:1, c(11, 10)), x2 = c(rep(0, 5), rep(1, 6), rep(0, 5), rep(1, 5)))
  mod <- jaba(code, data = dat, constants = cons,
    inits = list(alpha0 = 0, alpha1 = 0, alpha2 = 0, alpha12 = 0, tau = 1, b = rep(0, 21)),
    fixed = c("alpha0", "alpha1", "alpha2", "alpha12", "tau"), random = "b", log_par = "tau", bayes = TRUE)
  fit_aghq <- jaba_elgm(mod, k = 5)
  set.seed(1)
  sir <- jaba_draws(fit_aghq, n = 4000)
  fit_stan <- suppressWarnings(jaba_mcmc(mod, method = "stan", chains = 4, iter = 4000, laplace = FALSE, refresh = 0))
  stan_mean <- fit_stan$summary$mean
  stan_sd <- fit_stan$summary$sd
  alphas <- 1:4
  # 回歸係數：AGHQ 的平均差 < 0.1 SD，SD 比在 0.9–1.1
  expect_lt(max(abs(fit_aghq$summary$mean[alphas] - stan_mean[alphas]) / stan_sd[alphas]), 0.1)
  expect_true(all(abs(fit_aghq$summary$sd[alphas] / stan_sd[alphas] - 1) < 0.1))
  # log τ 尾巴長：AGHQ k = 5 的 SD 偏小是已知的；SIR 抽樣要拉回 15% 以內
  expect_lt(abs(sd(sir[, 5]) / stan_sd[5] - 1), 0.15)
  expect_lt(abs(mean(sir[, 5]) - stan_mean[5]) / stan_sd[5], 0.15)
})
