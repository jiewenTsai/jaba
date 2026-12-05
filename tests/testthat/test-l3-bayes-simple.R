# 簡易介面的貝氏輸出：原尺度摘要、自動格點、多鏈 R-hat

reg_code <- quote({
  for (i in 1:N) {
    mpg[i] ~ dnorm(b0 + b1 * wt[i], sd = sigma)
  }
  b0 ~ dnorm(0, sd = 100)
  b1 ~ dnorm(0, sd = 100)
  sigma ~ dgamma(2, 0.5)
})
reg_data <- list(mpg = mtcars$mpg, wt = mtcars$wt, N = nrow(mtcars))

test_that("ELGM reports positive parameters on the original scale by posterior moments", {
  fit <- jaba_elgm(reg_code, reg_data)
  expect_equal(fit$summary$par[3], "log(sigma)")
  orig <- fit$summary_orig
  expect_equal(orig$par, "sigma")
  m1 <- jaba_moment(fit, \(p) exp(p[["log(sigma)"]]))
  expect_equal(orig$mean, m1)
  # 原尺度的平均不是 log 尺度平均取 exp
  expect_gt(orig$mean, exp(fit$summary$mean[3]))
  expect_equal(orig$q500, exp(fit$summary$q500[3]))
  expect_output(print(fit), "on the original scale")
})

test_that("ELGM with many outer parameters switches to the sparse grid and fills quantiles", {
  set.seed(3)
  x <- matrix(rnorm(80 * 7), 80, 7)
  y <- as.vector(x %*% seq(0.1, 0.7, 0.1) + rnorm(80))
  code <- quote({
    for (i in 1:N) {
      y[i] ~ dnorm(inprod(b[1:7], x[i, 1:7]), sd = 1)
    }
    for (k in 1:7) {
      b[k] ~ dnorm(0, sd = 10)
    }
  })
  expect_message(fit <- jaba_elgm(code, list(y = y, x = x, N = 80)), "sparse grid")
  expect_equal(fit$grid, "sparse")
  expect_true(all(is.finite(fit$summary$q025)))
  # 常態線性模式：後驗是常態，平均等於最小平方法（先驗很寬）
  expect_equal(fit$summary$mean, unname(coef(lm(y ~ 0 + x))), tolerance = 1e-3)
})

test_that("MH runs four chains and reports split R-hat", {
  fit <- jaba_mcmc(reg_code, reg_data, iter = 3000, warmup = 500)
  expect_equal(nrow(fit$draws), 4 * 2500)
  expect_equal(sort(unique(fit$chain)), 1:4)
  expect_true(all(fit$summary$rhat < 1.05))
  expect_equal(fit$summary_orig$mean, mean(exp(fit$draws[, 3])))
  one <- jaba_mcmc(reg_code, reg_data, iter = 3000, warmup = 500, chains = 1)
  expect_null(one$summary$rhat)
})

test_that("split R-hat is about 1 for one stationary series and large for shifted chains", {
  set.seed(1)
  x <- rnorm(4000)
  chains <- split(seq_len(4000), rep(1:4, each = 1000))
  expect_lt(abs(split_rhat(x, chains) - 1), 0.01)
  x_shift <- x + rep(c(0, 0, 0, 3), each = 1000)
  expect_gt(split_rhat(x_shift, chains), 1.5)
})

test_that("ELGM quantiles: skewness-corrected grid moments agree with aghq marginals and cost no extra evaluations", {
  skew <- jaba_elgm(reg_code, reg_data, k = 5)
  marg <- jaba_elgm(reg_code, reg_data, k = 5, quantiles = "marginal")
  expect_equal(skew$summary$mean, marg$summary$mean)
  expect_equal(skew$summary$sd, marg$summary$sd)
  q <- c("q025", "q500", "q975")
  expect_equal(as.matrix(skew$summary[, q]), as.matrix(marg$summary[, q]), tolerance = 1e-2)
  expect_s3_class(marg$quad, "aghq")
  expect_false(inherits(skew$quad, "aghq"))
  expect_output(print(skew), "Cornish-Fisher")
  expect_error(jaba_elgm(reg_code, reg_data, grid = "sparse", quantiles = "marginal"), "product grid")
})
